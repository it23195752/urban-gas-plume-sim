"""Core 2D urban toxic gas plume dispersion and pedestrian evacuation solver.

Implements:
1. Sparse 2D potential-flow solver around rasterized building obstacles to obtain
   strictly divergence-free staggered face velocities (m/s).
2. Conservative finite-volume 2D advection-diffusion PDE solver using a
   synchronous two-grid update with first-order upwind advection, second-order
   central diffusion, zero-flux building boundaries, and CFL stability control.
3. Both vectorized NumPy and pure nested-loop PDE step implementations for
   performance benchmarking.
4. Discrete Ornstein-Uhlenbeck stochastic wind gust turbulence.
5. Coupled reactive pedestrian evacuation agent-based layer.
6. Elevation- and temperature-aware ideal-gas mg/m^3 -> ppm conversion.
"""

from __future__ import annotations

from collections import deque
import math
from typing import Any, Iterable

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

# Physical constants for anhydrous ammonia (NH3) under 10 m urban mixing layer
NH3_MOLAR_MASS_G_MOL = 17.031
R_GAS_J_MOL_K = 8.3144626
DEFAULT_MIXING_HEIGHT_M = 10.0

# EPA AEGL (10/30-min) and NIOSH IDLH thresholds for NH3 (ppm)
AEGL1_PPM = 30.0
AEGL2_PPM = 220.0
IDLH_PPM = 300.0


def compute_ppm_factor(
    temp_c: float = 29.0,
    pressure_hpa: float = 1011.0,
    molar_mass_g_mol: float = NH3_MOLAR_MASS_G_MOL,
) -> float:
    """Return multiplier converting concentration from mg/m^3 to ppm.

    Uses the local ideal-gas molar volume V_m = R * T_K / P_Pa, capturing
    altitude-dependent air density differences (e.g., coastal Colombo ~1011 hPa
    vs. highland Kandy ~955 hPa).
    """
    temp_k = temp_c + 273.15
    pressure_pa = pressure_hpa * 100.0
    molar_volume_m3_mol = (R_GAS_J_MOL_K * temp_k) / pressure_pa
    return (molar_volume_m3_mol * 1000.0) / molar_mass_g_mol


def met_wind_to_cartesian(speed_ms: float, met_dir_deg: float) -> tuple[float, float]:
    """Convert meteorological wind (speed in m/s, FROM direction deg CW of N) to (Ux, Uy).

    +x is East, +y is North. Example: 270 deg (West wind) blows East (+Ux > 0).
    """
    theta = math.radians(met_dir_deg)
    ux = -speed_ms * math.sin(theta)
    uy = -speed_ms * math.cos(theta)
    return ux, uy


def remove_enclosed_fluid_pockets(building_mask: np.ndarray) -> np.ndarray:
    """Convert completely enclosed interior courtyards to solid so fluid domain is connected.

    Starts a 4-connected BFS from all open boundary cells (B == 0 on perimeter).
    Any open cell unreachable from the domain perimeter is sealed as B = 1.
    """
    b = np.asarray(building_mask, dtype=np.uint8).copy()
    ny, nx = b.shape
    visited = np.zeros((ny, nx), dtype=bool)
    q: deque[tuple[int, int]] = deque()

    for j in range(ny):
        for i in (0, nx - 1):
            if b[j, i] == 0 and not visited[j, i]:
                visited[j, i] = True
                q.append((j, i))
    for i in range(nx):
        for j in (0, ny - 1):
            if b[j, i] == 0 and not visited[j, i]:
                visited[j, i] = True
                q.append((j, i))

    while q:
        cj, ci = q.popleft()
        for dj, di in ((-1, 0), (1, 0), (0, -1), (0, 1)):
            nj, ni = cj + dj, ci + di
            if 0 <= nj < ny and 0 <= ni < nx and b[nj, ni] == 0 and not visited[nj, ni]:
                visited[nj, ni] = True
                q.append((nj, ni))

    b[(b == 0) & (~visited)] = 1
    return b


def _solve_unit_potential_direction(
    fluid_mask: np.ndarray,
    dx: float,
    direction: str,
) -> tuple[np.ndarray, np.ndarray]:
    """Solve 2D cell-centered Laplace equation for unit flow in 'x' or 'y'."""
    ny, nx = fluid_mask.shape
    lx = nx * dx
    ly = ny * dx

    cell_to_idx = np.full((ny, nx), -1, dtype=np.int32)
    fluid_coords = np.argwhere(fluid_mask)
    n_fluid = len(fluid_coords)
    if n_fluid == 0:
        raise ValueError("No fluid cells available in building mask.")
    cell_to_idx[fluid_mask] = np.arange(n_fluid, dtype=np.int32)

    inv_dx2 = 1.0 / (dx * dx)
    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    rhs = np.zeros(n_fluid, dtype=np.float64)

    for idx, (j, i) in enumerate(fluid_coords):
        diag = 0.0

        # West face (i - 1/2)
        if i > 0:
            if fluid_mask[j, i - 1]:
                diag += inv_dx2
                rows.append(idx)
                cols.append(int(cell_to_idx[j, i - 1]))
                vals.append(-inv_dx2)
        elif direction == "x":
            # Dirichlet phi = 0 at x = 0 (distance dx/2 from cell center)
            diag += 2.0 * inv_dx2

        # East face (i + 1/2)
        if i < nx - 1:
            if fluid_mask[j, i + 1]:
                diag += inv_dx2
                rows.append(idx)
                cols.append(int(cell_to_idx[j, i + 1]))
                vals.append(-inv_dx2)
        elif direction == "x":
            # Dirichlet phi = lx at x = lx
            diag += 2.0 * inv_dx2
            rhs[idx] += 2.0 * lx * inv_dx2

        # South face (j - 1/2)
        if j > 0:
            if fluid_mask[j - 1, i]:
                diag += inv_dx2
                rows.append(idx)
                cols.append(int(cell_to_idx[j - 1, i]))
                vals.append(-inv_dx2)
        elif direction == "y":
            # Dirichlet phi = 0 at y = 0
            diag += 2.0 * inv_dx2

        # North face (j + 1/2)
        if j < ny - 1:
            if fluid_mask[j + 1, i]:
                diag += inv_dx2
                rows.append(idx)
                cols.append(int(cell_to_idx[j + 1, i]))
                vals.append(-inv_dx2)
        elif direction == "y":
            # Dirichlet phi = ly at y = ly
            diag += 2.0 * inv_dx2
            rhs[idx] += 2.0 * ly * inv_dx2

        rows.append(idx)
        cols.append(idx)
        vals.append(diag)

    mat = sparse.csr_matrix((vals, (rows, cols)), shape=(n_fluid, n_fluid))
    phi_vec = spsolve(mat, rhs)

    phi = np.zeros((ny, nx), dtype=np.float64)
    phi[fluid_mask] = phi_vec

    # Recover staggered face velocities u[ny, nx+1] and v[ny+1, nx]
    u = np.zeros((ny, nx + 1), dtype=np.float64)
    v = np.zeros((ny + 1, nx), dtype=np.float64)

    int_x = fluid_mask[:, :-1] & fluid_mask[:, 1:]
    u[:, 1:-1][int_x] = (phi[:, 1:][int_x] - phi[:, :-1][int_x]) / dx

    int_y = fluid_mask[:-1, :] & fluid_mask[1:, :]
    v[1:-1, :][int_y] = (phi[1:, :][int_y] - phi[:-1, :][int_y]) / dx

    if direction == "x":
        u[:, 0][fluid_mask[:, 0]] = (phi[:, 0][fluid_mask[:, 0]] - 0.0) / (0.5 * dx)
        u[:, -1][fluid_mask[:, -1]] = (lx - phi[:, -1][fluid_mask[:, -1]]) / (0.5 * dx)
    else:
        v[0, :][fluid_mask[0, :]] = (phi[0, :][fluid_mask[0, :]] - 0.0) / (0.5 * dx)
        v[-1, :][fluid_mask[-1, :]] = (ly - phi[-1, :][fluid_mask[-1, :]]) / (0.5 * dx)

    return u, v


def solve_potential_flow_basis(
    building_mask: np.ndarray,
    dx: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    """Compute staggered unit basis flows (uE, vE) for +x wind and (uN, vN) for +y wind.

    Returns (uE, vE, uN, vN, max_divergence). Velocity across any solid building face is 0.
    """
    clean_b = remove_enclosed_fluid_pockets(building_mask)
    fluid_mask = clean_b == 0

    if not np.any(clean_b):
        ny, nx = clean_b.shape
        uE = np.ones((ny, nx + 1), dtype=np.float64)
        vE = np.zeros((ny + 1, nx), dtype=np.float64)
        uN = np.zeros((ny, nx + 1), dtype=np.float64)
        vN = np.ones((ny + 1, nx), dtype=np.float64)
        return uE, vE, uN, vN, 0.0

    uE, vE = _solve_unit_potential_direction(fluid_mask, dx, "x")
    uN, vN = _solve_unit_potential_direction(fluid_mask, dx, "y")

    div_e = np.abs((uE[:, 1:] - uE[:, :-1]) / dx + (vE[1:, :] - vE[:-1, :]) / dx)[fluid_mask]
    div_n = np.abs((uN[:, 1:] - uN[:, :-1]) / dx + (vN[1:, :] - vN[:-1, :]) / dx)[fluid_mask]
    max_div = float(max(div_e.max(initial=0.0), div_n.max(initial=0.0)))
    return uE, vE, uN, vN, max_div


def combine_wind_basis(
    uE: np.ndarray,
    vE: np.ndarray,
    uN: np.ndarray,
    vN: np.ndarray,
    speed_ms: float,
    met_dir_deg: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Combine precomputed potential-flow bases for ambient wind (speed_ms, met_dir_deg)."""
    ux, uy = met_wind_to_cartesian(speed_ms, met_dir_deg)
    u = ux * uE + uy * uN
    v = ux * vE + uy * vN
    return u, v


def compute_stable_dt(
    u: np.ndarray,
    v: np.ndarray,
    diffusivity_m2s: float,
    dx: float,
    cfl_safety: float = 0.45,
) -> float:
    """Return explicit Forward Euler timestep obeying 2D advection + diffusion CFL."""
    u_cell = 0.5 * (np.abs(u[:, :-1]) + np.abs(u[:, 1:]))
    v_cell = 0.5 * (np.abs(v[:-1, :]) + np.abs(v[1:, :]))
    adv_rate = float(np.max((u_cell + v_cell) / dx))
    diff_rate = (4.0 * diffusivity_m2s) / (dx * dx)
    total_rate = max(adv_rate + diff_rate, 1e-9)
    return cfl_safety / total_rate


def step_advection_diffusion_vec(
    C: np.ndarray,
    u: np.ndarray,
    v: np.ndarray,
    diffusivity_m2s: float,
    dx: float,
    dt: float,
    fluid_mask: np.ndarray,
    open_boundaries: bool = True,
) -> np.ndarray:
    """Advance concentration field C (mg/m^3) by dt using vectorized conservative FV upwind.

    Reads from C and writes to a fresh array C_next (synchronous two-grid update).
    Fluxes across building interfaces are identically zero (Neumann no-leak).
    """
    ny, nx = C.shape
    fx = np.zeros((ny, nx + 1), dtype=np.float64)
    fy = np.zeros((ny + 1, nx), dtype=np.float64)

    # Interior x-faces (between i and i+1)
    int_x = fluid_mask[:, :-1] & fluid_mask[:, 1:]
    u_int_x = u[:, 1:-1]
    c_up_x = np.where(u_int_x >= 0.0, C[:, :-1], C[:, 1:])
    fx[:, 1:-1] = np.where(
        int_x,
        u_int_x * c_up_x - diffusivity_m2s * (C[:, 1:] - C[:, :-1]) / dx,
        0.0,
    )

    # Interior y-faces (between j and j+1)
    int_y = fluid_mask[:-1, :] & fluid_mask[1:, :]
    v_int_y = v[1:-1, :]
    c_up_y = np.where(v_int_y >= 0.0, C[:-1, :], C[1:, :])
    fy[1:-1, :] = np.where(
        int_y,
        v_int_y * c_up_y - diffusivity_m2s * (C[1:, :] - C[:-1, :]) / dx,
        0.0,
    )

    if open_boundaries:
        # Clean-air inflow (C_ext = 0) when velocity enters; upwind outflow when velocity exits
        fx[:, 0] = np.where(fluid_mask[:, 0] & (u[:, 0] < 0.0), u[:, 0] * C[:, 0], 0.0)
        fx[:, -1] = np.where(fluid_mask[:, -1] & (u[:, -1] > 0.0), u[:, -1] * C[:, -1], 0.0)
        fy[0, :] = np.where(fluid_mask[0, :] & (v[0, :] < 0.0), v[0, :] * C[0, :], 0.0)
        fy[-1, :] = np.where(fluid_mask[-1, :] & (v[-1, :] > 0.0), v[-1, :] * C[-1, :], 0.0)

    div_flux = ((fx[:, 1:] - fx[:, :-1]) + (fy[1:, :] - fy[:-1, :])) / dx
    c_next = C - dt * div_flux
    c_next[~fluid_mask] = 0.0
    return c_next


def step_advection_diffusion_loops(
    C: np.ndarray,
    u: np.ndarray,
    v: np.ndarray,
    diffusivity_m2s: float,
    dx: float,
    dt: float,
    fluid_mask: np.ndarray,
    open_boundaries: bool = True,
) -> np.ndarray:
    """Pure Python nested-loop baseline equivalent to step_advection_diffusion_vec (for X6)."""
    ny, nx = C.shape
    fx = [[0.0] * (nx + 1) for _ in range(ny)]
    fy = [[0.0] * nx for _ in range(ny + 1)]
    inv_dx = 1.0 / dx

    for j in range(ny):
        for i in range(nx - 1):
            if fluid_mask[j, i] and fluid_mask[j, i + 1]:
                uf = float(u[j, i + 1])
                c_up = float(C[j, i]) if uf >= 0.0 else float(C[j, i + 1])
                fx[j][i + 1] = uf * c_up - diffusivity_m2s * (float(C[j, i + 1]) - float(C[j, i])) * inv_dx
        if open_boundaries:
            if fluid_mask[j, 0] and u[j, 0] < 0.0:
                fx[j][0] = float(u[j, 0]) * float(C[j, 0])
            if fluid_mask[j, nx - 1] and u[j, nx] > 0.0:
                fx[j][nx] = float(u[j, nx]) * float(C[j, nx - 1])

    for j in range(ny - 1):
        for i in range(nx):
            if fluid_mask[j, i] and fluid_mask[j + 1, i]:
                vf = float(v[j + 1, i])
                c_up = float(C[j, i]) if vf >= 0.0 else float(C[j + 1, i])
                fy[j + 1][i] = vf * c_up - diffusivity_m2s * (float(C[j + 1, i]) - float(C[j, i])) * inv_dx
    if open_boundaries:
        for i in range(nx):
            if fluid_mask[0, i] and v[0, i] < 0.0:
                fy[0][i] = float(v[0, i]) * float(C[0, i])
            if fluid_mask[ny - 1, i] and v[ny, i] > 0.0:
                fy[ny][i] = float(v[ny, i]) * float(C[ny - 1, i])

    c_next = np.zeros_like(C, dtype=np.float64)
    for j in range(ny):
        for i in range(nx):
            if fluid_mask[j, i]:
                div_f = ((fx[j][i + 1] - fx[j][i]) + (fy[j + 1][i] - fy[j][i])) * inv_dx
                c_next[j, i] = float(C[j, i]) - dt * div_f
    return c_next


def analytical_gaussian_puff(
    X: np.ndarray,
    Y: np.ndarray,
    t: float,
    t0: float,
    x0: float,
    y0: float,
    ux: float,
    uy: float,
    diffusivity_m2s: float,
    total_mass_per_height: float,
) -> np.ndarray:
    """Closed-form 2D Gaussian puff solution on an infinite open plane (mg/m^3).

    total_mass_per_height has units mg / m (i.e. released mass M / H_mix).
    """
    tau = t + t0
    denom = 4.0 * math.pi * diffusivity_m2s * tau
    r2 = (X - (x0 + ux * t)) ** 2 + (Y - (y0 + uy * t)) ** 2
    return (total_mass_per_height / denom) * np.exp(-r2 / (4.0 * diffusivity_m2s * tau))


def ou_gust_step(
    u_prime: float,
    theta_prime_deg: float,
    dt: float,
    tau_l: float,
    sigma_u: float,
    sigma_theta_deg: float,
    rng: np.random.Generator,
) -> tuple[float, float]:
    """Exact discrete-time Ornstein-Uhlenbeck step for speed and angle gusts."""
    decay = math.exp(-dt / max(tau_l, 1e-6))
    std_scale = math.sqrt(max(1.0 - decay * decay, 0.0))
    u_next = u_prime * decay + sigma_u * std_scale * float(rng.normal())
    th_next = theta_prime_deg * decay + sigma_theta_deg * std_scale * float(rng.normal())
    return u_next, th_next


def init_pedestrians(
    fluid_mask: np.ndarray,
    dx: float,
    n_agents: int,
    rng: np.random.Generator,
    src_xy: tuple[float, float] | None = None,
    min_dist_from_src_m: float = 25.0,
) -> dict[str, np.ndarray]:
    """Initialize pedestrian agents on open street cells with heterogeneous walking speeds."""
    open_cells = np.argwhere(fluid_mask)
    if src_xy is not None:
        cx = (open_cells[:, 1] + 0.5) * dx
        cy = (open_cells[:, 0] + 0.5) * dx
        dist = np.hypot(cx - src_xy[0], cy - src_xy[1])
        valid = open_cells[dist >= min_dist_from_src_m]
        if len(valid) >= n_agents:
            open_cells = valid

    chosen = open_cells[rng.integers(0, len(open_cells), size=n_agents)]
    jitter_x = rng.uniform(-0.35 * dx, 0.35 * dx, size=n_agents)
    jitter_y = rng.uniform(-0.35 * dx, 0.35 * dx, size=n_agents)
    px = np.clip((chosen[:, 1] + 0.5) * dx + jitter_x, 0.5 * dx, (fluid_mask.shape[1] - 0.5) * dx)
    py = np.clip((chosen[:, 0] + 0.5) * dx + jitter_y, 0.5 * dx, (fluid_mask.shape[0] - 0.5) * dx)

    speeds = np.clip(rng.normal(1.35, 0.18, size=n_agents), 0.8, 2.0)
    react_delays = rng.uniform(4.0, 20.0, size=n_agents)
    return {
        "x": px.astype(np.float64),
        "y": py.astype(np.float64),
        "speed": speeds.astype(np.float64),
        "react_delay": react_delays.astype(np.float64),
        "alert_timer": np.zeros(n_agents, dtype=np.float64),
        "evacuating": np.zeros(n_agents, dtype=bool),
        "safe": np.zeros(n_agents, dtype=bool),
        "exposed_aegl2": np.zeros(n_agents, dtype=bool),
        "peak_ppm": np.zeros(n_agents, dtype=np.float64),
    }


def step_pedestrians(
    agents: dict[str, np.ndarray],
    C_ppm: np.ndarray,
    fluid_mask: np.ndarray,
    dx: float,
    dt: float,
    src_xy: tuple[float, float],
    upwind_vec: tuple[float, float],
) -> None:
    """Update pedestrian positions in-place: sense plume, react, evade buildings, escape."""
    ny, nx = fluid_mask.shape
    lx = nx * dx
    ly = ny * dx
    x = agents["x"]
    y = agents["y"]

    ix = np.clip((x / dx).astype(np.int32), 0, nx - 1)
    iy = np.clip((y / dx).astype(np.int32), 0, ny - 1)
    local_ppm = C_ppm[iy, ix]

    agents["peak_ppm"] = np.maximum(agents["peak_ppm"], local_ppm)
    agents["exposed_aegl2"] |= (~agents["safe"]) & (local_ppm >= AEGL2_PPM)

    # Trigger alert if local concentration crosses AEGL-1 or within 120 m early warning radius
    dist_src = np.hypot(x - src_xy[0], y - src_xy[1])
    triggered = (local_ppm >= AEGL1_PPM) | (dist_src < 140.0)
    agents["alert_timer"] = np.where(triggered, agents["alert_timer"] + dt, agents["alert_timer"])
    agents["evacuating"] |= (~agents["safe"]) & (agents["alert_timer"] >= agents["react_delay"])

    # Compute local negative gradient -grad(C) using interior safe differences
    grad_x = np.zeros_like(x)
    grad_y = np.zeros_like(y)
    ix_l = np.clip(ix - 1, 0, nx - 1)
    ix_r = np.clip(ix + 1, 0, nx - 1)
    iy_d = np.clip(iy - 1, 0, ny - 1)
    iy_u = np.clip(iy + 1, 0, ny - 1)
    grad_x = -(C_ppm[iy, ix_r] - C_ppm[iy, ix_l]) / (2.0 * dx)
    grad_y = -(C_ppm[iy_u, ix] - C_ppm[iy_d, ix]) / (2.0 * dx)

    g_norm = np.hypot(grad_x, grad_y)
    dir_x = np.where(g_norm > 1e-3, grad_x / np.maximum(g_norm, 1e-9), upwind_vec[0])
    dir_y = np.where(g_norm > 1e-3, grad_y / np.maximum(g_norm, 1e-9), upwind_vec[1])

    # Blend with outward perimeter escape direction so agents clear the hazard zone
    to_edge_x = np.where(x < 0.5 * lx, -1.0, 1.0)
    to_edge_y = np.where(y < 0.5 * ly, -1.0, 1.0)
    # Pick closest boundary axis
    dist_x = np.minimum(x, lx - x)
    dist_y = np.minimum(y, ly - y)
    edge_x = np.where(dist_x <= dist_y, to_edge_x, 0.0)
    edge_y = np.where(dist_y < dist_x, to_edge_y, 0.0)

    move_x = 0.65 * dir_x + 0.35 * edge_x + 0.15 * upwind_vec[0]
    move_y = 0.65 * dir_y + 0.35 * edge_y + 0.15 * upwind_vec[1]
    m_norm = np.maximum(np.hypot(move_x, move_y), 1e-9)
    move_x /= m_norm
    move_y /= m_norm

    active = agents["evacuating"] & (~agents["safe"])
    step_dist = agents["speed"] * dt
    cand_x = x + np.where(active, move_x * step_dist, 0.0)
    cand_y = y + np.where(active, move_y * step_dist, 0.0)

    # Mark agents reaching domain perimeter (< 10 m from edge) with low exposure as safe
    reached_border = (cand_x <= 10.0) | (cand_x >= lx - 10.0) | (cand_y <= 10.0) | (cand_y >= ly - 10.0)
    agents["safe"] |= active & reached_border & (local_ppm < AEGL2_PPM)

    cand_x = np.clip(cand_x, 0.5 * dx, lx - 0.5 * dx)
    cand_y = np.clip(cand_y, 0.5 * dx, ly - 0.5 * dx)

    # Wall-sliding obstacle avoidance against buildings
    c_ix = np.clip((cand_x / dx).astype(np.int32), 0, nx - 1)
    c_iy = np.clip((cand_y / dx).astype(np.int32), 0, ny - 1)
    free_both = fluid_mask[c_iy, c_ix]
    free_x = fluid_mask[iy, c_ix]
    free_y = fluid_mask[c_iy, ix]

    new_x = np.where(free_both, cand_x, np.where(free_x, cand_x, x))
    new_y = np.where(free_both, cand_y, np.where(free_y, cand_y, y))

    agents["x"] = np.where(active & (~agents["safe"]), new_x, x)
    agents["y"] = np.where(active & (~agents["safe"]), new_y, y)


def run_scenario(
    building_mask: np.ndarray,
    uE: np.ndarray,
    vE: np.ndarray,
    uN: np.ndarray,
    vN: np.ndarray,
    src_ij: tuple[int, int],
    rec_ij: tuple[int, int],
    wind_speed_ms: float,
    wind_dir_deg: float,
    leak_rate_kgs: float,
    diffusivity_m2s: float,
    temp_c: float = 29.0,
    pressure_hpa: float = 1011.0,
    sigma_u: float = 0.0,
    sigma_theta_deg: float = 10.0,
    tau_l_s: float = 12.0,
    dx: float = 5.0,
    duration_s: float = 120.0,
    mixing_height_m: float = DEFAULT_MIXING_HEIGHT_M,
    cfl_safety: float = 0.45,
    seed: int = 42,
    n_agents: int = 120,
    snapshot_times_s: tuple[float, ...] = (),
) -> dict[str, Any]:
    """Run one coupled 2D plume dispersion + pedestrian evacuation simulation."""
    clean_b = remove_enclosed_fluid_pockets(building_mask)
    fluid_mask = clean_b == 0
    ny, nx = clean_b.shape
    ppm_factor = compute_ppm_factor(temp_c, pressure_hpa)

    # Fixed safe timestep using upper bound on gusty wind speed
    max_speed = max(wind_speed_ms + 3.5 * sigma_u, 0.5)
    u_bound, v_bound = combine_wind_basis(uE, vE, uN, vN, max_speed, wind_dir_deg)
    dt = compute_stable_dt(u_bound, v_bound, diffusivity_m2s, dx, cfl_safety=cfl_safety)
    n_steps = int(math.ceil(duration_s / dt))
    dt = duration_s / n_steps

    # Source volumetric rate in (mg/m^3)/s into the source cell of volume dx*dx*H_mix
    cell_vol_m3 = dx * dx * mixing_height_m
    src_rate_mg_m3_s = (leak_rate_kgs * 1e6) / cell_vol_m3
    src_i, src_j = src_ij
    rec_i, rec_j = rec_ij

    C = np.zeros((ny, nx), dtype=np.float64)
    rng = np.random.default_rng(seed)
    u_prime = 0.0
    th_prime = 0.0

    ux0, uy0 = met_wind_to_cartesian(1.0, wind_dir_deg)
    agents = init_pedestrians(
        fluid_mask,
        dx,
        n_agents,
        rng,
        src_xy=((src_i + 0.5) * dx, (src_j + 0.5) * dx),
    )

    times = np.zeros(n_steps + 1, dtype=np.float64)
    rec_ppm = np.zeros(n_steps + 1, dtype=np.float64)
    aegl1_time: float | None = None
    aegl2_time: float | None = None
    idlh_time: float | None = None
    snapshots: dict[float, np.ndarray] = {}
    snap_targets = sorted(snapshot_times_s)
    snap_idx = 0

    if sigma_u <= 0.0:
        u_cur, v_cur = combine_wind_basis(uE, vE, uN, vN, wind_speed_ms, wind_dir_deg)

    for step in range(1, n_steps + 1):
        t_cur = step * dt
        if sigma_u > 0.0:
            u_prime, th_prime = ou_gust_step(
                u_prime, th_prime, dt, tau_l_s, sigma_u, sigma_theta_deg, rng
            )
            eff_speed = max(0.1, wind_speed_ms + u_prime)
            eff_dir = (wind_dir_deg + th_prime) % 360.0
            u_cur, v_cur = combine_wind_basis(uE, vE, uN, vN, eff_speed, eff_dir)

        C = step_advection_diffusion_vec(
            C, u_cur, v_cur, diffusivity_m2s, dx, dt, fluid_mask, open_boundaries=True
        )
        if fluid_mask[src_j, src_i]:
            C[src_j, src_i] += src_rate_mg_m3_s * dt

        C_ppm_field = C * ppm_factor
        val_rec = float(C_ppm_field[rec_j, rec_i])
        times[step] = t_cur
        rec_ppm[step] = val_rec

        if aegl1_time is None and val_rec >= AEGL1_PPM:
            aegl1_time = t_cur
        if aegl2_time is None and val_rec >= AEGL2_PPM:
            aegl2_time = t_cur
        if idlh_time is None and val_rec >= IDLH_PPM:
            idlh_time = t_cur

        if n_agents > 0:
            step_pedestrians(
                agents,
                C_ppm_field,
                fluid_mask,
                dx,
                dt,
                src_xy=((src_i + 0.5) * dx, (src_j + 0.5) * dx),
                upwind_vec=(-ux0, -uy0),
            )

        while snap_idx < len(snap_targets) and t_cur >= snap_targets[snap_idx] - 1e-9:
            snapshots[snap_targets[snap_idx]] = C_ppm_field.copy()
            snap_idx += 1

    final_ppm = C * ppm_factor
    safe_pct = 100.0 * float(np.mean(agents["safe"] | (~agents["exposed_aegl2"]))) if n_agents else 100.0
    exposed_pct = 100.0 * float(np.mean(agents["exposed_aegl2"])) if n_agents else 0.0
    cleared_border_pct = 100.0 * float(np.mean(agents["safe"])) if n_agents else 0.0

    return {
        "dt": dt,
        "n_steps": n_steps,
        "ppm_factor": ppm_factor,
        "times": times,
        "receptor_ppm": rec_ppm,
        "final_receptor_ppm": float(rec_ppm[-1]),
        "peak_receptor_ppm": float(np.max(rec_ppm)),
        "aegl1_arrival_s": aegl1_time,
        "aegl2_arrival_s": aegl2_time,
        "idlh_arrival_s": idlh_time,
        "final_field_ppm": final_ppm,
        "snapshots_ppm": snapshots,
        "safe_unexposed_pct": safe_pct,
        "exposed_aegl2_pct": exposed_pct,
        "cleared_border_pct": cleared_border_pct,
        "agents": agents,
    }


def _init_pedestrians_batch(
    fluid_mask: np.ndarray,
    dx: float,
    k_seeds: int,
    n_agents: int,
    seed_list: list[int],
    src_xy: tuple[float, float],
    min_dist_from_src_m: float = 25.0,
) -> dict[str, np.ndarray]:
    """Initialize K independent pedestrian ensembles of size n_agents."""
    ny, nx = fluid_mask.shape
    open_cells = np.argwhere(fluid_mask)
    cx = (open_cells[:, 1] + 0.5) * dx
    cy = (open_cells[:, 0] + 0.5) * dx
    valid = open_cells[np.hypot(cx - src_xy[0], cy - src_xy[1]) >= min_dist_from_src_m]
    if len(valid) >= n_agents:
        open_cells = valid

    px = np.empty((k_seeds, n_agents), dtype=np.float32)
    py = np.empty((k_seeds, n_agents), dtype=np.float32)
    speeds = np.empty((k_seeds, n_agents), dtype=np.float32)
    react_delays = np.empty((k_seeds, n_agents), dtype=np.float32)

    for k, sd in enumerate(seed_list):
        rng_k = np.random.default_rng(sd + 10000)
        chosen = open_cells[rng_k.integers(0, len(open_cells), size=n_agents)]
        jx = rng_k.uniform(-0.35 * dx, 0.35 * dx, size=n_agents)
        jy = rng_k.uniform(-0.35 * dx, 0.35 * dx, size=n_agents)
        px[k] = np.clip((chosen[:, 1] + 0.5) * dx + jx, 0.5 * dx, (nx - 0.5) * dx)
        py[k] = np.clip((chosen[:, 0] + 0.5) * dx + jy, 0.5 * dx, (ny - 0.5) * dx)
        speeds[k] = np.clip(rng_k.normal(1.35, 0.18, size=n_agents), 0.8, 2.0)
        react_delays[k] = rng_k.uniform(4.0, 20.0, size=n_agents)

    return {
        "x": px,
        "y": py,
        "speed": speeds,
        "react_delay": react_delays,
        "alert_timer": np.zeros((k_seeds, n_agents), dtype=np.float32),
        "evacuating": np.zeros((k_seeds, n_agents), dtype=bool),
        "safe": np.zeros((k_seeds, n_agents), dtype=bool),
        "exposed_aegl2": np.zeros((k_seeds, n_agents), dtype=bool),
    }


def _step_pedestrians_batch(
    agents: dict[str, np.ndarray],
    C_ppm: np.ndarray,
    fluid_mask: np.ndarray,
    dx: float,
    dt_ped: float,
    src_xy: tuple[float, float],
    upwind_vec: tuple[float, float],
    k_idx: np.ndarray,
) -> None:
    """Vectorized (K, n_agents) pedestrian sensing, gradient evasion, and wall sliding."""
    ny, nx = fluid_mask.shape
    lx = np.float32(nx * dx)
    ly = np.float32(ny * dx)
    x = agents["x"]
    y = agents["y"]

    ix = np.clip((x / dx).astype(np.int32), 0, nx - 1)
    iy = np.clip((y / dx).astype(np.int32), 0, ny - 1)
    local_ppm = C_ppm[k_idx, iy, ix]

    agents["exposed_aegl2"] |= (~agents["safe"]) & (local_ppm >= AEGL2_PPM)
    dist_src = np.hypot(x - src_xy[0], y - src_xy[1])
    triggered = (local_ppm >= AEGL1_PPM) | (dist_src < 140.0)
    agents["alert_timer"] = np.where(triggered, agents["alert_timer"] + dt_ped, agents["alert_timer"])
    agents["evacuating"] |= (~agents["safe"]) & (agents["alert_timer"] >= agents["react_delay"])

    ix_l = np.clip(ix - 1, 0, nx - 1)
    ix_r = np.clip(ix + 1, 0, nx - 1)
    iy_d = np.clip(iy - 1, 0, ny - 1)
    iy_u = np.clip(iy + 1, 0, ny - 1)
    grad_x = -(C_ppm[k_idx, iy, ix_r] - C_ppm[k_idx, iy, ix_l]) / np.float32(2.0 * dx)
    grad_y = -(C_ppm[k_idx, iy_u, ix] - C_ppm[k_idx, iy_d, ix]) / np.float32(2.0 * dx)

    g_norm = np.hypot(grad_x, grad_y)
    dir_x = np.where(g_norm > 1e-3, grad_x / np.maximum(g_norm, 1e-9), np.float32(upwind_vec[0]))
    dir_y = np.where(g_norm > 1e-3, grad_y / np.maximum(g_norm, 1e-9), np.float32(upwind_vec[1]))

    to_edge_x = np.where(x < np.float32(0.5) * lx, np.float32(-1.0), np.float32(1.0))
    to_edge_y = np.where(y < np.float32(0.5) * ly, np.float32(-1.0), np.float32(1.0))
    dist_x = np.minimum(x, lx - x)
    dist_y = np.minimum(y, ly - y)
    edge_x = np.where(dist_x <= dist_y, to_edge_x, np.float32(0.0))
    edge_y = np.where(dist_y < dist_x, to_edge_y, np.float32(0.0))

    move_x = np.float32(0.65) * dir_x + np.float32(0.35) * edge_x + np.float32(0.15 * upwind_vec[0])
    move_y = np.float32(0.65) * dir_y + np.float32(0.35) * edge_y + np.float32(0.15 * upwind_vec[1])
    m_norm = np.maximum(np.hypot(move_x, move_y), np.float32(1e-9))
    move_x /= m_norm
    move_y /= m_norm

    active = agents["evacuating"] & (~agents["safe"])
    step_dist = agents["speed"] * np.float32(dt_ped)
    cand_x = x + np.where(active, move_x * step_dist, np.float32(0.0))
    cand_y = y + np.where(active, move_y * step_dist, np.float32(0.0))

    reached_border = (cand_x <= 10.0) | (cand_x >= lx - 10.0) | (cand_y <= 10.0) | (cand_y >= ly - 10.0)
    agents["safe"] |= active & reached_border & (local_ppm < AEGL2_PPM)

    cand_x = np.clip(cand_x, np.float32(0.5 * dx), lx - np.float32(0.5 * dx))
    cand_y = np.clip(cand_y, np.float32(0.5 * dx), ly - np.float32(0.5 * dx))

    c_ix = np.clip((cand_x / dx).astype(np.int32), 0, nx - 1)
    c_iy = np.clip((cand_y / dx).astype(np.int32), 0, ny - 1)
    free_both = fluid_mask[c_iy, c_ix]
    free_x = fluid_mask[iy, c_ix]
    free_y = fluid_mask[c_iy, ix]

    new_x = np.where(free_both, cand_x, np.where(free_x, cand_x, x))
    new_y = np.where(free_both, cand_y, np.where(free_y, cand_y, y))
    still_moving = active & (~agents["safe"])
    agents["x"] = np.where(still_moving, new_x, x)
    agents["y"] = np.where(still_moving, new_y, y)


def run_ensemble_batch(
    building_mask: np.ndarray,
    uE: np.ndarray,
    vE: np.ndarray,
    uN: np.ndarray,
    vN: np.ndarray,
    src_ij: tuple[int, int],
    rec_ij: tuple[int, int],
    wind_speed_ms: float,
    wind_dir_deg: float,
    leak_rate_kgs: float,
    diffusivity_m2s: float,
    temp_c: float = 29.0,
    pressure_hpa: float = 1011.0,
    sigma_u: float = 0.0,
    sigma_theta_deg: float = 10.0,
    tau_l_s: float = 12.0,
    dx: float = 5.0,
    duration_s: float = 120.0,
    mixing_height_m: float = DEFAULT_MIXING_HEIGHT_M,
    cfl_safety: float = 0.70,
    seeds: Iterable[int] = range(100, 150),
    n_agents: int = 120,
    gust_update_s: float = 0.5,
) -> dict[str, Any]:
    """Run K seeds simultaneously in a 3D batched NumPy float32 solver with precomputed coefficients."""
    seed_list = list(seeds)
    k_seeds = len(seed_list)
    clean_b = remove_enclosed_fluid_pockets(building_mask)
    fluid_mask = clean_b == 0
    ny, nx = clean_b.shape
    ppm_factor = compute_ppm_factor(temp_c, pressure_hpa)

    max_speed = max(wind_speed_ms + 2.5 * sigma_u, 0.5)
    u_bound, v_bound = combine_wind_basis(uE, vE, uN, vN, max_speed, wind_dir_deg)
    dt_max = compute_stable_dt(u_bound, v_bound, diffusivity_m2s, dx, cfl_safety=cfl_safety)
    steps_target = max(1, int(math.ceil(duration_s / dt_max)))
    steps_per_outer = max(1, int(round(gust_update_s / dt_max)))
    n_outer = max(1, int(math.ceil(steps_target / steps_per_outer)))
    n_total = n_outer * steps_per_outer
    dt = duration_s / n_total
    dt_outer = steps_per_outer * dt

    uE32 = np.asarray(uE, dtype=np.float32)
    vE32 = np.asarray(vE, dtype=np.float32)
    uN32 = np.asarray(uN, dtype=np.float32)
    vN32 = np.asarray(vN, dtype=np.float32)
    int_x = (fluid_mask[:, :-1] & fluid_mask[:, 1:]).astype(np.float32)
    int_y = (fluid_mask[:-1, :] & fluid_mask[1:, :]).astype(np.float32)
    f_l = fluid_mask[:, 0].astype(np.float32)
    f_r = fluid_mask[:, -1].astype(np.float32)
    f_b = fluid_mask[0, :].astype(np.float32)
    f_t = fluid_mask[-1, :].astype(np.float32)

    d_dx = np.float32(diffusivity_m2s / dx)
    dt_dx = np.float32(dt / dx)
    src_i, src_j = src_ij
    rec_i, rec_j = rec_ij
    src_add = np.float32(((leak_rate_kgs * 1e6) / (dx * dx * mixing_height_m)) * dt)

    C = np.zeros((k_seeds, ny, nx), dtype=np.float32)
    fx = np.zeros((k_seeds, ny, nx + 1), dtype=np.float32)
    fy = np.zeros((k_seeds, ny + 1, nx), dtype=np.float32)

    u_prime = np.zeros(k_seeds, dtype=np.float64)
    th_prime = np.zeros(k_seeds, dtype=np.float64)
    rng_batch = np.random.default_rng(seed_list[0] if seed_list else 42)
    decay = math.exp(-dt_outer / max(tau_l_s, 1e-6))
    std_scale = math.sqrt(max(1.0 - decay * decay, 0.0))

    ux0, uy0 = met_wind_to_cartesian(1.0, wind_dir_deg)
    agents = None
    k_idx = np.arange(k_seeds)[:, None]
    if n_agents > 0:
        agents = _init_pedestrians_batch(
            fluid_mask, dx, k_seeds, n_agents, seed_list, ((src_i + 0.5) * dx, (src_j + 0.5) * dx)
        )

    peak_ppm = np.zeros(k_seeds, dtype=np.float64)
    aegl1_arr = np.full(k_seeds, np.nan, dtype=np.float64)
    aegl2_arr = np.full(k_seeds, np.nan, dtype=np.float64)
    idlh_arr = np.full(k_seeds, np.nan, dtype=np.float64)

    def _build_coeffs(ux_vec: np.ndarray, uy_vec: np.ndarray):
        ux32 = ux_vec.astype(np.float32)[:, None, None]
        uy32 = uy_vec.astype(np.float32)[:, None, None]
        u = ux32 * uE32 + uy32 * uN32
        v = ux32 * vE32 + uy32 * vN32
        u_ix = u[:, :, 1:-1]
        v_iy = v[:, 1:-1, :]
        ax_l = (np.maximum(u_ix, 0.0) + d_dx) * int_x
        ax_r = (np.minimum(u_ix, 0.0) - d_dx) * int_x
        ay_b = (np.maximum(v_iy, 0.0) + d_dx) * int_y
        ay_t = (np.minimum(v_iy, 0.0) - d_dx) * int_y
        ul_o = np.minimum(u[:, :, 0], 0.0) * f_l
        ur_o = np.maximum(u[:, :, -1], 0.0) * f_r
        vb_o = np.minimum(v[:, 0, :], 0.0) * f_b
        vt_o = np.maximum(v[:, -1, :], 0.0) * f_t
        return ax_l, ax_r, ay_b, ay_t, ul_o, ur_o, vb_o, vt_o

    if sigma_u <= 0.0:
        ux_det, uy_det = met_wind_to_cartesian(wind_speed_ms, wind_dir_deg)
        coeffs = _build_coeffs(np.full(k_seeds, ux_det), np.full(k_seeds, uy_det))

    t_cur = 0.0
    src_open = bool(fluid_mask[src_j, src_i])
    for _ in range(n_outer):
        if sigma_u > 0.0:
            u_prime = u_prime * decay + sigma_u * std_scale * rng_batch.standard_normal(k_seeds)
            th_prime = th_prime * decay + sigma_theta_deg * std_scale * rng_batch.standard_normal(k_seeds)
            eff_speed = np.clip(wind_speed_ms + u_prime, 0.1, max_speed)
            eff_dir = np.deg2rad((wind_dir_deg + th_prime) % 360.0)
            coeffs = _build_coeffs(-eff_speed * np.sin(eff_dir), -eff_speed * np.cos(eff_dir))

        ax_l, ax_r, ay_b, ay_t, ul_o, ur_o, vb_o, vt_o = coeffs
        for _ in range(steps_per_outer):
            t_cur += dt
            fx[:, :, 1:-1] = ax_l * C[:, :, :-1] + ax_r * C[:, :, 1:]
            fy[:, 1:-1, :] = ay_b * C[:, :-1, :] + ay_t * C[:, 1:, :]
            fx[:, :, 0] = ul_o * C[:, :, 0]
            fx[:, :, -1] = ur_o * C[:, :, -1]
            fy[:, 0, :] = vb_o * C[:, 0, :]
            fy[:, -1, :] = vt_o * C[:, -1, :]
            C -= dt_dx * ((fx[:, :, 1:] - fx[:, :, :-1]) + (fy[:, 1:, :] - fy[:, :-1, :]))
            if src_open:
                C[:, src_j, src_i] += src_add

            rec_now = C[:, rec_j, rec_i].astype(np.float64) * ppm_factor
            peak_ppm = np.maximum(peak_ppm, rec_now)
            m1 = np.isnan(aegl1_arr) & (rec_now >= AEGL1_PPM)
            if np.any(m1):
                aegl1_arr[m1] = t_cur
            m2 = np.isnan(aegl2_arr) & (rec_now >= AEGL2_PPM)
            if np.any(m2):
                aegl2_arr[m2] = t_cur
            m3 = np.isnan(idlh_arr) & (rec_now >= IDLH_PPM)
            if np.any(m3):
                idlh_arr[m3] = t_cur

        if agents is not None:
            _step_pedestrians_batch(
                agents,
                C * np.float32(ppm_factor),
                fluid_mask,
                dx,
                dt_outer,
                ((src_i + 0.5) * dx, (src_j + 0.5) * dx),
                (-ux0, -uy0),
                k_idx,
            )

    final_rec = C[:, rec_j, rec_i].astype(np.float64) * ppm_factor
    if agents is not None:
        safe_pct = 100.0 * np.mean(agents["safe"] | (~agents["exposed_aegl2"]), axis=1)
    else:
        safe_pct = np.full(k_seeds, 100.0, dtype=np.float64)

    ci_scale = (1.96 / math.sqrt(k_seeds)) if k_seeds > 1 else 0.0
    mean_pk = float(np.mean(peak_ppm))
    ci_pk = float(np.std(peak_ppm, ddof=1) * ci_scale) if k_seeds > 1 else 0.0
    mean_sf = float(np.mean(safe_pct))
    ci_sf = float(np.std(safe_pct, ddof=1) * ci_scale) if k_seeds > 1 else 0.0

    return {
        "dt": float(dt),
        "n_steps": int(n_total),
        "n_outer": int(n_outer),
        "steps_per_outer": int(steps_per_outer),
        "ppm_factor": float(ppm_factor),
        "peak_receptor_ppm": peak_ppm,
        "final_receptor_ppm": final_rec,
        "mean_peak_ppm": mean_pk,
        "ci95_peak_ppm": ci_pk,
        "safe_unexposed_pct": safe_pct,
        "mean_safe_pct": mean_sf,
        "ci95_safe_pct": ci_sf,
        "aegl1_arrival_s": aegl1_arr,
        "aegl2_arrival_s": aegl2_arr,
        "idlh_arrival_s": idlh_arr,
        "breached_aegl1_frac": float(np.mean(~np.isnan(aegl1_arr))),
        "breached_aegl2_frac": float(np.mean(~np.isnan(aegl2_arr))),
    }
