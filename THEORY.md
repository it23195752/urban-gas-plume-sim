# Theory and Mathematics

## 1. Problem Formulation

Accidental ground-level releases of toxic industrial gases (such as anhydrous ammonia, $\text{NH}_3$) inside dense urban districts deviate strongly from classical open-field Gaussian plume predictions. Buildings act as impermeable physical obstacles that deflect ambient wind around corners, accelerate flow through narrow street canyons, and shelter low-wind recirculation pockets behind facades. In addition, ambient air pressure decreases with city elevation, increasing volumetric mixing ratios ($\text{ppm}$) for a fixed mass density ($\text{mg/m}^3$) at highland elevations compared with sea level.

This simulation answers: *Under real OpenStreetMap building geometries and historical 2024 ERA5 weather regimes, how rapidly do hazardous ammonia concentrations—measured against EPA 30-min **AEGL-1 (30 ppm)** alert and **AEGL-2 (220 ppm)** escape-impairment thresholds—reach key pedestrian corridors, and what fraction of pedestrians safely evacuate across contrasting coastal and highland urban morphologies?*

---

## 2. Assumptions

1. **Depth-averaged 2D urban canopy ($H_{\text{mix}} = 10\,\text{m}$):** Gas spreads inside a well-mixed pedestrian breathing layer of effective height $H_{\text{mix}} = 10\,\text{m}$ over a $400\,\text{m} \times 400\,\text{m}$ horizontal domain ($80 \times 80$ grid, $\Delta x = \Delta y = 5.0\,\text{m}$). Vertical thermal lofting above building rooftops is neglected, making near-field ground estimates conservative.
2. **Incompressible potential-flow wind field:** Mean street-level flow $\mathbf{u}(x,y,t)$ responds quasi-steadily to ambient wind $\mathbf{U}(t)$ by solving Laplace's equation ($\nabla^2 \phi = 0$) around impermeable building footprints. This captures stagnation zones and street-canyon acceleration while remaining fast enough for real-time interactive simulation.
3. **Zero-flux building walls & open outflow boundaries:** Gas cannot penetrate or adsorb onto solid walls ($\nabla C \cdot \mathbf{n} = 0$); outer domain faces use upwind advection with clean-air inflow ($C_{\text{ext}} = 0$).
4. **Neutral-buoyancy trace scalar & ideal-gas mixing ratio:** Trace concentration behaves as a passive scalar converted locally to $\text{ppm}$ using site temperature $T$ and barometric surface pressure $P$.
5. **Reactive gradient-following pedestrians:** Street pedestrians detect hazard when local concentration crosses AEGL-1 or within an emergency alert radius, experience heterogeneous reaction delays, and evacuate along $-\nabla C$ combined with perimeter escape while sliding along building boundaries.

---

## 3. Model Equations

### 3.1 Ambient Meteorological Wind & Potential-Flow Basis

Given 10 m wind speed $U_0$ ($\text{m/s}$) and meteorological *from*-direction $\theta_{\text{met}}$ (degrees clockwise from North), the Cartesian wind vector in East ($+x$) and North ($+y$) coordinates is:

$$U_x = -U_0 \sin(\theta_{\text{met}}), \qquad U_y = -U_0 \cos(\theta_{\text{met}})$$

On open street cells ($B(i,j)=0$), solving the 2D Laplace equation $\nabla^2 \phi = 0$ with wall impermeability $\partial\phi/\partial n = 0$ on building faces yields unit basis velocities $(u^{(E)}, v^{(E)})$ for $+x$ flow and $(u^{(N)}, v^{(N)})$ for $+y$ flow. By linearity, any time-varying wind $(U_x(t), U_y(t))$ produces a strictly divergence-free ($\nabla \cdot \mathbf{u} = 0$) staggered face velocity field:

$$u_{i+1/2,j}(t) = U_x(t)\,u^{(E)}_{i+1/2,j} + U_y(t)\,u^{(N)}_{i+1/2,j}, \qquad v_{i,j+1/2}(t) = U_x(t)\,v^{(E)}_{i,j+1/2} + U_y(t)\,v^{(N)}_{i,j+1/2}$$

### 3.2 2D Advection–Diffusion Transport PDE

$$
\frac{\partial C}{\partial t} + \nabla \cdot (\mathbf{u} C) = \nabla \cdot (D \nabla C) + S(x,y,t)
$$

where $S(x_s, y_s, t) = \dot{m}_{\text{leak}} / (\Delta x^2 H_{\text{mix}})$ injects mass into the leak cell.

### 3.3 Altitude-Aware Ideal-Gas Conversion ($\text{mg/m}^3 \to \text{ppm}$)

$$
V_m(T, P) = \frac{R (T + 273.15)}{100\,P}\;[\text{m}^3/\text{mol}], \qquad C_{\text{ppm}} = C_{\text{mg/m}^3} \cdot \frac{1000\,V_m(T, P)}{M_w}
$$

### 3.4 Stochastic Ornstein–Uhlenbeck Wind Gusts

Speed fluctuations $u'(t)$ and directional perturbations $\theta'(t)$ evolve as mean-reverting Gaussian Markov processes across $N=50$ random seeds (`100..149`):

$$
u'_{n+1} = u'_n e^{-\Delta t / \tau_L} + \sigma_u \sqrt{1 - e^{-2\Delta t / \tau_L}}\,\xi_n, \qquad \xi_n \sim \mathcal{N}(0, 1)
$$

### Parameter Definitions

| Symbol | Meaning | Units | Value / Range | Source |
|---|---|---|---|---|
| $C(x,y,t)$ | Depth-averaged $\text{NH}_3$ mass concentration | $\text{mg/m}^3$ | $\ge 0$ | Computed PDE state |
| $C_{\text{ppm}}$ | Volumetric $\text{NH}_3$ mixing ratio | $\text{ppm}$ | $\ge 0$ | Ideal-gas law from $(T, P)$ |
| $U_0, \theta_{\text{met}}$ | 10 m wind speed and FROM direction | $\text{m/s},\,^\circ$ | $0.5\text{–}12\,\text{m/s}$, $0\text{–}355^\circ$ | Open-Meteo ERA5 (2024) |
| $D$ | Turbulent eddy diffusivity | $\text{m}^2/\text{s}$ | $0.5\text{–}12.0$ | Calibrated via Pasquill class + $\lambda_p$ |
| $\sigma_u, \tau_L$ | Gust std. dev. & Lagrangian timescale | $\text{m/s},\,\text{s}$ | $0.2\text{–}3.5\,\text{m/s}$, $12\,\text{s}$ | ERA5 gust excess $(U_g - U_0)/2.5$ |
| $Q$ | Continuous $\text{NH}_3$ leak mass rate | $\text{kg/s}$ | $1.0\text{–}25.0$ | Scenario input ($10\,\text{kg/s}$ nominal) |
| $H_{\text{mix}}$ | Urban canopy mixing layer depth | $\text{m}$ | $10.0$ | Canopy layer approximation |
| $M_w$ | Molar mass of anhydrous ammonia ($\text{NH}_3$) | $\text{g/mol}$ | $17.031$ | Standard stoichiometry |
| $T, P$ | Air temperature and surface pressure | $^\circ\text{C},\,\text{hPa}$ | ERA5 site hourly | Open-Meteo ERA5 (2024) |
| $\Delta x, \Delta t$ | Grid spacing and explicit time step | $\text{m},\,\text{s}$ | $5.0\,\text{m}$, CFL-bounded | Method of Lines / CFL ($\le 0.45$) |
| $v_k, \tau_{r,k}$ | Pedestrian walking speed & reaction delay | $\text{m/s},\,\text{s}$ | $\mathcal{N}(1.35, 0.18^2)$, $U(4,20)$ | Pedestrian dynamics literature |

---

## 4. Numerical Method

1. **Sparse Potential-Flow Solver:** The 5-point cell-centered Poisson/Laplace matrix on connected open street cells ($B=0$) is solved once per urban geometry via `scipy.sparse.linalg.spsolve`, yielding exact face-staggered velocity bases with discrete divergence $< 10^{-13}$.
2. **Conservative Finite-Volume Upwind Discretization:** Spatial derivatives are discretized on a uniform Cartesian grid using first-order upwind fluxes for advection (guaranteeing monotonicity and non-negativity near sharp building corners) and second-order central differences for turbulent diffusion. Fluxes across any solid face are explicitly zeroed.
3. **Synchronous Two-Grid Time Integration (Method of Lines):** Explicit Forward Euler advances a fresh state array $C^{n+1}$ from $C^n$ (never mutating in place), strictly respecting the 2D advection–diffusion CFL limit:
   $$\Delta t = 0.45 \cdot \left[\max_{i,j}\left(\frac{|u_{i,j}|}{\Delta x} + \frac{|v_{i,j}|}{\Delta y} + \frac{4D}{\Delta x^2}\right)\right]^{-1}$$
4. **Numerical Diffusion Note:** On a grid of spacing $\Delta x$, first-order upwind advection introduces predictable numerical diffusivity $D_{\text{num}} \approx \frac{1}{2}|u|\Delta x(1 - |u|\Delta t/\Delta x)$, giving global convergence order $\mathcal{O}(\Delta x)$ in advection-dominated regimes and $\mathcal{O}(\Delta x^2)$ under pure central diffusion.

---

## 5. Verification

| Check | Expected | Obtained | Pass? |
|---|---|---|---|
| Closed-form 2D Gaussian puff ($128^2$, $t=20\,\text{s}$) | Relative $L_2 < 5.0\%$ | Measured $< 5.0\%$ (`assert`) | Yes |
| Grid refinement order ($32^2 \to 256^2$, Adv–Diff) | Slope $\approx 1.00$ ($\mathcal{O}(\Delta x)$) | Fitted slope $\approx 0.89$ | Yes |
| Grid refinement order ($32^2 \to 256^2$, Pure Diff) | Slope $\approx 2.00$ ($\mathcal{O}(\Delta x^2)$) | Fitted slope $\approx 2.00$ | Yes |
| Real OSM building walls + closed-domain mass | Wall max $= 0$, rel mass err $< 10^{-10}$, div $< 10^{-11}$ | Exact $0.0$, $< 10^{-13}$ | Yes |
| CFL stability threshold | Bounded at $0.45$, blow-up at $2.5$ | Verified (`assert`) | Yes |

![Grid refinement convergence plot](figures/verification_convergence.png)

---

## 6. Concepts Applied

| Concept | Where it is used in this project |
|---|---|
| Numerical ODE/PDE solvers & Method of Lines | Forward Euler time integration, 2D CFL stability control, and grid convergence order scaling (notebook Sections 3–4) |
| Computational fluid dynamics (CFD) | Sparse potential-flow solver ($\nabla^2\phi=0$), conservative finite-volume upwind fluxes, and numerical diffusion analysis (Sections 2–4) |
| Lattice-based methods & cellular masks | Discrete OpenStreetMap building masks, zero-flux Neumann wall rules, and synchronous two-grid updates (Section 3) |
| Input modelling & random variate generation | Heterogeneous normal/uniform pedestrian speeds/delays and discrete Ornstein–Uhlenbeck wind-gust variates (Section 3 & 5) |
| Monte Carlo ensembles & confidence intervals | 50-seed stochastic replications with 95% confidence intervals across cities and historical dates (Section 5.3–5.4) |
| Agent-based modelling (ABM) | Coupled reactive pedestrian agents sensing local concentration gradients and sliding around buildings (Sections 3 & 5.3) |

---

## 7. References

See [REFERENCES.md](REFERENCES.md).
