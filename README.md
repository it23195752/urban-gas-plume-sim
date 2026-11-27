# Urban Toxic Gas Plume Dispersion & Evacuation Simulator

Interactive 2D finite-volume advection–diffusion, incompressible potential-flow deflection, Ornstein–Uhlenbeck turbulence, and pedestrian evacuation modeling over real OpenStreetMap building footprints and 2024 Open-Meteo ERA5 weather archives across Sri Lankan coastal and highland cities.

---

## Live Demo & Notebook

- **Interactive Web Demo (GitHub Pages):** [https://it23195752.github.io/urban-gas-plume-sim/](https://it23195752.github.io/urban-gas-plume-sim/)
- **Google Colab Notebook:** [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/it23195752/urban-gas-plume-sim/blob/main/notebook/urban-gas-plume-sim.ipynb)

---

## Preview

![Live Web Demo Screenshot](figures/demo-screenshot.png)

---

## Problem and Question

Standard emergency dispersion tables assume a flat, unobstructed open field. In real cities, buildings block crosswinds, compress streamlines into high-speed street canyons, create low-wind wake pockets that trap gas, and force pedestrians to evacuate around impassable blocks rather than along straight radial paths. Altitude further alters local air density: highland Kandy ($\approx 505\text{ m}$ ASL, mean $954.3\text{ hPa}$) has higher ideal-gas molar volume ($V_m = RT/P$) than coastal Colombo ($\approx 16\text{ m}$ ASL, mean $1007.9\text{ hPa}$), amplifying volumetric $\text{ppm}$ concentrations for an identical $\text{mg/m}^3$ mass load.

This simulator answers:
> *Under real OpenStreetMap building footprints and genuine 2024 ERA5 historical meteorological regimes (calm morning inversions, coastal sea breezes, southwest monsoons, and northeast monsoons), how rapidly do hazardous anhydrous ammonia ($\text{NH}_3$, **EPA AEGL-1 = 30 ppm**, **AEGL-2 = 220 ppm**) concentrations reach downwind pedestrian corridors, and what fraction of pedestrians evacuate safely across coastal versus highland street layouts?*

---

## Quick Start

### 1. Run in Google Colab (Zero Local Setup)
Click the **Open in Colab** badge above and select **Runtime → Run all**. The first cell automatically downloads `data/presets_bundle.json` if running outside a cloned checkout and executes all four automated `assert` verification checks, 800 coupled 50-seed Monte Carlo simulations, sensitivity sweeps, and vectorization benchmarks in **~2.7 minutes** on a standard 2-vCPU Colab VM (**~1.9 minutes** locally).

### 2. Run Locally (Python 3.10+)
```bash
git clone https://github.com/it23195752/urban-gas-plume-sim.git
cd urban-gas-plume-sim
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
jupyter notebook notebook/urban-gas-plume-sim.ipynb
```

### 3. Open the Client-Side Web Demo
Simply double-click [`docs/index.html`](docs/index.html) in Chrome, Edge, or Firefox—or open the live GitHub Pages URL above. No backend server, build step, or API key is required.

---

## User Guide

See [`USER_GUIDE.md`](USER_GUIDE.md) for an annotated walkthrough of all 8 UI zones, parameter ranges, ERA5 hourly time-travel scenarios, "Try This" experiments, and the automated **Run Benchmark Check** (`3964.5411 ppm`, `0.0000%` discrepancy vs. Python notebook).

---

## Model and Mathematics Summary

Full derivations, boundary conditions, discretizations, and numerical stability proofs are documented in [`THEORY.md`](THEORY.md). Briefly, the simulator couples four mathematical layers on a $400\text{ m} \times 400\text{ m}$ Cartesian finite-volume grid ($80 \times 80$ cells, $\Delta x = 5.0\text{ m}$, $H_{\text{mix}} = 10\text{ m}$):

1. **Incompressible Potential-Flow Wind Field around Buildings:**
   $$\nabla^2 \phi = 0 \quad \text{in fluid}, \qquad \mathbf{u} = \nabla \phi \text{ on staggered faces}, \qquad \frac{\partial \phi}{\partial n} = 0 \text{ on building walls}$$
   Two linear unit basis fields ($\mathbf{u}_E, \mathbf{u}_N$) are precomputed via sparse Cholesky/LU (`scipy.sparse.linalg.spsolve`, discrete $|\nabla\cdot\mathbf{u}|_{\max} \le 5.5\times 10^{-14}\,\text{s}^{-1}$) and combined at runtime for arbitrary wind speeds and directions.

2. **Conservative Finite-Volume Advection–Diffusion PDE:**
   $$\frac{\partial C}{\partial t} + \nabla\cdot(\mathbf{u}C) = \nabla\cdot(D\,\nabla C) + S(x,y,t)$$
   Discretized via first-order upwind advection, second-order central diffusion, strict zero-flux wall boundaries, and Forward Euler integration obeying the 2D advection–diffusion CFL criterion:
   $$\Delta t \le c_{\text{safe}} \left(\max_{i,j}\frac{|u_{i,j}| + |v_{i,j}|}{\Delta x} + \frac{4D}{\Delta x^2}\right)^{-1}$$

3. **Ornstein–Uhlenbeck Stochastic Wind Turbulence & Ideal-Gas Pressure Conversion:**
   Exact discrete-time OU updates perturb speed and wind angle ($\tau_L = 12\text{ s}$) across $N = 50$ independent seeds, while $C_{\text{ppm}} = C_{\text{mg/m}^3} \cdot \frac{1000\,R\,T}{P\,M_w}$ captures altitude pressure differences.

4. **Reactive Pedestrian Evacuation Layer:**
   $120$ agents per run track local exposure, trigger evacuation after AEGL-1/proximity reaction delays, steer along $-\nabla C$ + perimeter escape with building wall-sliding collision avoidance, and record **AEGL-2 ($220\text{ ppm}$)** exposure status.

---

## Verification Summary

All four automated `assert` checks execute cleanly inside `notebook/urban-gas-plume-sim.ipynb` (Section 4) and `src/plume_sim.py`:

| Check | Hypothesis Tested | Observed Result | Threshold | Status |
| :--- | :--- | :--- | :---: | :---: |
| **Check 1** | 2D open-field advected Gaussian puff ($128^2$) | Rel $L_2 = \mathbf{4.51\%}$ | $< 5.00\%$ | **PASS** |
| **Check 2** | Dual grid-refinement scaling ($32^2 \to 256^2$) | Slopes **$0.889$** (adv-diff), **$2.033$** (pure diff) | $\approx 1.0$, $\approx 2.0$ | **PASS** |
| **Check 3** | Colombo Fort OSM wall zero-leak & mass conservation | Wall max **$0.0$**, mass err **$1.94 \times 10^{-16}$**, div **$3.58 \times 10^{-8}$** | $< 10^{-10}$ mass | **PASS** |
| **Check 4** | CFL stability ($c=0.45$) vs. deliberate violation ($c=2.5$) | Stable $\max = 3.94$; $c=2.5$ diverges exponentially | Finite vs. blow-up | **PASS** |
| **Web Parity** | JS client engine vs. Python Section 5.1 benchmark | **`3964.5411`** vs. **`3964.5411 ppm`** (**`0.0000%`**) | $\le \pm 5.0\%$ | **PASS** |

![Grid Refinement Convergence Plot](figures/verification_convergence.png)

---

## Concepts Applied

This project integrates numerical partial differential equation solvers (conservative upwind finite-volume advection–diffusion with explicit Forward Euler stepping and CFL stability control), continuum fluid mechanics from first principles (Laplace potential flow around impermeable boundaries guaranteeing $\nabla\cdot\mathbf{u} = 0$), lattice/cellular grid representations with synchronous two-grid updates and zero-flux boundary rules, input modeling via empirical Pasquill–Gifford stability classification of real historical reanalysis data, continuous-time Ornstein–Uhlenbeck stochastic processes for wind turbulence, Monte Carlo ensemble estimation with 50 independent seeds and 95% confidence intervals grounded in the law of large numbers, reactive agent-based pedestrian evacuation dynamics, and high-throughput NumPy array vectorization and batching.

---

## Results, Limitations and Future Work

### Key Quantitative Findings ($N = 50$ Monte Carlo Seeds, 120s, 120 Pedestrians, 10 kg/s NH₃)

| Site (Elevation) | ERA5 Regime | Wind ($U_0$) | Peak Receptor ppm (95% CI) | AEGL-1 / AEGL-2 Arrival | Safe Evacuation % |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **Colombo Fort** (`16 m`) | SW Monsoon (`2024-05-22`) | 9.14 m/s | **`4760.3 ± 386.3`** | `20.9s` / `24.7s` | **`74.1 ± 1.3%`** |
| **Malabe Campus Corridor** (`25 m`) | SW Monsoon (`2024-05-22`) | 7.46 m/s | **`5213.3 ± 381.6`** | `29.5s` / `34.2s` | **`72.5 ± 1.0%`** |
| **Kandy City Centre** (`505 m`) | SW Monsoon (`2024-05-22`) | 7.97 m/s | **`3181.5 ± 391.7`** | `21.5s` / `26.1s` | **`75.8 ± 1.1%`** |
| **Open Field Baseline** (`16 m`) | SW Monsoon (`2024-05-22`) | 9.14 m/s | **`3471.3 ± 268.6`** | `14.1s` / `16.2s` | **`83.4 ± 1.2%`** |
| **Colombo Fort** (`16 m`) | Sea Breeze (`2024-03-04`) | 5.57 m/s | **`612.0 ± 224.5`** | `58.9s` / `73.0s` | **`82.0 ± 1.2%`** |
| **Malabe Campus Corridor** (`25 m`) | Sea Breeze (`2024-03-04`) | 5.25 m/s | **`1463.9 ± 363.6`** | `46.6s` / `59.8s` | **`79.4 ± 1.3%`** |

1. **Street-Canyon Amplification:** Under aligned SW monsoon winds, Colombo Fort's tight building corridors ($\lambda_p = 0.359$) elevate peak downwind receptor concentration by **+37.1%** over the unobstructed Open Field (`4760.3` vs. `3471.3 ppm`) and cut whole-district safe evacuation clearance by **9.3 percentage points** (`74.1%` vs. `83.4%`). Conversely, under NE monsoon or morning inversion wind bearings pointing away from the NE sensor, receptor exposures drop to `0.0 ppm`, while physical obstacle congestion still lowers whole-district evacuation safety relative to open ground (`88.9%–93.5%` vs. `97.4%`).
2. **Directional Sensitivity & Altitude Effect:** One-at-a-time and 16-angle polar sweeps confirm that a $\pm 20^\circ$ wind-direction shift swings downwind receptor exposure by **$+31.6\% / -99.3\%$**, while highland Kandy ($\sim 954.3\text{ hPa}$) increases volumetric ppm concentration by **+5.9%** relative to sea level (`1013 hPa`) for the same gas mass density.
3. **Performance Engineering:** Replacing pure nested Python loops with 2D NumPy slice vectorization achieves **`94.2×`** speedup at $80\times 80$ and **`110.8×`** peak slicing at $100\times 100$ (`40.06 Mcell/s`) on a live 2-vCPU Google Colab Xeon VM (**`119.5×`** at $128\times 128$, `61.61 Mcell/s` on a local Apple Silicon workstation). Compounding slicing with 3D `float32` seed batching yields **`17.9×`** batch speedup on Colab (`~154.0 s` $\to$ `8.62 s`; **`21.9×`** locally: `~76.1 s` $\to$ `3.47 s`), finishing all 800 stochastic runs in **`81.0 s`** on live Colab (**`29.8 s`** locally) for an end-to-end 20-cell execution time of **`2m 42s`** on Colab (**`1m 54s`** locally).

### Limitations & Future Work
- **Depth-averaged 2D canopy:** Assumes uniform $10\text{ m}$ vertical mixing; dense-gas gravity slumping ($\text{Cl}_2$) or buoyant thermal rise require 3D or shallow-water two-layer extensions.
- **Potential flow vs. viscous wakes:** Captures obstacle blockage, channeling, and Venturi acceleration cleanly without leeward vortex shedding; adding an explicit vorticity/viscous projection solver or adaptive mesh refinement around leaky valves is a natural next step.

---

## Key References

See [`REFERENCES.md`](REFERENCES.md) for the complete annotated IEEE bibliography (16 sources with verified DOIs and URLs), including Pasquill (1961), Oke (1988), Hanna & Britter (2002), Tominaga & Stathopoulos (2013), Blocken (2015), Courant–Friedrichs–Lewy (1928/1967), LeVeque (2002), Uhlenbeck & Ornstein (1930), Helbing *et al.* (2000), NRC AEGL Ammonia (2008), Hersbach *et al.* ERA5 (2020), and OpenStreetMap (ODbL 1.0).

---

## AI-Assistance Note

Generative AI coding and research tools assisted with scaffolding the finite-volume solver, building the OpenStreetMap/ERA5 fetch pipeline, and structuring the `p5.js` web frontend. All physical equations, AEGL toxicological thresholds (including correcting EPA 30-min AEGL-2 from 160 ppm to 220 ppm), sub-grid numerical diffusion limits, convergence tests, and cross-language verification benchmarks were independently verified via automated `assert` checks and unit tests.

---

## Licence and Data Credits

- **Code (`src/`, `docs/`, `notebook/`):** Released under the [MIT License](LICENSE).
- **Urban Building Footprints:** Derived from [OpenStreetMap](https://www.openstreetmap.org/copyright) contributors via the Overpass API under **ODbL 1.0**.
- **Historical Weather Records:** Derived from 2024 hourly ERA5 reanalysis via the [Open-Meteo Historical Weather API](https://open-meteo.com/en/docs/historical-weather-api) (Hersbach *et al.*, Copernicus C3S / ECMWF) under **CC BY 4.0**.
- **Toxicological Thresholds:** U.S. EPA / National Research Council *Acute Exposure Guideline Levels for Selected Airborne Chemicals*, Vol. 6 (Ammonia, 2008).
