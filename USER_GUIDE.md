# User Guide: Urban Toxic Gas Plume Dispersion & Evacuation Simulator

This guide explains how to launch, operate, and interpret the client-side interactive web demo located at `docs/index.html` and hosted on GitHub Pages at [https://it23195752.github.io/urban-gas-plume-sim/](https://it23195752.github.io/urban-gas-plume-sim/).

---

## 1. Opening the Web Demo

- **Online (GitHub Pages):** Open [https://it23195752.github.io/urban-gas-plume-sim/](https://it23195752.github.io/urban-gas-plume-sim/) in any modern desktop browser (Chrome, Edge, or Firefox).
- **Offline / Local Folder (`file://`):** Double-click `docs/index.html` directly from your file manager. No local web server, build step, or API key is required; the precomputed OpenStreetMap geometries, potential-flow velocity fields, and 2024 Open-Meteo ERA5 weather presets load cleanly via `docs/presets_data.js`, while `p5.js` and `Chart.js` load from jsDelivr CDN.

---

## 2. Annotated Interface Overview

![Annotated Web Demo Interface](figures/demo-screenshot-labelled.png)

| Callout | Interface Component | Function |
| :---: | :--- | :--- |
| **1** | **City Selector, Date & 24-Hour Time-Travel** | Select among three real Sri Lankan OpenStreetMap urban footprints (**Colombo Fort**, **Malabe Campus Corridor**, **Kandy City Centre**) plus an **Open Field** baseline, choose one of four 2024 ERA5 synoptic dates, and scrub **Hour of Day (00:00–23:00 SLT)** to replay genuine hourly wind, radiation, pressure, and stability conditions. |
| **2** | **Atmospheric & Release Sliders** | Manually override wind speed $U_0$ ($0.5\text{–}12.0\text{ m/s}$), meteorological FROM angle $\theta$ ($0^\circ\text{–}355^\circ$), ammonia leak rate $Q$ ($1.0\text{–}25.0\text{ kg/s}$), turbulent eddy diffusivity $D$ ($0.5\text{–}12.0\text{ m}^2/\text{s}$), and Ornstein–Uhlenbeck gust intensity $\sigma_u$ ($0.0\text{–}3.5\text{ m/s}$). |
| **3** | **Layers, Map Interaction & Run Controls** | Toggle the **300 wind streamline tracers** and **120 evacuating pedestrians**, switch between **Move Leak** and **Move Sensor** click modes, control **Start / Pause / Reset**, or execute **Run Benchmark Check (t = 60 s)**. |
| **4** | **Live 2D p5.js Dispersion Canvas** | Displays the $400\text{ m} \times 400\text{ m}$ domain ($5\text{ m}$ grid): dark polygons trace actual OpenStreetMap building footprints, the plasma colormap visualizes ammonia concentration ($\text{ppm}$), streaks depict divergence-free potential flow around buildings, and dots track pedestrian status (Cyan = idle, Amber = evacuating along $-\nabla C$, Green = escaped safely, Red = exposed $\ge 220\text{ ppm}$). |
| **5** | **Live KPI Strip & Altitude Molar Volume** | Tracks elapsed time (s), live receptor concentration (ppm), first **EPA AEGL-2 (220 ppm)** breach time, percentage of pedestrians remaining safe from AEGL-2, site elevation + ideal-gas molar volume $V_m = RT/P$ ($\text{L/mol}$), and active CFL time-step $\Delta t$. |
| **6** | **Receptor Concentration Time Series (`Chart.js`)** | Plots real-time receptor ammonia concentration ($\text{ppm}$) alongside horizontal dashed reference thresholds for **EPA AEGL-1 (30 ppm, 30-min irritation/alert)** and **EPA AEGL-2 (220 ppm, 30-min irreversible/escape-impairment threshold)**. |
| **7** | **Notebook Consistency Check** | Automatically runs the fixed deterministic Colombo Fort 60.0 s scenario ($U_0 = 5.0\text{ m/s}$, $\theta = 240^\circ$, $Q = 10.0\text{ kg/s}$, $D = 2.0\text{ m}^2/\text{s}$, $T = 29^\circ\text{C}$, $P = 1011\text{ hPa}$) in JavaScript and checks agreement with the Python reference (`3964.5411 ppm`) within **$\pm 5.0\%$**. |
| **8** | **About / How to Use Modal** | Opens an overlay explaining the governing physics, altitude barometric conversion, quick scenarios, limitations, and dataset licenses. |

---

## 3. Parameter & Preset Reference

### Urban Sites (400 m × 400 m, $\Delta x = 5.0\text{ m}$, $H_{\text{mix}} = 10\text{ m}$)

| Site Preset | OSM Buildings | Coverage ($\lambda_p$) | ERA5 Elevation | 2024 Mean Pressure | Ideal-Gas Boost vs. Sea Level |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Colombo Fort** | 135 polygons | 0.359 | 16 m ASL | 1007.9 hPa | Coastal reference baseline |
| **Malabe Campus Corridor** | 168 polygons | 0.187 | 25 m ASL | 1006.9 hPa | $+0.1\%$ barometric factor |
| **Kandy City Centre** | 196 polygons | 0.274 | 505 m ASL | 954.3 hPa | **$\approx +5.9\%$** higher ppm per $\text{mg/m}^3$ |
| **Open Field (Flat Baseline)** | 0 polygons | 0.000 | 16 m ASL | 1007.9 hPa | Unobstructed reference plane |

### Selected 2024 ERA5 Historical Regimes

| Preset Regime | Date (2024) | Featured Hour | Physical Meaning |
| :--- | :---: | :---: | :--- |
| **Calm Morning Inversion** | `2024-11-16` | `06:00 SLT` | Weak winds ($0.74\text{–}1.65\text{ m/s}$), stable Pasquill Class F diffusivity ($0.86\text{–}1.05\text{ m}^2/\text{s}$), low mechanical mixing. |
| **Dry-Season Sea Breeze** | `2024-03-04` | `14:00 SLT` | Strong solar heating ($>700\text{ W/m}^2$ onshore cycle) driving coastal breezy dispersion across Colombo and Malabe. |
| **SW Monsoon High-Wind** | `2024-05-22` | `15:00 SLT` | Strong southwest winds ($7.46\text{–}9.14\text{ m/s}$, $\sigma_u \approx 3.4\text{–}3.5\text{ m/s}$) driving fast corridor transport and peak downstream impacts. |
| **NE Monsoon Reversal** | `2024-12-15` | `13:00 SLT` | Reversed northeast winds directing releases opposite to the northeast receptor corridor. |

---

## 4. Recommended "Try This" Scenarios

1. **Urban Street-Canyon Amplification (SW Monsoon):**
   - Select **Colombo Fort**, **SW Monsoon High-Wind (`2024-05-22`)**, hour **`15:00 SLT`**, and click **Start**.
   - Watch streamline particles deflect around dense Fort buildings and channel plasma concentrations down York St Corridor. Around `23–25 s`, the receptor breaches **220 ppm (AEGL-2)** and climbs toward `~4,760 ppm` (with ~74%–87% of pedestrians remaining unexposed depending on elapsed evacuation).
   - Switch to **Open Field (Flat Baseline)** under the identical weather preset to verify that unobstructed flat terrain yields lower downwind peak concentration (`~3,471 ppm` in 50-seed averages) and higher evacuation clearance (`83.4%`).

2. **Altitude & Diurnal Time-Travel Comparison (Highland vs. Coast):**
   - Select **Kandy City Centre (505 m ASL)** and **Calm Morning Inversion (`2024-11-16`)**.
   - Slowly drag the **Hour of Day** slider from **`06:00 SLT`** (`950.1 hPa`, calm light wind) to **`15:00 SLT`** (`1000+` W/m² daytime warming and shifted breeze). Notice how the **Altitude / Molar Vol** card updates from sea level (`~24.9 L/mol`) to highland (`~26.0+ L/mol`), reflecting lower air density and proportionally higher volumetric ppm exposure.

3. **Notebook Verification Parity Check:**
   - Click **Run Benchmark Check (t = 60 s)**.
   - The solver executes the fixed Colombo Fort deterministic run headlessly for 60.0 s (`0.10695 s` CFL step) and displays **Notebook Ref: `3964.5411 ppm`**, **Browser Computed: `3964.5411 ppm`**, **Relative Diff: `0.0000%`**, and **`Status: PASS (<= ±5.0%)`**.

---

## 5. Known Limitations

- **2D Depth-Averaged Layer:** Vertical plume lofting above rooftops ($> 10\text{ m}$) is parameterized through a fixed uniform canopy mixing height ($H_{\text{mix}} = 10\text{ m}$).
- **Inviscid Potential-Flow Wind:** Building deflection satisfies $\nabla^2\phi = 0$ with strict slip/impermeable walls, capturing stagnation zones and Venturi street acceleration cleanly at interactive frame rates, while omitting turbulent leeward vortex shedding captured by 3D LES/RANS CFD.
- **OSM Attribute Coverage:** Where individual building heights are omitted in OpenStreetMap for Sri Lankan blocks, obstacles are extruded uniformly through the canopy layer.
