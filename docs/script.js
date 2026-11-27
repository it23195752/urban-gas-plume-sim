// Urban Toxic Gas Plume Dispersion & Evacuation Simulator — Client-Side Engine
// Strict mathematical parity with the Python finite-volume potential-flow solver.

const DOMAIN_M = 400.0;
const GRID_N = 80;
const DX = DOMAIN_M / GRID_N; // 5.0 m
const H_MIX = 10.0;
const NH3_MW = 17.031;
const R_GAS = 8.3144626;
const AEGL1_PPM = 30.0;
const AEGL2_PPM = 220.0;
const TOLERANCE_PCT = 5.0;

// Exact Colab Section 5.1 deterministic benchmark settings & reference (updated after verification)
const BENCHMARK = {
  siteId: "colombo_fort",
  windSpeed: 5.0,
  windDir: 240.0,
  leakRate: 10.0,
  diffusivity: 2.0,
  gustSigma: 0.0,
  tempC: 29.0,
  pressureHpa: 1011.0,
  durationS: 60.0,
  notebookRefPpm: 3964.5411 // exact Section 5.1 Colab benchmark receptor concentration (ppm)
};

const $ = (id) => document.getElementById(id);

function mulberry32(seed) {
  let a = seed >>> 0;
  return function () {
    a |= 0;
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function randn(rng) {
  const u1 = Math.max(1e-12, rng());
  const u2 = rng();
  return Math.sqrt(-2.0 * Math.log(u1)) * Math.cos(2.0 * Math.PI * u2);
}

function decodeUint8B64(b64) {
  const bin = atob(b64);
  const out = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
  return out;
}

function decodeFloat32B64(b64) {
  const bin = atob(b64);
  const bytes = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
  return new Float32Array(bytes.buffer);
}

function computePpmFactor(tempC, pressureHpa) {
  const vm = (R_GAS * (tempC + 273.15)) / (pressureHpa * 100.0);
  return (vm * 1000.0) / NH3_MW;
}

function metWindToCartesian(speedMs, metDirDeg) {
  const th = (metDirDeg * Math.PI) / 180.0;
  return [-speedMs * Math.sin(th), -speedMs * Math.cos(th)];
}

class PlumeModel {
  constructor() {
    this.siteCache = {};
    this.siteId = "colombo_fort";
    this.presetId = "sw_monsoon";
    this.hour = 15;
    this.windSpeed = 5.0;
    this.windDir = 240.0;
    this.leakRate = 10.0;
    this.diffusivity = 2.0;
    this.gustSigma = 0.0;
    this.tempC = 29.0;
    this.pressureHpa = 1011.0;

    this.srcIj = [26, 28];
    this.recIj = [54, 46];

    this.C = new Float64Array(GRID_N * GRID_N);
    this.CNext = new Float64Array(GRID_N * GRID_N);
    this.fx = new Float64Array(GRID_N * (GRID_N + 1));
    this.fy = new Float64Array((GRID_N + 1) * GRID_N);
    this.u = new Float64Array(GRID_N * (GRID_N + 1));
    this.v = new Float64Array((GRID_N + 1) * GRID_N);

    this.simTime = 0.0;
    this.dt = 0.2;
    this.cfl = 0.45;
    this.aegl2Arrival = null;
    this.rng = mulberry32(42);
    this.uPrime = 0.0;
    this.thPrime = 0.0;

    this.agents = [];
    this.tracers = [];
    this.chartTimes = [];
    this.chartPpms = [];
    this.lastChartSample = -10.0;
  }

  getSiteData(siteId) {
    if (!this.siteCache[siteId]) {
      const raw = window.PRESETS_BUNDLE.sites[siteId];
      const mask = decodeUint8B64(raw.mask_b64);
      const fluid = new Uint8Array(mask.length);
      const openList = [];
      for (let idx = 0; idx < mask.length; idx++) {
        fluid[idx] = mask[idx] === 0 ? 1 : 0;
        if (fluid[idx]) openList.push(idx);
      }
      this.siteCache[siteId] = {
        raw,
        mask,
        fluid,
        openList,
        uE: decodeFloat32B64(raw.uE_b64),
        vE: decodeFloat32B64(raw.vE_b64),
        uN: decodeFloat32B64(raw.uN_b64),
        vN: decodeFloat32B64(raw.vN_b64)
      };
    }
    return this.siteCache[siteId];
  }

  updateVelocityField(speedMs, dirDeg) {
    const site = this.getSiteData(this.siteId);
    const [ux, uy] = metWindToCartesian(speedMs, dirDeg);
    const lenU = this.u.length;
    for (let k = 0; k < lenU; k++) this.u[k] = ux * site.uE[k] + uy * site.uN[k];
    const lenV = this.v.length;
    for (let k = 0; k < lenV; k++) this.v[k] = ux * site.vE[k] + uy * site.vN[k];
  }

  computeDt(maxSpeedMs) {
    this.updateVelocityField(maxSpeedMs, this.windDir);
    let maxRate = 1e-9;
    const diffTerm = (4.0 * this.diffusivity) / (DX * DX);
    for (let j = 0; j < GRID_N; j++) {
      const rowU = j * (GRID_N + 1);
      const rowV0 = j * GRID_N;
      const rowV1 = (j + 1) * GRID_N;
      for (let i = 0; i < GRID_N; i++) {
        const uc = 0.5 * (Math.abs(this.u[rowU + i]) + Math.abs(this.u[rowU + i + 1]));
        const vc = 0.5 * (Math.abs(this.v[rowV0 + i]) + Math.abs(this.v[rowV1 + i]));
        const r = (uc + vc) / DX + diffTerm;
        if (r > maxRate) maxRate = r;
      }
    }
    return 0.45 / maxRate;
  }

  resetSimulation(customDurationForBench = null) {
    const site = this.getSiteData(this.siteId);
    this.C.fill(0.0);
    this.CNext.fill(0.0);
    this.simTime = 0.0;
    this.aegl2Arrival = null;
    this.rng = mulberry32(42);
    this.uPrime = 0.0;
    this.thPrime = 0.0;

    const maxSp = Math.max(this.windSpeed + 3.5 * this.gustSigma, 0.5);
    let dt = this.computeDt(maxSp);
    if (customDurationForBench !== null) {
      const nSteps = Math.ceil(customDurationForBench / dt);
      dt = customDurationForBench / nSteps;
    }
    this.dt = dt;
    this.updateVelocityField(this.windSpeed, this.windDir);

    // Initialize 120 pedestrian agents on open street cells >= 25m from leak
    this.agents = [];
    const sx = (this.srcIj[0] + 0.5) * DX;
    const sy = (this.srcIj[1] + 0.5) * DX;
    const eligible = site.openList.filter((idx) => {
      const i = idx % GRID_N;
      const j = (idx / GRID_N) | 0;
      return Math.hypot((i + 0.5) * DX - sx, (j + 0.5) * DX - sy) >= 25.0;
    });
    const pool = eligible.length >= 120 ? eligible : site.openList;
    for (let k = 0; k < 120; k++) {
      const idx = pool[Math.floor(this.rng() * pool.length)];
      const i = idx % GRID_N;
      const j = (idx / GRID_N) | 0;
      const x = Math.max(0.5 * DX, Math.min(DOMAIN_M - 0.5 * DX, (i + 0.5) * DX + (this.rng() - 0.5) * 0.7 * DX));
      const y = Math.max(0.5 * DX, Math.min(DOMAIN_M - 0.5 * DX, (j + 0.5) * DX + (this.rng() - 0.5) * 0.7 * DX));
      const spd = Math.max(0.8, Math.min(2.0, 1.35 + 0.18 * randn(this.rng)));
      const delay = 4.0 + 16.0 * this.rng();
      this.agents.push({
        x, y, speed: spd, reactDelay: delay, alertTimer: 0.0,
        evacuating: false, safe: false, exposed: false
      });
    }

    // Initialize 300 streamline tracer particles
    this.tracers = [];
    for (let k = 0; k < 300; k++) {
      const idx = site.openList[Math.floor(this.rng() * site.openList.length)];
      const i = idx % GRID_N;
      const j = (idx / GRID_N) | 0;
      const x = (i + this.rng()) * DX;
      const y = (j + this.rng()) * DX;
      this.tracers.push({ x, y, px: x, py: y, age: Math.floor(this.rng() * 60) });
    }

    this.chartTimes = [0.0];
    this.chartPpms = [0.0];
    this.lastChartSample = 0.0;
  }

  stepPDE(stepPed = true) {
    const site = this.getSiteData(this.siteId);
    const fluid = site.fluid;
    const dt = this.dt;

    if (this.gustSigma > 0.0) {
      const tauL = 12.0;
      const dec = Math.exp(-dt / tauL);
      const sSc = Math.sqrt(Math.max(1.0 - dec * dec, 0.0));
      this.uPrime = this.uPrime * dec + this.gustSigma * sSc * randn(this.rng);
      this.thPrime = this.thPrime * dec + 10.0 * sSc * randn(this.rng);
      const effSp = Math.max(0.1, this.windSpeed + this.uPrime);
      const effDir = (this.windDir + this.thPrime + 360.0) % 360.0;
      this.updateVelocityField(effSp, effDir);
    }

    const C = this.C;
    const CNext = this.CNext;
    const fx = this.fx;
    const fy = this.fy;
    const u = this.u;
    const v = this.v;
    const D = this.diffusivity;
    const invDx = 1.0 / DX;

    fx.fill(0.0);
    fy.fill(0.0);

    for (let j = 0; j < GRID_N; j++) {
      const rowC = j * GRID_N;
      const rowU = j * (GRID_N + 1);
      for (let i = 0; i < GRID_N - 1; i++) {
        if (fluid[rowC + i] && fluid[rowC + i + 1]) {
          const uf = u[rowU + i + 1];
          const cUp = uf >= 0.0 ? C[rowC + i] : C[rowC + i + 1];
          fx[rowU + i + 1] = uf * cUp - D * (C[rowC + i + 1] - C[rowC + i]) * invDx;
        }
      }
      if (fluid[rowC] && u[rowU] < 0.0) fx[rowU] = u[rowU] * C[rowC];
      if (fluid[rowC + GRID_N - 1] && u[rowU + GRID_N] > 0.0) fx[rowU + GRID_N] = u[rowU + GRID_N] * C[rowC + GRID_N - 1];
    }

    for (let j = 0; j < GRID_N - 1; j++) {
      const row0 = j * GRID_N;
      const row1 = (j + 1) * GRID_N;
      for (let i = 0; i < GRID_N; i++) {
        if (fluid[row0 + i] && fluid[row1 + i]) {
          const vf = v[row1 + i];
          const cUp = vf >= 0.0 ? C[row0 + i] : C[row1 + i];
          fy[row1 + i] = vf * cUp - D * (C[row1 + i] - C[row0 + i]) * invDx;
        }
      }
    }
    for (let i = 0; i < GRID_N; i++) {
      if (fluid[i] && v[i] < 0.0) fy[i] = v[i] * C[i];
      const topIdx = (GRID_N - 1) * GRID_N + i;
      const topV = GRID_N * GRID_N + i;
      if (fluid[topIdx] && v[topV] > 0.0) fy[topV] = v[topV] * C[topIdx];
    }

    for (let j = 0; j < GRID_N; j++) {
      const rowC = j * GRID_N;
      const rowU = j * (GRID_N + 1);
      const rowV0 = j * GRID_N;
      const rowV1 = (j + 1) * GRID_N;
      for (let i = 0; i < GRID_N; i++) {
        const idx = rowC + i;
        if (fluid[idx]) {
          const divF = ((fx[rowU + i + 1] - fx[rowU + i]) + (fy[rowV1 + i] - fy[rowV0 + i])) * invDx;
          CNext[idx] = C[idx] - dt * divF;
        } else {
          CNext[idx] = 0.0;
        }
      }
    }

    // Swap buffers
    this.C = CNext;
    this.CNext = C;

    // Source injection
    const [si, sj] = this.srcIj;
    const sIdx = sj * GRID_N + si;
    if (fluid[sIdx]) {
      const srcRate = (this.leakRate * 1e6) / (DX * DX * H_MIX);
      this.C[sIdx] += srcRate * dt;
    }

    this.simTime += dt;
    const ppmFac = computePpmFactor(this.tempC, this.pressureHpa);
    const recPpm = this.C[this.recIj[1] * GRID_N + this.recIj[0]] * ppmFac;
    if (this.aegl2Arrival === null && recPpm >= AEGL2_PPM) {
      this.aegl2Arrival = this.simTime;
    }

    if (stepPed) this.stepPedestrians(ppmFac);
    this.stepTracers();
    return recPpm;
  }

  stepPedestrians(ppmFac) {
    const site = this.getSiteData(this.siteId);
    const fluid = site.fluid;
    const dt = this.dt;
    const sx = (this.srcIj[0] + 0.5) * DX;
    const sy = (this.srcIj[1] + 0.5) * DX;
    const [ux0, uy0] = metWindToCartesian(1.0, this.windDir);
    const upX = -ux0;
    const upY = -uy0;

    for (let k = 0; k < this.agents.length; k++) {
      const ag = this.agents[k];
      const ix = Math.max(0, Math.min(GRID_N - 1, (ag.x / DX) | 0));
      const iy = Math.max(0, Math.min(GRID_N - 1, (ag.y / DX) | 0));
      const locPpm = this.C[iy * GRID_N + ix] * ppmFac;
      if (!ag.safe && locPpm >= AEGL2_PPM) ag.exposed = true;

      if (locPpm >= AEGL1_PPM || Math.hypot(ag.x - sx, ag.y - sy) < 140.0) {
        ag.alertTimer += dt;
      }
      if (!ag.safe && ag.alertTimer >= ag.reactDelay) ag.evacuating = true;
      if (!ag.evacuating || ag.safe) continue;

      const iL = Math.max(0, ix - 1), iR = Math.min(GRID_N - 1, ix + 1);
      const jD = Math.max(0, iy - 1), jU = Math.min(GRID_N - 1, iy + 1);
      const gx = -((this.C[iy * GRID_N + iR] - this.C[iy * GRID_N + iL]) * ppmFac) / (2.0 * DX);
      const gy = -((this.C[jU * GRID_N + ix] - this.C[jD * GRID_N + ix]) * ppmFac) / (2.0 * DX);
      const gn = Math.hypot(gx, gy);
      const dxG = gn > 1e-3 ? gx / gn : upX;
      const dyG = gn > 1e-3 ? gy / gn : upY;

      const dX = Math.min(ag.x, DOMAIN_M - ag.x);
      const dY = Math.min(ag.y, DOMAIN_M - ag.y);
      const edgeX = dX <= dY ? (ag.x < 0.5 * DOMAIN_M ? -1.0 : 1.0) : 0.0;
      const edgeY = dY < dX ? (ag.y < 0.5 * DOMAIN_M ? -1.0 : 1.0) : 0.0;

      let mx = 0.65 * dxG + 0.35 * edgeX + 0.15 * upX;
      let my = 0.65 * dyG + 0.35 * edgeY + 0.15 * upY;
      const mn = Math.max(1e-9, Math.hypot(mx, my));
      mx /= mn; my /= mn;

      let cx = ag.x + mx * ag.speed * dt;
      let cy = ag.y + my * ag.speed * dt;
      if ((cx <= 10.0 || cx >= DOMAIN_M - 10.0 || cy <= 10.0 || cy >= DOMAIN_M - 10.0) && locPpm < AEGL2_PPM) {
        ag.safe = true;
      }
      cx = Math.max(0.5 * DX, Math.min(DOMAIN_M - 0.5 * DX, cx));
      cy = Math.max(0.5 * DX, Math.min(DOMAIN_M - 0.5 * DX, cy));
      const cIx = Math.max(0, Math.min(GRID_N - 1, (cx / DX) | 0));
      const cIy = Math.max(0, Math.min(GRID_N - 1, (cy / DX) | 0));

      if (fluid[cIy * GRID_N + cIx]) {
        ag.x = cx; ag.y = cy;
      } else if (fluid[iy * GRID_N + cIx]) {
        ag.x = cx;
      } else if (fluid[cIy * GRID_N + ix]) {
        ag.y = cy;
      }
    }
  }

  stepTracers() {
    const site = this.getSiteData(this.siteId);
    const fluid = site.fluid;
    const scaleStep = 0.85;
    for (let k = 0; k < this.tracers.length; k++) {
      const tr = this.tracers[k];
      tr.px = tr.x;
      tr.py = tr.y;
      const ix = Math.max(0, Math.min(GRID_N - 1, (tr.x / DX) | 0));
      const iy = Math.max(0, Math.min(GRID_N - 1, (tr.y / DX) | 0));
      const ux = 0.5 * (this.u[iy * (GRID_N + 1) + ix] + this.u[iy * (GRID_N + 1) + ix + 1]);
      const uy = 0.5 * (this.v[iy * GRID_N + ix] + this.v[(iy + 1) * GRID_N + ix]);
      tr.x += ux * scaleStep;
      tr.y += uy * scaleStep;
      tr.age++;

      const nix = (tr.x / DX) | 0;
      const niy = (tr.y / DX) | 0;
      const out = tr.x < 1 || tr.x >= DOMAIN_M - 1 || tr.y < 1 || tr.y >= DOMAIN_M - 1;
      const hitWall = !out && !fluid[niy * GRID_N + nix];
      if (out || hitWall || tr.age > 90 || Math.hypot(ux, uy) < 0.05) {
        const idx = site.openList[(Math.random() * site.openList.length) | 0];
        tr.x = ((idx % GRID_N) + Math.random()) * DX;
        tr.y = (((idx / GRID_N) | 0) + Math.random()) * DX;
        tr.px = tr.x;
        tr.py = tr.y;
        tr.age = 0;
      }
    }
  }

  currentReceptorPpm() {
    const ppmFac = computePpmFactor(this.tempC, this.pressureHpa);
    return this.C[this.recIj[1] * GRID_N + this.recIj[0]] * ppmFac;
  }

  safePct() {
    let ok = 0;
    for (let k = 0; k < this.agents.length; k++) {
      if (this.agents[k].safe || !this.agents[k].exposed) ok++;
    }
    return this.agents.length ? (100.0 * ok) / this.agents.length : 100.0;
  }
}

const model = new PlumeModel();
let running = false;
let clickMode = "source";
let chart = null;

function plasmaColor(valPpm) {
  if (valPpm < 1.0) return [11, 17, 32, 0];
  const t = Math.max(0.0, Math.min(1.0, Math.log10(valPpm) / 3.2));
  // Smooth dark-violet -> crimson -> amber -> bright yellow gradient
  let r, g, b;
  if (t < 0.35) {
    const s = t / 0.35;
    r = 15 + s * 95; g = 18 + s * 10; b = 45 + s * 110;
  } else if (t < 0.7) {
    const s = (t - 0.35) / 0.35;
    r = 110 + s * 125; g = 28 + s * 55; b = 155 * (1 - s);
  } else {
    const s = (t - 0.7) / 0.3;
    r = 235 + s * 20; g = 83 + s * 160; b = s * 125;
  }
  const alpha = Math.min(230, Math.round(45 + 195 * Math.pow(t, 0.75)));
  return [r | 0, g | 0, b | 0, alpha];
}

function initUI() {
  const sites = window.PRESETS_BUNDLE.sites;
  const siteSel = $("siteSelect");
  ["colombo_fort", "malabe_campus", "kandy_center", "open_field"].forEach((sid) => {
    const opt = document.createElement("option");
    opt.value = sid;
    opt.textContent = `${sites[sid].name} (${sites[sid].elevation_m.toFixed(0)} m ASL)`;
    siteSel.appendChild(opt);
  });

  const presetSel = $("presetSelect");
  window.PRESETS_BUNDLE.weather_presets.forEach((wp) => {
    const opt = document.createElement("option");
    opt.value = wp.id;
    opt.textContent = `${wp.label} (${wp.date})`;
    presetSel.appendChild(opt);
  });
  presetSel.value = "sw_monsoon";

  const ctx = $("receptorChart").getContext("2d");
  chart = new Chart(ctx, {
    type: "line",
    data: {
      labels: [0],
      datasets: [
        { label: "Receptor NH₃ (ppm)", data: [0], borderColor: "#38bdf8", backgroundColor: "rgba(56,189,248,0.15)", borderWidth: 2, pointRadius: 0, fill: true, tension: 0.2 },
        { label: "AEGL-2 (220 ppm)", data: [AEGL2_PPM], borderColor: "#ef4444", borderDash: [6, 4], borderWidth: 1.4, pointRadius: 0, fill: false },
        { label: "AEGL-1 (30 ppm)", data: [AEGL1_PPM], borderColor: "#f59e0b", borderDash: [4, 4], borderWidth: 1.2, pointRadius: 0, fill: false }
      ]
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      animation: false,
      scales: {
        x: { title: { display: true, text: "Elapsed Time (s)", color: "#94a3b8" }, ticks: { color: "#94a3b8" }, grid: { color: "rgba(148,163,184,0.12)" } },
        y: { beginAtZero: true, title: { display: true, text: "Concentration (ppm)", color: "#94a3b8" }, ticks: { color: "#94a3b8" }, grid: { color: "rgba(148,163,184,0.12)" } }
      },
      plugins: { legend: { labels: { color: "#e2e8f0", boxWidth: 14, font: { size: 11 } } } }
    }
  });

  applySiteAndWeather(true);
  wireEvents();
}

function applySiteAndWeather(snapToFeaturedHour = false) {
  running = false;
  $("startPauseBtn").textContent = "Start";
  model.siteId = $("siteSelect").value;
  model.presetId = $("presetSelect").value;

  const wp = window.PRESETS_BUNDLE.weather_presets.find((w) => w.id === model.presetId);
  if (snapToFeaturedHour && wp) $("hourSlider").value = wp.featured_hour;
  model.hour = +$("hourSlider").value;

  const site = window.PRESETS_BUNDLE.sites[model.siteId];
  const hr = site.weather_hours[model.presetId][model.hour];

  model.srcIj = [...site.default_src_ij];
  model.recIj = [...site.default_rec_ij];
  model.windSpeed = hr.wind_speed_ms;
  model.windDir = hr.wind_dir_deg;
  model.diffusivity = hr.diffusivity_m2s;
  model.gustSigma = hr.sigma_u;
  model.tempC = hr.temp_c;
  model.pressureHpa = hr.pressure_hpa;

  $("windSpeed").value = hr.wind_speed_ms;
  $("windDir").value = Math.round(hr.wind_dir_deg / 5) * 5;
  $("diffusivity").value = hr.diffusivity_m2s;
  $("gustSigma").value = hr.sigma_u;

  $("metaElev").textContent = `${site.elevation_m.toFixed(0)} m`;
  $("metaPres").textContent = `${hr.pressure_hpa.toFixed(1)} hPa`;
  $("metaTemp").textContent = `${hr.temp_c.toFixed(1)} °C / ${hr.solar_wm2.toFixed(0)} W/m²`;
  $("metaStab").textContent = `Class ${hr.stability_class}`;
  $("presetSummary").textContent = wp ? `${wp.date} ${String(model.hour).padStart(2, "0")}:00 SLT — ${wp.summary}` : "";

  syncSliderReadouts();
  setParamSourceMode("era5");
  model.resetSimulation();
  updateOutputs();
  refreshChart();
}

function setParamSourceMode(mode) {
  const pill = $("paramSourcePill");
  const resetBtn = $("resetEra5Btn");
  if (!pill || !resetBtn) return;
  pill.classList.remove("era5", "override", "benchmark");
  if (mode === "override") {
    pill.classList.add("override");
    pill.textContent = "Manual Override";
    resetBtn.classList.remove("hidden");
  } else if (mode === "benchmark") {
    pill.classList.add("benchmark");
    pill.textContent = "Benchmark Ref";
    resetBtn.classList.remove("hidden");
  } else {
    pill.classList.add("era5");
    pill.textContent = "ERA5 Real Data";
    resetBtn.classList.add("hidden");
  }
}

function syncSliderReadouts() {
  $("hourVal").textContent = `${String(+$("hourSlider").value).padStart(2, "0")}:00`;
  $("windSpeedVal").textContent = `${(+$("windSpeed").value).toFixed(1)} m/s`;
  $("windDirVal").textContent = `${+$("windDir").value}°`;
  $("leakRateVal").textContent = `${(+$("leakRate").value).toFixed(1)} kg/s`;
  $("diffusivityVal").textContent = `${(+$("diffusivity").value).toFixed(1)} m²/s`;
  $("gustSigmaVal").textContent = `${(+$("gustSigma").value).toFixed(1)} m/s`;
}

function updateOutputs() {
  const ppm = model.currentReceptorPpm();
  const site = window.PRESETS_BUNDLE.sites[model.siteId];
  const vmL = ((R_GAS * (model.tempC + 273.15)) / (model.pressureHpa * 100.0)) * 1000.0;

  $("outTime").textContent = `${model.simTime.toFixed(1)} s`;
  $("outPpm").textContent = `${ppm.toFixed(1)} ppm`;
  $("outPpm").className = "sv " + (ppm >= AEGL2_PPM ? "danger" : ppm >= AEGL1_PPM ? "warn" : "ok");
  $("outAegl2").textContent = model.aegl2Arrival !== null ? `${model.aegl2Arrival.toFixed(1)} s` : "No breach";
  $("outAegl2").className = "sv " + (model.aegl2Arrival !== null ? "danger" : "ok");

  const safeP = model.safePct();
  $("outSafe").textContent = `${safeP.toFixed(1)}%`;
  $("outSafe").className = "sv " + (safeP >= 90 ? "ok" : safeP >= 75 ? "warn" : "danger");

  $("outElev").textContent = `${site.elevation_m.toFixed(0)} m / ${vmL.toFixed(2)} L`;
  $("outCfl").textContent = `${model.dt.toFixed(3)} s (0.45)`;
}

function refreshChart() {
  if (!chart) return;
  chart.data.labels = model.chartTimes.map((t) => t.toFixed(1));
  chart.data.datasets[0].data = model.chartPpms;
  chart.data.datasets[1].data = model.chartTimes.map(() => AEGL2_PPM);
  chart.data.datasets[2].data = model.chartTimes.map(() => AEGL1_PPM);
  chart.update("none");
}

function runBenchmarkCheck() {
  running = false;
  $("startPauseBtn").textContent = "Start";
  $("siteSelect").value = BENCHMARK.siteId;
  model.siteId = BENCHMARK.siteId;
  model.windSpeed = BENCHMARK.windSpeed;
  model.windDir = BENCHMARK.windDir;
  model.leakRate = BENCHMARK.leakRate;
  model.diffusivity = BENCHMARK.diffusivity;
  model.gustSigma = BENCHMARK.gustSigma;
  model.tempC = BENCHMARK.tempC;
  model.pressureHpa = BENCHMARK.pressureHpa;

  const site = window.PRESETS_BUNDLE.sites[BENCHMARK.siteId];
  model.srcIj = [...site.default_src_ij];
  model.recIj = [...site.default_rec_ij];

  $("windSpeed").value = BENCHMARK.windSpeed;
  $("windDir").value = BENCHMARK.windDir;
  $("leakRate").value = BENCHMARK.leakRate;
  $("diffusivity").value = BENCHMARK.diffusivity;
  $("gustSigma").value = BENCHMARK.gustSigma;
  $("metaElev").textContent = `${site.elevation_m.toFixed(0)} m`;
  $("metaPres").textContent = `${BENCHMARK.pressureHpa.toFixed(1)} hPa`;
  $("metaTemp").textContent = `${BENCHMARK.tempC.toFixed(1)} °C / Bench`;
  $("metaStab").textContent = "Benchmark";
  syncSliderReadouts();
  setParamSourceMode("benchmark");

  model.resetSimulation(BENCHMARK.durationS);
  const nSteps = Math.round(BENCHMARK.durationS / model.dt);
  for (let s = 1; s <= nSteps; s++) {
    const recPpm = model.stepPDE(true);
    if (model.simTime - model.lastChartSample >= 1.0 || s === nSteps) {
      model.chartTimes.push(model.simTime);
      model.chartPpms.push(recPpm);
      model.lastChartSample = model.simTime;
    }
  }
  updateOutputs();
  refreshChart();

  const livePpm = model.currentReceptorPpm();
  const refPpm = BENCHMARK.notebookRefPpm;
  const relErrPct = refPpm > 0 ? (Math.abs(livePpm - refPpm) / refPpm) * 100.0 : 0.0;
  const passed = refPpm > 0 && relErrPct <= TOLERANCE_PCT;

  $("benchRefVal").textContent = `${refPpm.toFixed(4)} ppm`;
  $("benchLiveVal").textContent = `${livePpm.toFixed(4)} ppm`;
  $("benchErrVal").textContent = `${relErrPct.toFixed(4)}%`;
  $("benchStatus").textContent = passed ? `PASS (<= ±${TOLERANCE_PCT.toFixed(1)}%)` : "CHECK VALUE";
  $("benchBox").className = "bench-box " + (passed ? "pass" : "fail");
}

function wireEvents() {
  $("siteSelect").addEventListener("change", () => applySiteAndWeather(false));
  $("presetSelect").addEventListener("change", () => applySiteAndWeather(true));
  $("hourSlider").addEventListener("input", () => applySiteAndWeather(false));

  const onParamChange = () => {
    model.windSpeed = +$("windSpeed").value;
    model.windDir = +$("windDir").value;
    model.leakRate = +$("leakRate").value;
    model.diffusivity = +$("diffusivity").value;
    model.gustSigma = +$("gustSigma").value;
    syncSliderReadouts();
    model.resetSimulation();
    updateOutputs();
    refreshChart();
  };
  ["windSpeed", "windDir", "leakRate", "diffusivity", "gustSigma"].forEach((id) => {
    $(id).addEventListener("input", () => {
      syncSliderReadouts();
      if (id !== "leakRate") setParamSourceMode("override");
    });
    $(id).addEventListener("change", () => {
      if (id !== "leakRate") setParamSourceMode("override");
      onParamChange();
    });
  });

  $("resetEra5Btn").addEventListener("click", () => {
    running = false;
    $("startPauseBtn").textContent = "Start";
    applySiteAndWeather(false);
  });

  $("startPauseBtn").addEventListener("click", () => {
    running = !running;
    $("startPauseBtn").textContent = running ? "Pause" : "Start";
  });
  $("resetBtn").addEventListener("click", () => {
    running = false;
    $("startPauseBtn").textContent = "Start";
    onParamChange();
  });
  $("benchmarkBtn").addEventListener("click", runBenchmarkCheck);

  $("modeSourceBtn").addEventListener("click", () => {
    clickMode = "source";
    $("modeSourceBtn").classList.add("active");
    $("modeSensorBtn").classList.remove("active");
  });
  $("modeSensorBtn").addEventListener("click", () => {
    clickMode = "sensor";
    $("modeSensorBtn").classList.add("active");
    $("modeSourceBtn").classList.remove("active");
  });

  $("aboutBtn").addEventListener("click", () => $("aboutModal").classList.add("open"));
  $("closeModalBtn").addEventListener("click", () => $("aboutModal").classList.remove("open"));
  $("aboutModal").addEventListener("click", (e) => {
    if (e.target === $("aboutModal")) $("aboutModal").classList.remove("open");
  });
}

// ---------- p5.js Instance Canvas ----------
const sketch = (p) => {
  const W = 560;
  let heatImg;

  p.setup = () => {
    const cnv = p.createCanvas(W, W);
    cnv.parent("p5-holder");
    heatImg = p.createImage(GRID_N, GRID_N);
    p.frameRate(60);
  };

  p.mousePressed = () => {
    if (p.mouseX < 0 || p.mouseX > W || p.mouseY < 0 || p.mouseY > W) return;
    const xM = (p.mouseX / W) * DOMAIN_M;
    const yM = (1.0 - p.mouseY / W) * DOMAIN_M;
    const i = Math.max(2, Math.min(GRID_N - 3, Math.floor(xM / DX)));
    const j = Math.max(2, Math.min(GRID_N - 3, Math.floor(yM / DX)));
    const site = model.getSiteData(model.siteId);
    if (!site.fluid[j * GRID_N + i]) return;
    if (clickMode === "source") model.srcIj = [i, j];
    else model.recIj = [i, j];
    running = false;
    $("startPauseBtn").textContent = "Start";
    model.resetSimulation();
    updateOutputs();
    refreshChart();
  };

  p.draw = () => {
    if (running) {
      // Advance ~1.6 s of physical time per second across frames
      const subSteps = Math.max(1, Math.min(4, Math.round(0.05 / model.dt)));
      for (let k = 0; k < subSteps; k++) {
        const ppm = model.stepPDE(true);
        if (model.simTime - model.lastChartSample >= 1.0) {
          model.chartTimes.push(model.simTime);
          model.chartPpms.push(ppm);
          model.lastChartSample = model.simTime;
        }
      }
      updateOutputs();
      refreshChart();
    }

    p.background(11, 17, 32);

    // Subtle 50m street grid
    p.stroke(30, 41, 59);
    p.strokeWeight(1);
    for (let m = 50; m < DOMAIN_M; m += 50) {
      const px = (m / DOMAIN_M) * W;
      p.line(px, 0, px, W);
      p.line(0, px, W, px);
    }

    // 1. Plume heatmap via GRID_N x GRID_N texture (y flipped so j=0 is South/bottom)
    const ppmFac = computePpmFactor(model.tempC, model.pressureHpa);
    const site = model.getSiteData(model.siteId);
    heatImg.loadPixels();
    for (let j = 0; j < GRID_N; j++) {
      const imgY = GRID_N - 1 - j;
      for (let i = 0; i < GRID_N; i++) {
        const idx = j * GRID_N + i;
        const val = site.fluid[idx] ? model.C[idx] * ppmFac : 0.0;
        const [r, g, b, a] = plasmaColor(val);
        const pIdx = (imgY * GRID_N + i) * 4;
        heatImg.pixels[pIdx] = r;
        heatImg.pixels[pIdx + 1] = g;
        heatImg.pixels[pIdx + 2] = b;
        heatImg.pixels[pIdx + 3] = a;
      }
    }
    heatImg.updatePixels();
    p.image(heatImg, 0, 0, W, W);

    // 2. Wind streamline particles curving around buildings
    if ($("toggleStreamlines").checked) {
      p.stroke(125, 211, 252, 130);
      p.strokeWeight(1.4);
      for (let k = 0; k < model.tracers.length; k++) {
        const tr = model.tracers[k];
        const sx1 = (tr.px / DOMAIN_M) * W;
        const sy1 = (1.0 - tr.py / DOMAIN_M) * W;
        const sx2 = (tr.x / DOMAIN_M) * W;
        const sy2 = (1.0 - tr.y / DOMAIN_M) * W;
        if (Math.hypot(sx2 - sx1, sy2 - sy1) < 25) p.line(sx1, sy1, sx2, sy2);
      }
    }

    // 3. Real OpenStreetMap Building Footprints
    p.fill(38, 49, 71, 238);
    p.stroke(71, 85, 105);
    p.strokeWeight(1);
    const polys = site.raw.polygons_m;
    for (let b = 0; b < polys.length; b++) {
      const poly = polys[b];
      p.beginShape();
      for (let v = 0; v < poly.length; v++) {
        p.vertex((poly[v][0] / DOMAIN_M) * W, (1.0 - poly[v][1] / DOMAIN_M) * W);
      }
      p.endShape(p.CLOSE);
    }

    // 4. Pedestrian Evacuation Agents
    if ($("toggleAgents").checked) {
      p.noStroke();
      for (let k = 0; k < model.agents.length; k++) {
        const ag = model.agents[k];
        const ax = (ag.x / DOMAIN_M) * W;
        const ay = (1.0 - ag.y / DOMAIN_M) * W;
        if (ag.exposed) p.fill(239, 68, 68);
        else if (ag.safe) p.fill(34, 197, 94);
        else if (ag.evacuating) p.fill(245, 158, 11);
        else p.fill(56, 189, 248);
        p.circle(ax, ay, 5.2);
      }
    }

    // 5. Landmarks, Leak Source, Receptor Sensor, Wind Compass
    p.textSize(10);
    p.fill(203, 213, 225, 185);
    p.noStroke();
    (site.raw.landmarks || []).forEach((lm) => {
      p.text(lm.label, (lm.x / DOMAIN_M) * W, (1.0 - lm.y / DOMAIN_M) * W);
    });

    const sx = ((model.srcIj[0] + 0.5) * DX / DOMAIN_M) * W;
    const sy = (1.0 - ((model.srcIj[1] + 0.5) * DX) / DOMAIN_M) * W;
    p.fill(244, 63, 94);
    p.stroke(255);
    p.strokeWeight(1.5);
    p.circle(sx, sy, 12);
    p.noStroke();
    p.fill(255);
    p.text("LEAK", sx + 9, sy + 4);

    const rx = ((model.recIj[0] + 0.5) * DX / DOMAIN_M) * W;
    const ry = (1.0 - ((model.recIj[1] + 0.5) * DX) / DOMAIN_M) * W;
    p.fill(16, 185, 129);
    p.stroke(255);
    p.strokeWeight(1.5);
    p.triangle(rx, ry - 7, rx - 6, ry + 5, rx + 6, ry + 5);
    p.noStroke();
    p.fill(255);
    p.text("RECEPTOR", rx + 9, ry + 4);

    // Compass Wind Vector Badge (top-right)
    const cx = W - 44, cy = 44;
    p.fill(15, 23, 42, 210);
    p.stroke(56, 189, 248, 140);
    p.strokeWeight(1);
    p.circle(cx, cy, 56);
    const [wx, wy] = metWindToCartesian(1.0, model.windDir);
    const ax2 = cx + wx * 18;
    const ay2 = cy - wy * 18;
    p.stroke(56, 189, 248);
    p.strokeWeight(2.2);
    p.line(cx - wx * 14, cy + wy * 14, ax2, ay2);
    p.fill(56, 189, 248);
    p.noStroke();
    p.circle(ax2, ay2, 5);
    p.fill(226, 232, 240);
    p.textAlign(p.CENTER);
    p.text(`${model.windSpeed.toFixed(1)} m/s`, cx, cy + 36);
    p.textAlign(p.LEFT);

    // Scale bar (bottom-left)
    const barPx = (100.0 / DOMAIN_M) * W;
    p.stroke(226, 232, 240);
    p.strokeWeight(2);
    p.line(16, W - 18, 16 + barPx, W - 18);
    p.noStroke();
    p.fill(226, 232, 240);
    p.text("100 m", 16, W - 24);
  };
};

window.addEventListener("DOMContentLoaded", () => {
  initUI();
  new p5(sketch);
});
