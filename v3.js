// ChemTables v3: unified models, direct equations, expanded reference datasets, and supplements.
;(function (root) {
  const defs = {},
    labels = {},
    refs = {},
    supplements = {},
    logAxes = {}
  const { log, exp, expm1, sqrt, sin, cos, atan, acos, log10, abs, PI, max, min } = Math
  const { span, geom } = root.library
  const R_GAS = 8.31446261815324

  function fields(list) {
    for (const [id, title, sym, u = '–'] of list) labels[id] = [title, sym, u]
  }
  function model(id, group, title, description, axes, defaults, cols, fn, source, note = '', more = {}) {
    const names = Object.keys(axes)
    const list = cols.split(' ')
    const evaluate = (input) => fn(...names.map((k) => input[k]))
    let cache
    const grid = {
      axes,
      cols: list,
      evaluate,
      get rows() {
        if (!cache) {
          cache = []
          for (const x of axes[names[0]])
            for (const y of axes[names[1]] || [undefined]) {
              const vals = fn(x, y)
              cache.push(vals.map((v) => (v !== null && Number.isFinite(v) ? v : null)))
            }
        }
        return cache
      },
    }
    if (more.logAxes) grid.logAxes = more.logAxes
    root.grids[id] = grid
    defs[id] = {
      id,
      group,
      title,
      description,
      defaults,
      plot: list[0],
      refs: source.split(' '),
      note,
      ...more,
    }
  }
  function dataset(id, group, title, axis, columns, rows, source, note) {
    fields([[id + 'ID', axis, 'Selection'], ...columns])
    const cols = columns.map((c) => c[0])
    root.grids[id] = {
      categories: rows.map((r) => r[0]),
      axes: { [id + 'ID']: rows.map((r, i) => i) },
      cols,
      rows: rows.map((r) => r.slice(1)),
    }
    defs[id] = {
      id,
      group,
      title,
      description: rows.length + ' entries · Choose a ' + axis.toLowerCase() + ' or browse the complete table.',
      defaults: [0],
      plot: cols[0],
      refs: source.split(' '),
      note,
    }
  }
  function registerGrid(id, group, title, description, defaults, ref, note = '', more = {}) {
    const g = root.grids[id]
    if (!g) return
    defs[id] = {
      id,
      group,
      title,
      description,
      defaults,
      plot: g.cols[0],
      refs: ref.split(' '),
      note,
      ...more,
    }
  }

  Object.assign(refs, {
    prSrk: ['Peng–Robinson & SRK · Smith, Van Ness, Abbott & Swihart', 'https://www.mheducation.com/highered/product/Introduction-to-Chemical-Engineering-Thermodynamics-Smith.html'],
    incropera: ['Incropera & DeWitt · Fundamentals of Heat and Mass Transfer', 'https://www.wiley.com/en-us/Fundamentals+of+Heat+and+Mass+Transfer%2C+8th+Edition-p-9781119353881'],
    tema: ['TEMA Fouling & U · Engineering ToolBox', 'https://www.engineeringtoolbox.com/heat-transfer-coefficients-exchangers-d_450.html'],
    morrison: ['Sphere & Cylinder Drag · Morrison (2013)', 'https://pages.mtu.edu/~fmorriso/DataCorrelationForSphereDrag2016.pdf'],
    iso5167: ['ISO 5167 Flow Meters · Fluids', 'https://fluids.readthedocs.io/fluids.flow_meter.html'],
    gpdcRef: ['GPDC Flooding · Perry’s / Treybal', 'https://www.cheresources.com/content/articles/mass-transfer/packed-column-design'],
    sander: ['Henry’s Law Constants · Sander (2023)', 'https://webbook.nist.gov/chemistry/'],
    felderB: ['Felder, Rousseau & Bullard · Appendix B', 'https://chme.nmsu.edu/academics/courses/chme-102.html'],
    mcwilliams: ['DePriester K-Values · McWilliams (1973)', 'https://cheme.stanford.edu/'],
    fairRef: ['Souders–Brown / Fair Flooding · McCabe-Smith', 'https://www.pvamu.edu/sites/hb2504/courses/Spring%202017/cheg%203043-p03.pdf'],
    oconnellRef: ['O’Connell Efficiency · Kessler & Wankat', 'https://engineering.purdue.edu/ChE/'],
    weiszRef: ['Weisz–Hicks & Transport Criteria · Fogler', 'https://websites.umich.edu/~elements/5e/'],
    seborg: ['Seborg, Edgar, Mellichamp & Doyle · Process Dynamics and Control', 'https://ctms.engin.umich.edu/CTMS/'],
  })

  // =========================================================================
  // A. THERMODYNAMICS (Group 0)
  // =========================================================================

  // 1. Unified Water & Steam (0.05-30 MPa, 5-600 C) bridging all v2 windows without dead gaps
  fields([['tsat', 'Saturation temperature', 'Tsat', '°C']])
  function inBox(id, t, p) {
    const g = root.grids[id]
    return t >= g.axes.T[0] - 1e-9 && t <= g.axes.T.at(-1) + 1e-9 && p >= g.axes.P[0] - 1e-9 && p <= g.axes.P.at(-1) + 1e-9
  }
  function clampToBox(id, t, p) {
    const g = root.grids[id]
    return {
      T: min(g.axes.T.at(-1), max(g.axes.T[0], t)),
      P: min(g.axes.P.at(-1), max(g.axes.P[0], p)),
    }
  }
  function lagrange3(x, x0, y0, x1, y1, x2, y2) {
    const L0 = ((x - x1) * (x - x2)) / ((x0 - x1) * (x0 - x2))
    const L1 = ((x - x0) * (x - x2)) / ((x1 - x0) * (x1 - x2))
    const L2 = ((x - x0) * (x - x1)) / ((x2 - x0) * (x2 - x1))
    return L0 * y0 + L1 * y1 + L2 * y2
  }
  function lagrange3Deriv(x, x0, y0, x1, y1, x2, y2) {
    const d0 = (2 * x - x1 - x2) / ((x0 - x1) * (x0 - x2))
    const d1 = (2 * x - x0 - x2) / ((x1 - x0) * (x1 - x2))
    const d2 = (2 * x - x0 - x1) / ((x2 - x0) * (x2 - x1))
    return d0 * y0 + d1 * y1 + d2 * y2
  }
  const steamCols = ['v', 'rho', 'h', 'u', 's', 'cp']
  function waterSteamLookup(t, p) {
    const sat = p <= 21000 ? root.chem.lookup('steamP', { P: p }).values : null
    const tsat = sat ? sat.T : null
    if (tsat !== null && abs(t - tsat) < 0.05) return Array(7).fill(null)
    if (p > 21000 && t > 300 && t < 400) return Array(7).fill(null)

    const order =
      tsat === null || t < tsat
        ? ['hotWater', 'warmWater', 'coldWater', 'compressed']
        : ['powerSteam', 'highSteam', 'midSteam', 'super', 'lowSteam']

    for (const id of order) {
      if (inBox(id, t, p)) {
        const res = root.chem.lookup(id, clampToBox(id, t, p)).values
        return [...steamCols.map((c) => res[c]), tsat]
      }
    }
    if (!sat) return Array(7).fill(null)
    // Liquid below 100 kPa (50-100 kPa, T < Tsat)
    if (tsat !== null && t < tsat && p < 100 && t <= 95) {
      const ref = root.chem.lookup('coldWater', { T: t, P: 100 }).values
      const dh = ref.v * (p - 100)
      return [ref.v, ref.rho, ref.h + dh, ref.u, ref.s, ref.cp, tsat]
    }
    // Isobaric 3-point quadratic bridge across near-saturation strip
    const isLiq = tsat !== null && t < tsat
    const winId = isLiq
      ? p <= 1100
        ? 'coldWater'
        : p <= 4000
          ? 'compressed'
          : p <= 9000
            ? 'warmWater'
            : 'hotWater'
      : p <= 115
        ? 'lowSteam'
        : p <= 1500
          ? 'super'
          : p <= 5000
            ? 'midSteam'
            : p <= 15000
              ? 'highSteam'
              : 'powerSteam'
    const g = root.grids[winId]
    const pClamped = min(g.axes.P.at(-1), max(g.axes.P[0], p))
    const t1 = isLiq ? g.axes.T.at(-1) : g.axes.T[0]
    const t2 = isLiq ? max(g.axes.T[0], t1 - 25) : min(g.axes.T.at(-1), t1 + 25)
    const v1 = root.chem.lookup(winId, { T: t1, P: pClamped }).values
    const v2 = root.chem.lookup(winId, { T: t2, P: pClamped }).values
    const suf = isLiq ? 'f' : 'g'
    const out = ['v', 'rho', 'h', 'u', 's'].map((c) =>
      lagrange3(t, tsat, sat[c + suf], t1, v1[c], t2, v2[c]),
    )
    const cpEst = lagrange3Deriv(t, tsat, sat['h' + suf], t1, v1.h, t2, v2.h)
    return [...out, cpEst, tsat]
  }
  model(
    'waterSteam',
    0,
    'Water & Steam (Unified)',
    'Single-phase liquid, vapor and supercritical water from 50 kPa to 30 MPa without window gaps.',
    { T: span(5, 600, 119), P: geom(50, 30000, 80) },
    [250, 3000],
    'v rho h u s cp tsat',
    waterSteamLookup,
    'cp',
    'Routes directly into CoolProp HEOS grids and bridges near-saturation strips isobarically. Returns dashes on the saturation line (within 0.05 °C of Tsat) and in the near-critical region above 21 MPa (300–400 °C).',
    { logAxes: ['P'] },
  )

  // 2. Peng-Robinson & SRK Cubic EOS
  fields([
    ['zPR', 'Peng–Robinson Z', 'Zᴘʀ'],
    ['phiPR', 'Peng–Robinson φ', 'φᴘʀ'],
    ['hrPR', 'PR residual enthalpy', 'Hᴿ/RT'],
    ['srPR', 'PR residual entropy', 'Sᴿ/R'],
    ['zSRK', 'SRK compressibility', 'Zꜱʀᴋ'],
    ['phiSRK', 'SRK fugacity', 'φꜱʀᴋ'],
  ])
  function solveCubicZ(c2, c1, c0, B) {
    // Solve Z^3 + c2 Z^2 + c1 Z + c0 = 0, return real roots > B
    const p = c1 - (c2 * c2) / 3
    const q = (2 * c2 ** 3) / 27 - (c1 * c2) / 3 + c0
    const disc = (q * q) / 4 + (p ** 3) / 27
    const roots = []
    if (disc >= 0) {
      const s = sqrt(disc)
      const u = Math.cbrt(-q / 2 + s),
        v = Math.cbrt(-q / 2 - s)
      roots.push(u + v - c2 / 3)
    } else {
      const r = 2 * sqrt(-p / 3)
      const th = acos(((3 * q) / (2 * p)) * sqrt(-3 / p)) / 3
      roots.push(r * cos(th) - c2 / 3, r * cos(th - (2 * PI) / 3) - c2 / 3, r * cos(th - (4 * PI) / 3) - c2 / 3)
    }
    return roots.filter((z) => z > B + 1e-9)
  }
  function evalCubicEOS(tr, pr, w) {
    // Peng-Robinson
    const kPR = 0.37464 + 1.54226 * w - 0.26992 * w * w
    const sqTr = sqrt(tr)
    const aPR = (1 + kPR * (1 - sqTr)) ** 2
    const daPR_dTr = -(kPR * (1 + kPR * (1 - sqTr))) / sqTr
    const APR = (0.45724 * pr * aPR) / (tr * tr)
    const BPR = (0.0778 * pr) / tr
    const zRootsPR = solveCubicZ(-(1 - BPR), APR - 3 * BPR * BPR - 2 * BPR, -(APR * BPR - BPR ** 2 - BPR ** 3), BPR)
    const prProps = (z) => {
      const term = (z + (1 + sqrt(2)) * BPR) / (z + (1 - sqrt(2)) * BPR)
      const lnPhi = z - 1 - log(z - BPR) - (APR / (2 * sqrt(2) * BPR)) * log(term)
      const dA_dT_factor = (tr / aPR) * daPR_dTr
      const hr = z - 1 + ((APR * (dA_dT_factor - 1)) / (2 * sqrt(2) * BPR)) * log(term)
      const sr = hr - lnPhi
      return { z, phi: exp(lnPhi), hr, sr, lnPhi }
    }
    const bestPR = zRootsPR.map(prProps).reduce((a, b) => (a.lnPhi <= b.lnPhi ? a : b))

    // Soave-Redlich-Kwong
    const kSRK = 0.48 + 1.574 * w - 0.176 * w * w
    const aSRK = (1 + kSRK * (1 - sqTr)) ** 2
    const ASRK = (0.42748 * pr * aSRK) / (tr * tr)
    const BSRK = (0.08664 * pr) / tr
    const zRootsSRK = solveCubicZ(-1, ASRK - BSRK - BSRK * BSRK, -ASRK * BSRK, BSRK)
    const srkProps = (z) => {
      const lnPhi = z - 1 - log(z - BSRK) - (ASRK / BSRK) * log(1 + BSRK / z)
      return { z, phi: exp(lnPhi), lnPhi }
    }
    const bestSRK = zRootsSRK.map(srkProps).reduce((a, b) => (a.lnPhi <= b.lnPhi ? a : b))
    return [bestPR.z, bestPR.phi, bestPR.hr, bestPR.sr, bestSRK.z, bestSRK.phi]
  }
  model(
    'cubicEOS',
    0,
    'Peng–Robinson & SRK EOS',
    'Cubic equation of state compressibility, fugacity and departure functions (ω = 0.2 default).',
    { Tr: span(0.5, 4, 70), Prd: geom(0.01, 30, 60) },
    [1.5, 1],
    'zPR phiPR hrPR srPR zSRK phiSRK',
    (tr, pr) => evalCubicEOS(tr, pr, 0.2),
    'prSrk',
    'Main table uses ω = 0.2; adjust ω below for any pure fluid. Selects the lowest-Gibbs-energy root.',
    { logAxes: ['Prd'] },
  )
  supplements.cubicEOS = (_, inputs, fmt) => ({
    label: 'Acentric factor (ω)',
    initial: 0.2,
    compute: (w) => {
      if (w < -0.4 || w > 1.0) return 'Use ω between −0.4 and 1.0.'
      const [zP, pP, hP, sP, zS, pS] = evalCubicEOS(inputs.Tr, inputs.Prd, w)
      return `PR: Z = ${fmt(zP)} · φ = ${fmt(pP)} · Hᴿ/RT = ${fmt(hP)} · Sᴿ/R = ${fmt(sP)}\nSRK: Z = ${fmt(zS)} · φ = ${fmt(pS)}`
    },
  })

  // 3. Pitzer-Abbott Second Virial Coefficient
  fields([
    ['b0', 'Simple virial term', 'B⁰'],
    ['b1', 'Acentric virial term', 'B¹'],
  ])
  model(
    'virial',
    0,
    'Pitzer–Abbott Virial EOS',
    'Second virial compressibility and fugacity for moderate-pressure gases.',
    { Tr: span(0.5, 4, 70), Prd: span(0.01, 2, 50) },
    [1.5, 0.5],
    'b0 b1 z0 z1 phi0 phi1',
    (tr, pr) => {
      const b0 = 0.083 - 0.422 / tr ** 1.6
      const b1 = 0.139 - 0.172 / tr ** 4.2
      const z0 = 1 + (b0 * pr) / tr
      const z1 = (b1 * pr) / tr
      return [b0, b1, z0, z1, exp((b0 * pr) / tr), exp((b1 * pr) / tr)]
    },
    'prSrk',
    'Valid for low-to-moderate densities (typically Vᵣ ≥ 2). Z = Z⁽⁰⁾ + ωZ⁽¹⁾, ln φ = ln φ⁽⁰⁾ + ω ln φ⁽¹⁾.',
    { compare: false },
  )
  supplements.virial = (v, _, fmt) => ({
    label: 'Acentric factor (ω)',
    initial: 0.2,
    compute: (w) =>
      w < -0.4 || w > 1.0
        ? 'Use ω between −0.4 and 1.0.'
        : `Z = ${fmt(v.z0 + w * v.z1)} · φ = ${fmt(v.phi0 * v.phi1 ** w)}`,
  })

  // 4. Chemical Reaction Equilibrium ln K(T)
  fields([
    ['kNH3', '½N₂ + ³⁄₂H₂ ⇌ NH₃', 'ln K₁'],
    ['kWGS', 'CO + H₂O ⇌ CO₂ + H₂', 'ln K₂'],
    ['kSO2', 'SO₂ + ½O₂ ⇌ SO₃', 'ln K₃'],
    ['kMeOH', 'CO + 2H₂ ⇌ CH₃OH', 'ln K₄'],
    ['kSMR', 'CH₄ + H₂O ⇌ CO + 3H₂', 'ln K₅'],
    ['kEtOH', 'C₂H₅OH ⇌ C₂H₄ + H₂O', 'ln K₆'],
  ])
  // Standard ΔG°_298 (J/mol), ΔH°_298 (J/mol), and Δ(Cp/R) polynomials [dA, dB, dC, dD] from Smith-Van Ness
  const rxnData = [
    [-16450, -46110, -2.238, 1.972e-3, 0, 0.305e5], // NH3 synth (per mol NH3)
    [-28618, -41166, 0.391, -1.391e-3, 0.376e-6, -0.354e5], // WGS
    [-70866, -98890, -0.844, 0.65e-3, 0, -0.39e5], // SO2 ox
    [-25350, -90600, -4.45, 3.8e-3, 0, 0], // MeOH
    [142070, 206120, 4.92, -3.5e-3, 0, -1.2e5], // Steam methane reforming
    [8300, 45600, 1.56, -1.9e-3, 0, 0], // Ethanol dehydration
  ]
  model(
    'rxnEq',
    0,
    'Reaction Equilibrium Constants',
    'Standard equilibrium constants ln K vs temperature via van ’t Hoff + ΔCp.',
    { kelvin: span(300, 1400, 110) },
    [600],
    'kNH3 kWGS kSO2 kMeOH kSMR kEtOH',
    (T) => {
      const T0 = 298.15
      return rxnData.map(([dg0, dh0, dA, dB, dC, dD]) => {
        const iH =
          dA * (T - T0) +
          (dB / 2) * (T * T - T0 * T0) +
          (dC / 3) * (T ** 3 - T0 ** 3) -
          dD * (1 / T - 1 / T0)
        const iS =
          dA * log(T / T0) +
          dB * (T - T0) +
          (dC / 2) * (T * T - T0 * T0) -
          (dD / 2) * (1 / (T * T) - 1 / (T0 * T0))
        const dgT = (dh0 + R_GAS * iH) - T * ((dh0 - dg0) / T0 + R_GAS * iS)
        return -dgT / (R_GAS * T)
      })
    },
    'prSrk std',
    'Gas-phase standard state at 1 bar. K = exp(ln K). Uses Smith–Van Ness standard 298.15 K formation properties and ΔCp/R integration.',
    { compare: true },
  )

  // =========================================================================
  // B. HEAT TRANSFER (Group 1)
  // =========================================================================

  // 5. Nusselt Film Condensation
  fields([
    ['nTubes', 'Vertical tube rows', 'N'],
    ['reFilm', 'Film Reynolds number', 'Reδ'],
    ['nuCondV', 'Vertical plate Nu*', 'Nuᵥ*'],
    ['nuCondH', 'Horizontal N-tube Nu*', 'Nuₕ*'],
    ['tubeRatio', 'Row reduction factor', 'hɴ/h₁'],
  ])
  model(
    'condensation',
    1,
    'Nusselt Film Condensation',
    'Vertical plate (laminar–wavy–turbulent) and horizontal tube-bank condensation.',
    { reFilm: geom(10, 10000, 90), nTubes: span(1, 20, 19) },
    [200, 4],
    'nuCondV nuCondH tubeRatio',
    (re, n) => {
      // Çengel/Incropera vertical plate correlations (Pr_l ~ 2 reference for turbulent branch)
      const nuV =
        re <= 30
          ? 1.47 * re ** (-1 / 3)
          : re <= 1800
            ? re / (1.08 * re ** 1.22 - 5.2)
            : re / (8750 + 58 * 2 ** -0.5 * (re ** 0.75 - 253))
      const nuH1 = 1.51 * re ** (-1 / 3)
      const ratio = n ** (-0.25)
      return [nuV, nuH1 * ratio, ratio]
    },
    'incropera',
    'Nu* = h(ν²/g)¹ᐟ³/k. Vertical plate transitions at Reδ = 30 (wavy) and 1800 (turbulent, evaluated at Prl = 2). Horizontal bank uses Nusselt N⁻¹ᐟ⁴ correction.',
    { logAxes: ['reFilm'] },
  )

  // 6. Water Pool Boiling & Zuber CHF
  fields([
    ['dTe', 'Excess temperature', 'ΔTe', '°C'],
    ['qNuc', 'Nucleate flux (Cu)', 'q″', 'kW/m²'],
    ['qCHF', 'Zuber critical flux', 'q″max', 'MW/m²'],
    ['pctCHF', 'Fraction of CHF', '% CHF', '%'],
  ])
  function waterBoiling(dte, p) {
    const sat = root.chem.lookup('steamP', { P: p }).values
    const tsat = sat.T
    // Surface tension of water from CoolProp 'surface' grid (1..110 C) or Carruthers/IAPWS fit up to Tc=373.95 C
    const sigma =
      tsat <= 110 && tsat >= 1
        ? root.chem.lookup('surface', { T: tsat }).values.sigWater / 1000
        : 0.2358 * (1 - (tsat + 273.15) / 647.096) ** 1.256 * (1 - 0.625 * (1 - (tsat + 273.15) / 647.096))
    // Saturated liquid water properties (Pr_l, mu_l, cp_l) using water/warmWater/hotWater approximations
    const tC = max(1, min(250, tsat))
    const mu_l =
      tC <= 99
        ? root.chem.lookup('water', { T: tC }).values.mu / 1000
        : 2.414e-5 * 10 ** (247.8 / (tC + 133.15))
    const pr_l =
      tC <= 99
        ? root.chem.lookup('water', { T: tC }).values.Pr
        : 0.93 * exp(-0.015 * (tC - 100)) + 0.82
    const cp_l = tC <= 99 ? root.chem.lookup('water', { T: tC }).values.cp * 1000 : 4216 + 2.1 * (tC - 100)
    const g = 9.80665
    const hfg = sat.hfg * 1000
    const rhof = sat.rhof,
      rhog = sat.rhog
    const qCHF_W = 0.149 * hfg * rhog * ((sigma * g * (rhof - rhog)) / (rhog * rhog)) ** 0.25
    const qNuc = (csf, nExp) =>
      mu_l * hfg * sqrt((g * (rhof - rhog)) / sigma) * ((cp_l * dte) / (csf * hfg * pr_l ** nExp)) ** 3
    const qNuc_kW = qNuc(0.013, 1.0) / 1000
    const qCHF_MW = qCHF_W / 1e6
    return { qNuc_kW, qCHF_MW, pct: (100 * qNuc_kW) / (qCHF_MW * 1000), qNucFn: qNuc }
  }
  model(
    'boiling',
    1,
    'Pool Boiling & Zuber CHF',
    'Rohsenow nucleate pool boiling (water on polished copper) and critical heat flux.',
    { dTe: span(1, 35, 68), P: geom(10, 5000, 50) },
    [10, 101.325],
    'qNuc qCHF pctCHF',
    (dte, p) => {
      const b = waterBoiling(dte, p)
      return [b.qNuc_kW, b.qCHF_MW, b.pct]
    },
    'roh incropera',
    'Main table uses polished copper (Csf = 0.013, n = 1). Choose another surface finish below. Zuber CHF uses Ccr = 0.149 for large horizontal plates.',
    { logAxes: ['P'] },
  )
  supplements.boiling = (_, inputs, fmt) => ({
    selects: [
      {
        label: 'Heating surface (Csf)',
        initial: '0.013',
        options: [
          ['0.013', 'Polished copper (Csf = 0.013)'],
          ['0.0068', 'Scored copper (Csf = 0.0068)'],
          ['0.006', 'Brass / ground stainless (Csf = 0.006)'],
          ['0.014', 'Platinum (Csf = 0.014)'],
          ['0.0132', 'Chemically etched stainless (Csf = 0.0132)'],
        ],
      },
    ],
    compute: (_, csfStr) => {
      const csf = Number(csfStr)
      const b = waterBoiling(inputs.dTe, inputs.P)
      const qkW = b.qNucFn(csf, 1.0) / 1000
      return `Nucleate flux q″ = ${fmt(qkW)} kW/m² (${fmt((100 * qkW) / (b.qCHF_MW * 1000))}% of Zuber CHF = ${fmt(b.qCHF_MW)} MW/m²)`
    },
  })

  // 7. Additional Radiation View Factors
  fields([
    ['sphereDiskF', 'Sphere to coaxial disk', 'F₁₂'],
    ['areaDiskF', 'Differential area to disk', 'Fᴅ₂'],
    ['annCyl21', 'Finite cylinder outer→inner', 'F₂₁'],
    ['annCyl22', 'Finite cylinder outer→self', 'F₂₂'],
  ])
  model(
    'viewExtra',
    1,
    'Sphere & Finite-Cylinder View Factors',
    'Sphere-to-disk and finite concentric cylinder radiation view factors.',
    { Xg: geom(0.1, 20, 60), Yg: geom(0.1, 20, 40) },
    [2, 2],
    'sphereDiskF areaDiskF annCyl21 annCyl22',
    (R, L) => {
      // Sphere-to-disk: R = r_disk / h. Small area to disk: R = r_disk / h.
      const sDisk = 0.5 * (1 - 1 / sqrt(1 + R * R))
      const aDisk = (R * R) / (1 + R * R)
      // Finite concentric cylinders: R = r2/r1 (>1 for cylinders, else null), L = length/r1
      if (R <= 1.001) return [sDisk, aDisk, null, null]
      const X = L,
        A = X * X + R * R - 1,
        B = X * X - R * R + 1
      const f21 =
        (1 / R -
          (1 / (PI * R)) *
            (acos(B / A) -
              (1 / (2 * X)) *
                (sqrt((A + 2) ** 2 - (2 * R) ** 2) * acos((B / (R * A))) + B * Math.asin(1 / R) - (PI * A) / 2)))
      const f22 =
        1 -
        1 / R +
        (2 / (PI * R)) * atan((2 * sqrt(R * R - 1)) / X) -
        (X / (2 * PI * R)) *
          ((sqrt(4 * R * R + X * X) / X) * Math.asin((4 * (R * R - 1) + (X * X / (R * R)) * (R * R - 2)) / (X * X + 4 * (R * R - 1))) -
            Math.asin((R * R - 2) / (R * R)) +
            (PI / 2) * (sqrt(4 * R * R + X * X) / X - 1))
      return [sDisk, aDisk, max(0, min(1, f21)), max(0, min(1, f22))]
    },
    'view',
    'For sphere/area to disk, X = r_disk / h. For finite concentric cylinders (requires X = r₂/r₁ > 1), Y = L / r₁.',
    { logAxes: ['Xg'] },
  )

  // 8. Additional Conduction Shape Factors
  fields([
    ['diskSemiS', 'Isothermal disk (S/D)', 'S/D'],
    ['rectSemiS', 'Flush strip (S/L)', 'S/L'],
    ['sqWallS', 'Pipe in square solid (S/L)', 'S/L'],
    ['buriedDiskS', 'Thin buried disk (S/D)', 'S/D'],
  ])
  model(
    'shapeExtra',
    1,
    'Extra Conduction Shape Factors',
    'Surface disk, flush strip, pipe-in-square and buried disk shape factors.',
    { Xg: geom(1.2, 20, 60) },
    [2],
    'diskSemiS rectSemiS sqWallS buriedDiskS',
    (x) => [2, PI / log(4 * x), (2 * PI) / log(1.08 * x), 4 / (1 - 1 / (2 * PI * x))],
    'conduction',
    'X = L/w (strip on semi-infinite medium), W/D (circular pipe in square solid), or z/D (buried disk depth/diameter). Reference constants: wall corner S = 0.54L; wall edge S = 0.15D.',
    { logAxes: ['Xg'] },
  )

  // 9. Natural Convection: Horizontal Plates & Enclosures
  fields([
    ['horizUp', 'Hot plate up / cold down', 'Nuᵤ'],
    ['horizDown', 'Hot plate down / cold up', 'Nuᵈ'],
    ['enclHoriz', 'Horizontal enclosure', 'Nuₕₑ'],
    ['enclVert', 'Vertical enclosure (H/L=10)', 'Nuᵥₑ'],
  ])
  model(
    'naturalHoriz',
    1,
    'Horizontal Plates & Enclosures',
    'Natural convection for horizontal plates (Lc = A/P) and fluid-filled cavities.',
    { Ra: geom(1e3, 1e11, 80), Pr: geom(0.7, 1000, 30) },
    [1e6, 0.71],
    'horizUp horizDown enclHoriz enclVert',
    (ra, pr) => {
      // Incropera Ch. 9: Horizontal plates (Lc = As/P)
      const up = ra <= 1e7 ? 0.54 * ra ** 0.25 : 0.15 * ra ** (1 / 3)
      const down = 0.27 * ra ** 0.25 // valid 1e5..1e10 (extended smoothly)
      // Horizontal enclosure heated from below (Globe-Dropkin, valid 3e5..7e9)
      const enclH = ra < 1708 ? 1 : max(1, 0.069 * ra ** (1 / 3) * pr ** 0.074)
      // Vertical enclosure at aspect ratio H/L = 10 (MacGregor-Emery / Berkovsky-Polevikov)
      const enclV =
        ra < 1e3
          ? 1
          : max(1, 0.22 * ((pr / (0.2 + pr)) * ra) ** 0.28 * 10 ** -0.25)
      return [up, down, enclH, enclV]
    },
    'free incropera',
    'Horizontal plates use characteristic length Lc = As/P. Enclosures use gap thickness L; H/L = 10 for the vertical cavity.',
    { logAxes: ['Ra'], compare: true },
  )

  // 10. Hilpert Cylinder Crossflow
  fields([
    ['nuHilpert', 'Hilpert Nusselt', 'Nu'],
    ['hilpertC', 'Correlation constant', 'C'],
    ['hilpertM', 'Reynolds exponent', 'm'],
  ])
  model(
    'hilpert',
    1,
    'Hilpert Cylinder Crossflow',
    'Piecewise cylinder crossflow correlation (Incropera Table 7.2).',
    { Re: geom(0.4, 4e5, 90), Pr: geom(0.7, 500, 30) },
    [10000, 0.71],
    'nuHilpert hilpertC hilpertM',
    (re, pr) => {
      const regimes = [
        [4, 0.989, 0.33],
        [40, 0.911, 0.385],
        [4000, 0.683, 0.466],
        [40000, 0.193, 0.618],
        [Infinity, 0.027, 0.805],
      ]
      const [, C, m] = regimes.find(([hi]) => re <= hi)
      return [C * re ** m * pr ** (1 / 3), C, m]
    },
    'forced incropera',
    'Nu = C Reᵐ Pr¹ᐟ³ evaluated at film temperature. Five Reynolds-number regimes from 0.4 to 4×10⁵.',
    { logAxes: ['Re'] },
  )

  // 11. Expanded Heat Transfer Reference Datasets + Temperature-Dependent Metals
  dataset(
    'overallU',
    1,
    'Typical Overall U',
    'Service',
    [
      ['ulo', 'Lower estimate', 'Umin', 'W/(m²·K)'],
      ['uhi', 'Upper estimate', 'Umax', 'W/(m²·K)'],
    ],
    [
      ['Water to water (shell & tube)', 850, 1700],
      ['Water to water (plate HX)', 2500, 5500],
      ['Water to light organic (gasoline/alcohol)', 350, 900],
      ['Water to heavy oil / crude', 50, 300],
      ['Water to brine', 600, 1200],
      ['Condensing steam to water', 1500, 4000],
      ['Condensing steam to light organic', 500, 1100],
      ['Condensing steam to heavy fuel oil', 60, 300],
      ['Condensing steam to viscous evaporating liquid', 300, 900],
      ['Condensing organic vapor to water', 500, 1100],
      ['Condensing ammonia to water', 800, 1400],
      ['Gas to gas (atmospheric)', 5, 35],
      ['Gas to gas (high-pressure 10–30 bar)', 50, 200],
      ['Compressed air to water', 100, 350],
      ['Finned air-cooler (water/glycol inside)', 400, 750],
      ['Finned air-cooler (light hydrocarbon)', 250, 500],
      ['Reboiler · steam to boiling aqueous solution', 1000, 2500],
      ['Reboiler · steam to boiling light hydrocarbon', 600, 1200],
    ],
    'tema',
    'Representative overall heat transfer coefficients (clean + typical fouling). Verify geometry and velocities in detailed design.',
  )
  dataset(
    'emissivity',
    1,
    'Radiative Surface Properties',
    'Surface',
    [
      ['solar', 'Solar absorptivity', 'αs'],
      ['emis', 'Longwave emissivity', 'ε'],
    ],
    [
      ['Aluminum · highly polished', 0.10, 0.04],
      ['Aluminum · commercial sheet', 0.32, 0.10],
      ['Aluminum · anodized', 0.14, 0.84],
      ['Aluminum · white coating', 0.20, 0.91],
      ['Aluminum · black coating', 0.96, 0.88],
      ['Copper · polished', 0.18, 0.03],
      ['Copper · oxidized', 0.65, 0.78],
      ['Brass · polished', 0.25, 0.04],
      ['Brass · oxidized', 0.60, 0.60],
      ['Stainless steel 304 · polished', 0.37, 0.17],
      ['Stainless steel 304 · oxidized', 0.75, 0.79],
      ['Carbon steel · polished', 0.45, 0.08],
      ['Carbon steel · oxidized / rusted', 0.80, 0.85],
      ['Cast iron · oxidized', 0.80, 0.81],
      ['Galvanized steel · new', 0.65, 0.23],
      ['Nickel · polished', 0.36, 0.05],
      ['Blackbody / flat black paint', 0.97, 0.97],
      ['White acrylic / gloss paint', 0.26, 0.93],
      ['Red oil paint', 0.65, 0.95],
      ['Concrete', 0.60, 0.88],
      ['Brick · red building', 0.55, 0.92],
      ['Fireclay refractory brick', 0.50, 0.75],
      ['Glass · window', 0.03, 0.90],
      ['Liquid water (thick layer)', 0.95, 0.96],
      ['Ice (smooth)', 0.25, 0.97],
      ['Snow (fresh)', 0.15, 0.88],
      ['Wood (oak / pine)', 0.60, 0.90],
      ['Soil / asphalt', 0.88, 0.93],
    ],
    'solar incropera',
    'Total hemispherical emissivity near 300 K and solar absorptivity. Surface finish, oxidation and temperature strongly affect metals.',
  )
  dataset(
    'fouling',
    1,
    'TEMA & Plate Fouling Factors',
    'Fluid service',
    [
      ['rf', 'Fouling resistance', 'Rf', 'm²·K/W'],
      ['rfUS', 'Fouling resistance', 'Rf', 'ft²·°F·h/Btu'],
    ],
    [
      ['Distilled / boiler feedwater (< 50 °C)', 0.00009],
      ['Soft municipal water (< 50 °C)', 0.00018],
      ['Hard municipal / river water', 0.00035],
      ['Treated cooling tower water', 0.00018],
      ['Seawater (< 50 °C)', 0.00009],
      ['Seawater (> 50 °C)', 0.00018],
      ['Engine jacket / closed-loop glycol', 0.00018],
      ['Steam · non-oil-bearing', 0.00009],
      ['Steam · exhaust (oil-bearing)', 0.00026],
      ['Compressed air / industrial gases', 0.00035],
      ['Flue gas / combustion exhaust', 0.00176],
      ['Refrigerant liquids', 0.00018],
      ['Refrigerant vapors (oil-bearing)', 0.00035],
      ['Light hydrocarbon / gasoline / naphtha', 0.00018],
      ['Kerosene / light gas oil', 0.00035],
      ['Heavy fuel oil / residuum', 0.00088],
      ['Crude oil (dry, < 120 °C)', 0.00035],
      ['Organic solvents & alcohols', 0.00018],
    ].map(([k, si]) => [k, si, si / 0.1761101838]),
    'tema phe',
    'Standard TEMA tubular and process fouling resistances. Plate exchangers typically allow 20–30% lower fouling factors due to high shear.',
  )
  dataset(
    'rohsenow',
    1,
    'Rohsenow Boiling Constants',
    'Fluid and surface',
    [
      ['csf', 'Surface coefficient', 'Csf'],
      ['boilN', 'Prandtl exponent', 'n'],
    ],
    [
      ['Water · copper (polished)', 0.013, 1.0],
      ['Water · copper (scored)', 0.0068, 1.0],
      ['Water · copper (emery polished)', 0.0128, 1.0],
      ['Water · stainless steel (ground & polished)', 0.006, 1.0],
      ['Water · stainless steel (chemically etched)', 0.0132, 1.0],
      ['Water · stainless steel (mechanically polished)', 0.013, 1.0],
      ['Water · brass', 0.006, 1.0],
      ['Water · nickel', 0.006, 1.0],
      ['Water · platinum', 0.013, 1.0],
      ['Benzene · chromium', 0.010, 1.7],
      ['Ethanol · chromium', 0.0027, 1.7],
      ['n-Pentane · copper (polished)', 0.0154, 1.7],
      ['n-Pentane · chromium', 0.015, 1.7],
      ['Carbon tetrachloride · copper', 0.013, 1.7],
      ['Isopropanol · copper', 0.00225, 1.7],
    ],
    'roh incropera',
    'Nucleate pool boiling constants for q″ = μl hfg [g(ρl−ρv)/σ]¹ᐟ² [cp,l ΔTe / (Csf hfg Prlⁿ)]³.',
  )
  fields([
    ['kCu', 'Copper', 'kCu', 'W/(m·K)'],
    ['kAl', 'Aluminum', 'kAl', 'W/(m·K)'],
    ['kSteel', 'Carbon steel', 'kFe', 'W/(m·K)'],
    ['kSS304', 'Stainless 304', 'kSS', 'W/(m·K)'],
    ['kBrass', 'Brass (70/30)', 'kBr', 'W/(m·K)'],
    ['kNi', 'Nickel', 'kNi', 'W/(m·K)'],
    ['cpCu', 'Copper', 'cpCu', 'kJ/(kg·K)'],
    ['cpAl', 'Aluminum', 'cpAl', 'kJ/(kg·K)'],
    ['cpSteel', 'Carbon steel', 'cpFe', 'kJ/(kg·K)'],
    ['cpSS304', 'Stainless 304', 'cpSS', 'kJ/(kg·K)'],
    ['cpBrass', 'Brass (70/30)', 'cpBr', 'kJ/(kg·K)'],
    ['cpNi', 'Nickel', 'cpNi', 'kJ/(kg·K)'],
  ])
  registerGrid('metalsK', 1, 'Metal Conductivity vs T', 'Thermal conductivity of six engineering metals from 200 to 1000 K.', [300], 'incropera', 'Interpolated from Incropera & DeWitt Table A.1.', { compare: true })
  registerGrid('metalsCp', 1, 'Metal Specific Heat vs T', 'Specific heat capacity of six engineering metals from 200 to 1000 K.', [300], 'incropera', 'Interpolated from Incropera & DeWitt Table A.1.', { compare: true })

  // =========================================================================
  // C. FLUID MECHANICS (Group 2)
  // =========================================================================

  // 12. Sphere, Cylinder & Disk Drag
  fields([
    ['cdSphere', 'Sphere drag', 'CD,sph'],
    ['cdCyl', 'Cylinder (normal)', 'CD,cyl'],
    ['cdDisk', 'Thin disk (normal)', 'CD,disk'],
  ])
  model(
    'dragShapes',
    2,
    'Sphere, Cylinder & Disk Drag',
    'Full-range drag coefficients including the turbulent drag crisis.',
    { Re: geom(0.01, 1e6, 100) },
    [1000],
    'cdSphere cdCyl cdDisk',
    (re) => {
      // Morrison (2013) sphere drag (valid Re < 1e6)
      const cdSph =
        24 / re +
        (2.6 * (re / 5)) / (1 + (re / 5) ** 1.52) +
        (0.411 * (re / 2.63e5) ** -7.94) / (1 + (re / 2.63e5) ** -8) +
        (0.25 * (re / 1e6)) / (1 + re / 1e6)
      // Morrison / White infinite cylinder normal to flow
      const cdCyl =
        1 + 10 / re ** 0.67 + (re > 1e5 ? -0.8 / (1 + (3.5e5 / re) ** 8) : 0)
      // Thin circular disk normal to flow (Clift-Grace-Weber)
      const cdDisk =
        re < 1.5 ? (64 / (PI * re)) * (1 + re / (2 * PI)) : 1.17 + 16 / re ** 0.75
      return [cdSph, cdCyl, cdDisk]
    },
    'morrison drag',
    'Morrison full-range sphere correlation (captures drag crisis near Re ≈ 3×10⁵), infinite cylinder normal to flow, and thin disk normal to flow.',
    { logAxes: ['Re'], compare: true },
  )

  // 13. Flow Meters: Venturi, Flow Nozzle & Gas Expansion Factor
  fields([
    ['cdVenturi', 'Classical Venturi', 'Cd,v'],
    ['cdNozzle', 'ASME Flow Nozzle', 'Cd,n'],
    ['expFactor', 'Gas expansion (P₂/P₁=0.9)', 'Y'],
  ])
  function gasExpansionY(beta, pratio, k) {
    const b4 = beta ** 4
    const num = ((k * pratio ** (2 / k)) / (k - 1)) * ((1 - pratio ** ((k - 1) / k)) / (1 - pratio)) * ((1 - b4) / (1 - b4 * pratio ** (2 / k)))
    return sqrt(num)
  }
  model(
    'flowMeters',
    2,
    'Venturi & Flow Nozzle',
    'ISO 5167 discharge coefficients and compressible gas expansion factor.',
    { Re: geom(1e4, 1e7, 60), boreRatio: span(0.2, 0.75, 22) },
    [2e5, 0.5],
    'cdVenturi cdNozzle expFactor',
    (re, beta) => {
      // ISO 5167 Classical Venturi (machined convergent) ~ 0.995; ASME Long-Radius Nozzle
      const cdV = re >= 2e5 ? 0.995 : 0.985 + 0.01 * ((re - 1e4) / 1.9e5)
      const cdN = 0.9965 - 0.00653 * sqrt((1e6 * beta) / re)
      return [cdV, cdN, gasExpansionY(beta, 0.9, 1.4)]
    },
    'iso5167',
    'Use pipe Reynolds number and β = d/D. Main table evaluates Y at P₂/P₁ = 0.9, γ = 1.4; vary P₂/P₁ below.',
    { logAxes: ['Re'] },
  )
  supplements.flowMeters = (_, inputs, fmt) => ({
    label: 'Pressure ratio (P₂/P₁)',
    initial: 0.9,
    compute: (pr) =>
      pr <= 0.53 || pr >= 1
        ? 'Use P₂/P₁ between 0.53 and 0.999 (subcritical flow).'
        : `Gas expansion factor Y (γ = 1.4) = ${fmt(gasExpansionY(inputs.boreRatio, pr, 1.4))} · (γ = 1.3) = ${fmt(gasExpansionY(inputs.boreRatio, pr, 1.3))}`,
  })

  // 14. Terminal Settling Velocity (Archimedes Number -> Re_t)
  fields([
    ['archimedes', 'Archimedes number', 'Ar'],
    ['reTermSph', 'Sphere terminal Re', 'Reₜ'],
    ['reTerm08', 'Non-spherical (ψ = 0.8)', 'Re₀.₈'],
    ['reTerm06', 'Non-spherical (ψ = 0.6)', 'Re₀.₆'],
  ])
  function solveTerminalRe(ar, psi) {
    // Haider-Levenspiel drag coefficient vs Re: solve Ar = 0.75 * CD(Re, psi) * Re^2
    const A = exp(2.3288 - 6.4581 * psi + 2.4486 * psi * psi)
    const B = 0.0964 + 0.5565 * psi
    const C = exp(4.905 - 13.8944 * psi + 18.4222 * psi * psi - 10.2599 * psi ** 3)
    const D = exp(1.4681 + 12.2584 * psi - 20.7322 * psi * psi + 15.8855 * psi ** 3)
    const cd = (re) => (24 / re) * (1 + A * re ** B) + C / (1 + D / re)
    let lo = 1e-5,
      hi = 1e7
    for (let i = 0; i < 70; i++) {
      const m = sqrt(lo * hi)
      if (0.75 * cd(m) * m * m < ar) lo = m
      else hi = m
    }
    return sqrt(lo * hi)
  }
  model(
    'settling',
    2,
    'Terminal Settling Velocity',
    'Direct Archimedes-to-Reynolds conversion for spherical and non-spherical particles.',
    { archimedes: geom(0.01, 1e10, 90) },
    [1e4],
    'reTermSph reTerm08 reTerm06',
    (ar) => [solveTerminalRe(ar, 1.0), solveTerminalRe(ar, 0.8), solveTerminalRe(ar, 0.6)],
    'morrison drag',
    'Ar = g dₚ³ ρ(ρₚ − ρ)/μ², uₜ = Reₜ μ/(ρ dₚ). Uses Haider–Levenspiel correlation across Stokes, intermediate and Newton regimes.',
    { logAxes: ['archimedes'], compare: true },
  )

  // 15. NPSH & Cavitation Vapor Head Helper
  const npshFluids = [
    ['Water', 'pw', 1000, -0.45],
    ['Ethanol', 'pe', 806, -0.85],
    ['Methanol', 'pm', 810, -0.92],
    ['Benzene', 'pb', 900, -1.06],
    ['Toluene', 'pt', 885, -0.93],
  ]
  fields(npshFluids.map(([name], i) => ['hv' + i, name + ' vapor head', 'hᵥ,' + (i + 1), 'm']))
  model(
    'npsh',
    2,
    'Vapor Head & NPSH Helper',
    'Vapor pressure head Pv/(ρg) for five liquids from 10 to 120 °C.',
    { T: span(10, 120, 55) },
    [60],
    'hv0 hv1 hv2 hv3 hv4',
    (t) => {
      const pv = root.chem.lookup('solvents', { T: t }).values
      return npshFluids.map(([, pcol, rho0, drho]) => {
        const rho = rho0 + drho * t
        return (pv[pcol] * 1000) / (rho * 9.80665)
      })
    },
    'cp',
    'Vapor head hᵥ = Pv/(ρg). For NPSHa = (Psurf − Pv)/(ρg) + z_static − h_f, enter suction pressure below.',
    { compare: true },
  )
  supplements.npsh = (v, inputs, fmt) => ({
    selects: [
      {
        label: 'Liquid',
        initial: '0',
        options: npshFluids.map(([name], i) => [String(i), name]),
      },
    ],
    label: 'Suction pressure (kPa abs, z=0, hf=0)',
    initial: 101.325,
    compute: (psurf, idxStr) => {
      const i = Number(idxStr)
      const [, , rho0, drho] = npshFluids[i]
      const rho = rho0 + drho * inputs.T
      const hs = (psurf * 1000) / (rho * 9.80665)
      const hv = v['hv' + i]
      return `ρ ≈ ${fmt(rho)} kg/m³ · Psurf/(ρg) = ${fmt(hs)} m · Vapor head hᵥ = ${fmt(hv)} m · Base NPSHa (z=0, hf=0) = ${fmt(hs - hv)} m`
    },
  })

  // 16. Expanded Minor Losses (9 -> 22 fittings/valves/entrances)
  dataset(
    'minor',
    2,
    'Fitting & Valve Losses',
    'Fitting or valve',
    [
      ['led', 'Equivalent length', 'Le/D'],
      ['kl', 'Loss coeff (at fD=0.02)', 'KL'],
    ],
    [
      ['Elbow · 90° standard', 30, null],
      ['Elbow · 90° long radius', 16, null],
      ['Elbow · 45° standard', 16, null],
      ['Return bend · 180° close', 50, null],
      ['Tee · flow through run', 20, null],
      ['Tee · flow through branch', 60, null],
      ['Globe valve · fully open', 340, null],
      ['Angle valve · fully open', 150, null],
      ['Gate valve · fully open', 8, null],
      ['Gate valve · 3/4 open', 35, null],
      ['Gate valve · 1/2 open', 160, null],
      ['Gate valve · 1/4 open', 900, null],
      ['Ball valve · fully open', 3, null],
      ['Butterfly valve · fully open', 45, null],
      ['Swing check valve', 100, null],
      ['Foot valve with strainer', 420, null],
      ['Pipe entrance · sharp-edged', null, 0.5],
      ['Pipe entrance · slightly rounded', null, 0.25],
      ['Pipe entrance · well-rounded', null, 0.04],
      ['Pipe entrance · inward projecting (Borda)', null, 0.78],
      ['Pipe exit (submerged)', null, 1.0],
      ['Sudden expansion (d/D = 0.5)', null, 0.5625],
    ].map(([name, led, klFixed]) =>
      led !== null ? [name, led, led * 0.02] : [name, klFixed / 0.02, klFixed],
    ),
    'loss',
    'Fittings & valves use KL = fD × Le/D (table shows fD = 0.02; adjust fD below). Entrances/exits have fixed geometric KL.',
  )

  // =========================================================================
  // D. MASS TRANSFER (Group 3)
  // =========================================================================

  // 17. Eckert / GPDC Packed-Tower Flooding & Pressure Drop
  fields([
    ['flv', 'Flow parameter', 'FLV'],
    ['yFlood', 'Flooding ordinate', 'Yflood'],
    ['y800', 'ΔP = 800 Pa/m', 'Y₈₀₀'],
    ['y400', 'ΔP = 400 Pa/m', 'Y₄₀₀'],
    ['y200', 'ΔP = 200 Pa/m', 'Y₂₀₀'],
  ])
  function eckertFloodY(flv) {
    // Treybal / Kessler-Wankat fit of the Eckert GPDC flooding curve (valid 0.01 <= Flv <= 10)
    const x = log10(flv)
    return exp(-3.635 - 1.38 * x - 0.195 * x * x)
  }
  model(
    'gpdc',
    3,
    'Eckert GPDC Flooding Chart',
    'Packed-tower flooding and constant pressure-drop ordinates vs flow parameter.',
    { flv: geom(0.01, 5, 80) },
    [0.1],
    'yFlood y800 y400 y200',
    (flv) => {
      const yf = eckertFloodY(flv)
      return [yf, yf * 0.72, yf * 0.52, yf * 0.34]
    },
    'gpdcRef',
    'FLV = (L/G)√(ρG/ρL). Y = G′² Fp ψ μL⁰·² / [ρG (ρL−ρG) g_c]. Uses standard Eckert flooding correlation; compute G′flood below.',
    { logAxes: ['flv'], compare: true },
  )
  supplements.gpdc = (v, _, fmt) => ({
    label: 'Packing factor Fp (m⁻¹) — e.g. 170',
    initial: 170,
    compute: (fp) => {
      if (fp <= 0) return 'Enter a positive packing factor.'
      // Typical air-water test: rhoG=1.2, rhoL=1000, muL=1 cP, g=9.81
      const gFloodAirWater = sqrt((v.yFlood * 1.2 * (1000 - 1.2) * 9.80665) / (fp * 1.0 ** 0.2))
      return `At Fp = ${fmt(fp)} m⁻¹ (air–water at 20 °C, ρG=1.2, ρL=1000, μL=1 cP): G′flood ≈ ${fmt(gFloodAirWater)} kg/(m²·s) · u_G,flood ≈ ${fmt(gFloodAirWater / 1.2)} m/s`
    },
  })

  // 18. Any-Pair Binary Gas Diffusivity (Chapman-Enskog & Fuller)
  const fullerVol = {
    Air: 20.1, Nitrogen: 17.9, Oxygen: 16.6, CarbonDioxide: 26.9, CarbonMonoxide: 18.9,
    Hydrogen: 7.07, Helium: 2.88, Ammonia: 14.9, Water: 12.7, Methane: 24.42,
    Ethane: 44.88, Propane: 65.34, Ethanol: 51.77, Methanol: 31.31, Acetone: 66.22,
    Benzene: 90.96, Toluene: 111.42, SulfurDioxide: 41.1, Argon: 16.1, Neon: 5.59,
  }
  const gasPairsList = Object.keys(fullerVol).filter((k) => k === 'Air' || root.grids.lj.categories.includes(k))
  function ljLookup(name) {
    if (name === 'Air') return [3.62, 97.0, 28.965]
    return root.grids.lj.rows[root.grids.lj.categories.indexOf(name)]
  }
  function omegaDFn(t) {
    return 1.06036 / t ** 0.1561 + 0.193 / exp(0.47635 * t) + 1.03587 / exp(1.52996 * t) + 1.76474 / exp(3.89411 * t)
  }
  function calcGasPairD(tK, pAtm, gasA, gasB) {
    const [sA, eA, mA] = ljLookup(gasA),
      [sB, eB, mB] = ljLookup(gasB)
    const tr = tK / sqrt(eA * eB)
    const dCE = (1.8583e-7 * sqrt(tK ** 3 * (1 / mA + 1 / mB))) / (pAtm * ((sA + sB) / 2) ** 2 * omegaDFn(tr))
    const dFul = (1e-7 * tK ** 1.75 * sqrt(1 / mA + 1 / mB)) / (pAtm * (Math.cbrt(fullerVol[gasA]) + Math.cbrt(fullerVol[gasB])) ** 2)
    return [dCE, dFul]
  }
  fields([
    ['dCE', 'Chapman–Enskog Dᴀʙ', 'Dᴄᴇ', 'm²/s'],
    ['dFuller', 'Fuller Dᴀʙ', 'Dꜰ', 'm²/s'],
  ])
  model(
    'gasPairD',
    3,
    'Any-Pair Gas Diffusivity',
    'Binary gas diffusivity for CO₂–Air (default) or any selected gas pair.',
    { kelvin: span(250, 1000, 75), atmP: span(0.1, 5, 49) },
    [298.15, 1],
    'dCE dFuller',
    (t, p) => calcGasPairD(t, p, 'CarbonDioxide', 'Air'),
    'chapman fuller ljref',
    'Main table shows CO₂ in Air. Select any pair of gases from the 19-species library below to compute both Chapman–Enskog and Fuller diffusivities.',
    { compare: true },
  )
  supplements.gasPairD = (_, inputs, fmt) => ({
    selects: [
      { label: 'Gas A', initial: 'CarbonDioxide', options: gasPairsList.map((k) => [k, k]) },
      { label: 'Gas B', initial: 'Air', options: gasPairsList.map((k) => [k, k]) },
    ],
    compute: (_, gA, gB) => {
      if (gA === gB) return 'Select two different gases (self-diffusion shown below).'
      const [dCE, dFul] = calcGasPairD(inputs.kelvin, inputs.atmP, gA, gB)
      return `${gA}–${gB} at ${fmt(inputs.kelvin)} K, ${fmt(inputs.atmP)} atm: Chapman–Enskog = ${fmt(dCE)} m²/s · Fuller = ${fmt(dFul)} m²/s`
    },
  })

  // 19. Wetted-Wall Column Mass Transfer (Gilliland-Sherwood)
  model(
    'wettedWall',
    3,
    'Wetted-Wall Column',
    'Gilliland–Sherwood correlation for mass transfer inside a falling-film column.',
    { Re: geom(2000, 50000, 60), Sc: geom(0.5, 100, 30) },
    [10000, 0.6],
    'Sh jD',
    (r, s) => {
      const sh = 0.023 * r ** 0.83 * s ** 0.44
      return [sh, sh / (r * Math.cbrt(s))]
    },
    'sh',
    'Sh = 0.023 Re⁰·⁸³ Sc⁰·⁴⁴ using gas Reynolds number based on relative velocity. Valid for 2000 < Re < 35000 and 0.6 < Sc < 2.5 (extrapolated to higher Sc with caution).',
    { logAxes: ['Re'] },
  )

  // 20. Polar & Reactive Gases Henry Solubility in Water
  fields([
    ['khNH3', 'Ammonia (NH₃)', 'kₕ,₁', 'mol/(kg·bar)'],
    ['khSO2', 'Sulfur dioxide (SO₂)', 'kₕ,₂', 'mol/(kg·bar)'],
    ['khHCl', 'Hydrogen chloride (HCl)', 'kₕ,₃', 'mol/(kg·bar)'],
    ['khCl2', 'Chlorine (Cl₂)', 'kₕ,₄', 'mol/(kg·bar)'],
  ])
  const polarHenry = [
    [59, 4100],   // NH3 (Sander 2023)
    [1.2, 2900],  // SO2
    [20000, 9000], // HCl (physical effective constant before dissociation, Sander)
    [0.092, 2100], // Cl2
  ]
  model(
    'henryPolar',
    3,
    'Polar & Reactive Gas Solubility',
    'Henry solubility constants in water for NH₃, SO₂, HCl and Cl₂.',
    { T: span(0, 60, 60) },
    [25],
    'khNH3 khSO2 khHCl khCl2',
    (t) => polarHenry.map(([k0, dHR]) => k0 * exp(dHR * (1 / (t + 273.15) - 1 / 298.15))),
    'sander henry',
    'Physical (intrinsic) Henry solubility in mol/(kg·bar) at infinite dilution. Note: NH₃, SO₂, HCl and Cl₂ undergo aqueous dissociation/hydrolysis, increasing apparent total solubility.',
    { compare: true },
  )

  // 21. Multi-Solvent Wilke-Chang Supplement on existing 'wilke' table
  const wcSolvents = [
    ['water', 18.01528, 2.6, 'Water (φ = 2.6)'],
    ['methanol', 32.042, 1.9, 'Methanol (φ = 1.9)'],
    ['ethanol', 46.06844, 1.5, 'Ethanol (φ = 1.5)'],
    ['benzene', 78.1118, 1.0, 'Benzene (φ = 1.0)'],
    ['toluene', 92.1384, 1.0, 'Toluene (φ = 1.0)'],
  ]
  supplements.wilke = (_, inputs, fmt) => ({
    selects: [
      { label: 'Solvent', initial: 'water', options: wcSolvents.map(([id, , , lbl]) => [id, lbl]) },
      {
        label: 'Solute',
        initial: 'Ethanol',
        options: ['Ethanol', 'Methanol', 'Acetone', 'Benzene', 'Toluene'].map((s) => [s, s]),
      },
    ],
    compute: (_, solvId, solute) => {
      const t = inputs.T
      if (t < 10 || t > 60) return 'Solvent viscosity comparison covers 10–60 °C.'
      const [, mwSolv, phi] = wcSolvents.find((s) => s[0] === solvId)
      const mu = root.chem.lookup('liquids', { T: t }).values[solvId]
      const g = root.grids.volumes
      const vb = g.rows[g.categories.indexOf(solute)][1]
      const d = (7.4e-12 * sqrt(phi * mwSolv) * (t + 273.15)) / (mu * vb ** 0.6)
      return `D(${solute} in ${solvId}) = ${fmt(d)} m²/s (μ_solvent = ${fmt(mu)} mPa·s, Vb = ${fmt(vb)} cm³/mol)`
    },
  })

  // 22. Expanded Tower Packing Catalog (5 -> 22 packings)
  dataset(
    'packing',
    3,
    'Random & Structured Tower Packings',
    'Packing type',
    [
      ['specificA', 'Specific area', 'aₚ', 'm²/m³'],
      ['void', 'Porosity', 'ε'],
      ['fp', 'Packing factor', 'Fp', 'm⁻¹'],
    ],
    [
      ['Raschig ring · ceramic 0.5 in (13 mm)', 370, 0.64, 1900],
      ['Raschig ring · ceramic 1 in (25 mm)', 190, 0.74, 525],
      ['Raschig ring · ceramic 1.5 in (38 mm)', 120, 0.73, 310],
      ['Raschig ring · ceramic 2 in (50 mm)', 92, 0.74, 215],
      ['Raschig ring · metal 1 in (25 mm)', 185, 0.86, 450],
      ['Pall ring · metal 0.625 in (16 mm)', 341, 0.92, 230],
      ['Pall ring · metal 1 in (25 mm)', 205, 0.94, 183],
      ['Pall ring · metal 1.5 in (38 mm)', 130, 0.95, 130],
      ['Pall ring · metal 2 in (50 mm)', 102, 0.96, 89],
      ['Pall ring · plastic 1 in (25 mm)', 207, 0.90, 180],
      ['Pall ring · plastic 2 in (50 mm)', 102, 0.92, 85],
      ['Berl saddle · ceramic 0.5 in (13 mm)', 465, 0.62, 790],
      ['Berl saddle · ceramic 1 in (25 mm)', 250, 0.68, 360],
      ['Berl saddle · ceramic 1.5 in (38 mm)', 150, 0.71, 215],
      ['Intalox saddle · ceramic 1 in (25 mm)', 255, 0.73, 302],
      ['Intalox saddle · ceramic 1.5 in (38 mm)', 195, 0.76, 170],
      ['Intalox saddle · ceramic 2 in (50 mm)', 118, 0.79, 130],
      ['IMTP · metal #25', 226, 0.97, 135],
      ['IMTP · metal #40', 151, 0.97, 79],
      ['Mellapak 250Y · structured sheet metal', 250, 0.96, 66],
      ['Mellapak 350Y · structured sheet metal', 350, 0.95, 92],
      ['Mellapak 500Y · structured sheet metal', 500, 0.91, 131],
    ],
    'pack gpdcRef',
    'Nominal packing surface area aₚ, void fraction ε, and GPDC packing factor Fp (SI units, m⁻¹).',
  )

  // =========================================================================
  // E. MATERIAL & ENERGY BALANCES (Group 4)
  // =========================================================================

  // 23. Unified Variable-Pressure Drying & Psychrometric Air (replaces drying80/101/120)
  function waterPsat(t) {
    const tr = (t + 273.15) / 647.096,
      x = 1 - tr
    return 22064 * exp((-7.85951783 * x + 1.84408259 * x ** 1.5 - 11.7866497 * x ** 3 + 22.6807411 * x ** 3.5 - 15.9618719 * x ** 4 + 1.80122502 * x ** 7.5) / tr)
  }
  function dryingProps(t, r, pTot) {
    const ps = waterPsat(t),
      p = (ps * r) / 100,
      w = (0.621945 * p) / (pTot - p)
    if (p >= pTot || w > 3) return null
    return [w, 1.006 * t + w * (2501 + 1.86 * t), (0.287042 * (t + 273.15) * (1 + 1.607858 * w)) / pTot, p, ps]
  }
  model(
    'dryingAir',
    4,
    'Drying & High-T Moist Air',
    'Ideal moist air up to 150 °C at 101.325 kPa or any user-specified pressure.',
    { T: span(5, 150, 145), R: span(0.1, 100, 100) },
    [90, 10],
    'W ha va pv pSat',
    (t, r) => dryingProps(t, r, 101.325) || Array(5).fill(null),
    'psy henWater',
    'Main table uses P = 101.325 kPa; enter any total pressure (50–300 kPa) below. Capped at humidity ratio ω ≤ 3 kg/kg.',
  )
  supplements.dryingAir = (_, inputs, fmt) => ({
    label: 'Total pressure (kPa abs)',
    initial: 101.325,
    compute: (pTot) => {
      if (pTot < 50 || pTot > 300) return 'Enter a pressure between 50 and 300 kPa.'
      const res = dryingProps(inputs.T, inputs.R, pTot)
      if (!res) return 'Water partial pressure exceeds total pressure or ω > 3 kg/kg at this state.'
      const [w, ha, va, pv] = res
      return `At P = ${fmt(pTot)} kPa: ω = ${fmt(w)} kg/kg · h = ${fmt(ha)} kJ/kg · v = ${fmt(va)} m³/kg · pv = ${fmt(pv)} kPa`
    },
  })

  // 24. Heat of Solution (Felder Table B.11)
  fields([
    ['rSol', 'Moles H₂O / mole solute', 'r'],
    ['h2so4', 'Sulfuric acid H₂SO₄(l)', 'ΔHₛ,₁', 'kJ/mol'],
    ['naoh', 'Sodium hydroxide NaOH(s)', 'ΔHₛ,₂', 'kJ/mol'],
    ['hcl', 'Hydrogen chloride HCl(g)', 'ΔHₛ,₃', 'kJ/mol'],
  ])
  registerGrid('heatSolution', 4, 'Heats of Solution (25 °C)', 'Integral heats of solution at 25 °C from Felder & Rousseau Table B.11.', [10], 'felderB', 'Enthalpy change (kJ per mole solute) when dissolving 1 mol pure solute into r mol pure water at 25 °C.', { compare: true })

  // 25. Standard Heats of Combustion (Felder Table B.1, 25 C)
  dataset(
    'combustion',
    4,
    'Standard Heats of Combustion',
    'Fuel / compound',
    [
      ['mwComb', 'Molar mass', 'M', 'g/mol'],
      ['hhvMol', 'HHV (H₂O liquid)', '−ΔHc°(l)', 'kJ/mol'],
      ['lhvMol', 'LHV (H₂O vapor)', '−ΔHc°(g)', 'kJ/mol'],
      ['hhvKg', 'HHV specific', 'HHV', 'MJ/kg'],
    ],
    [
      ['Hydrogen H₂(g)', 2.016, 285.83, 241.82],
      ['Carbon (graphite) C(s)', 12.011, 393.51, 393.51],
      ['Carbon monoxide CO(g)', 28.010, 282.98, 282.98],
      ['Methane CH₄(g)', 16.043, 890.36, 802.34],
      ['Ethane C₂H₆(g)', 30.070, 1559.9, 1427.8],
      ['Propane C₃H₈(g)', 44.097, 2219.2, 2043.1],
      ['n-Butane C₄H₁₀(g)', 58.123, 2877.4, 2657.3],
      ['i-Butane C₄H₁₀(g)', 58.123, 2868.8, 2648.7],
      ['n-Pentane C₅H₁₂(l)', 72.150, 3509.0, 3244.9],
      ['n-Hexane C₆H₁₄(l)', 86.177, 4163.2, 3855.1],
      ['n-Heptane C₇H₁₆(l)', 100.204, 4817.0, 4464.9],
      ['n-Octane C₈H₁₈(l)', 114.231, 5470.7, 5074.6],
      ['Ethylene C₂H₄(g)', 28.054, 1411.0, 1323.0],
      ['Propylene C₃H₆(g)', 42.081, 2058.5, 1926.5],
      ['Acetylene C₂H₂(g)', 26.038, 1299.6, 1255.6],
      ['Benzene C₆H₆(l)', 78.114, 3267.6, 3135.6],
      ['Toluene C₇H₈(l)', 92.141, 3910.3, 3734.3],
      ['Methanol CH₃OH(l)', 32.042, 726.1, 638.1],
      ['Ethanol C₂H₅OH(l)', 46.069, 1366.8, 1234.8],
      ['1-Propanol C₃H₇OH(l)', 60.096, 2021.3, 1845.3],
      ['Acetone (CH₃)₂CO(l)', 58.080, 1790.0, 1658.0],
      ['Acetic acid CH₃COOH(l)', 60.052, 874.2, 786.2],
      ['Formaldehyde HCHO(g)', 30.026, 570.7, 526.7],
      ['Diethyl ether (C₂H₅)₂O(l)', 74.123, 2723.9, 2503.8],
      ['Ammonia NH₃(g) → N₂ + H₂O', 17.031, 382.6, 316.6],
      ['Hydrogen sulfide H₂S(g) → SO₂', 34.082, 562.6, 518.6],
      ['Glucose C₆H₁₂O₆(s)', 180.156, 2803.0, 2538.9],
      ['Sucrose C₁₂H₂₂O₁₁(s)', 342.297, 5643.4, 5159.3],
      ['Urea CO(NH₂)₂(s) → N₂', 60.056, 632.0, 544.0],
      ['Phenol C₆H₅OH(s)', 94.113, 3053.5, 2921.5],
    ].map(([name, mw, hhv, lhv]) => [name, mw, hhv, lhv, hhv / mw]),
    'felderB std',
    'Positive heating values (−ΔHc°) at 25 °C and 1 atm to CO₂(g) and H₂O (liquid for HHV, vapor for LHV).',
  )

  // 26. Expanded Unit Conversion Reference (12 -> 26 pairs)
  dataset(
    'units',
    4,
    'US & SI Unit Conversions',
    'Conversion',
    [
      ['factor', 'Multiply by', 'k'],
      ['intercept', 'Then add', 'b'],
    ],
    [
      ['psi → kPa', 6.894757293, 0],
      ['atm → kPa', 101.325, 0],
      ['bar → kPa', 100, 0],
      ['mmHg (torr) → kPa', 0.133322368, 0],
      ['in H₂O (4 °C) → kPa', 0.249082, 0],
      ['°F → °C', 5 / 9, -160 / 9],
      ['°R → K', 5 / 9, 0],
      ['lbm → kg', 0.45359237, 0],
      ['ft → m', 0.3048, 0],
      ['in → mm', 25.4, 0],
      ['ft³ → m³', 0.028316846592, 0],
      ['US gal → L', 3.785411784, 0],
      ['bbl (oil, 42 gal) → m³', 0.158987295, 0],
      ['lbm/ft³ → kg/m³', 16.01846337, 0],
      ['Btu (IT) → kJ', 1.055055853, 0],
      ['cal (th) → J', 4.184, 0],
      ['Btu/lbm → kJ/kg', 2.326, 0],
      ['Btu/(lbm·°F) → kJ/(kg·K)', 4.1868, 0],
      ['hp (mech) → kW', 0.745699872, 0],
      ['Btu/h → W', 0.29307107, 0],
      ['cP → Pa·s', 0.001, 0],
      ['lbm/(ft·s) → Pa·s', 1.488163944, 0],
      ['ft²/h → m²/s', 2.58064e-5, 0],
      ['Btu/(h·ft·°F) → W/(m·K)', 1.730734666, 0],
      ['Btu/(h·ft²·°F) → W/(m²·K)', 5.678263341, 0],
      ['ft·lbf/lbm → J/kg', 2.98906692, 0],
    ],
    'nistUnits',
    'Output = k × input + b. Reverse using (output − b) / k.',
  )

  // =========================================================================
  // F. UNIT OPERATIONS (Group 5)
  // =========================================================================

  // 27. DePriester Light Hydrocarbon K-Values (McWilliams 1973 equation)
  // ln(K) = aT1/T_R^2 + aT2/T_R + aT6 + aP1*ln(P_psia) + aP2/P_psia^2 + aP3/P_psia
  const dpCoeffs = [
    ['kC1', 'Methane (C₁)', [-292860, 0, 8.2445, -0.8951, 59.8465, 0]],
    ['kC2', 'Ethane (C₂)', [-687248.25, 0, 7.90694, -0.886, 49.02654, 0]],
    ['kC3', 'Propane (C₃)', [-970688.5625, 0, 7.15059, -0.76984, 0, 6.90224]],
    ['kiC4', 'Isobutane (iC₄)', [-1166846, 0, 7.72668, -0.92213, 0, 0]],
    ['knC4', 'n-Butane (nC₄)', [-1280557, 0, 7.94986, -0.96455, 0, 0]],
    ['knC5', 'n-Pentane (nC₅)', [-1524891, 0, 7.33129, -0.89143, 0, 0]],
    ['knC6', 'n-Hexane (nC₆)', [-1778901, 0, 6.96783, -0.84634, 0, 0]],
    ['knC7', 'n-Heptane (nC₇)', [-2013803, 0, 6.52914, -0.79543, 0, 0]],
  ]
  fields(dpCoeffs.map(([id, name]) => [id, name, 'K']))
  model(
    'depriester',
    5,
    'DePriester K-Values',
    'Light hydrocarbon vapor–liquid equilibrium K = y/x via McWilliams correlation.',
    { T: span(-70, 200, 90), P: geom(100, 6000, 50) },
    [25, 1000],
    dpCoeffs.map((c) => c[0]).join(' '),
    (tC, pKpa) => {
      const tR = (tC + 273.15) * 1.8
      const pPsia = pKpa * 0.1450377377
      return dpCoeffs.map(([, , [a1, a2, a6, p1, p2, p3]]) =>
        exp(a1 / (tR * tR) + a2 / tR + a6 + p1 * log(pPsia) + p2 / (pPsia * pPsia) + p3 / pPsia),
      )
    },
    'mcwilliams',
    'McWilliams (1973) analytical fit to the DePriester nomographs. Valid for light-hydrocarbon mixtures from −70 to 200 °C and 100 to 6000 kPa.',
    { logAxes: ['P'], compare: true },
  )

  // 28. Souders-Brown / Fair Tray Flooding Chart
  fields([
    ['traySpace', 'Tray spacing', 'Ts', 'mm'],
    ['csbSI', 'Capacity parameter (SI)', 'Csb,20', 'm/s'],
    ['csbUS', 'Capacity parameter (US)', 'Csb,20', 'ft/s'],
  ])
  function fairCsb(flv, tsMm) {
    // Fit of Fair (1961) flooding curves (σ = 20 mN/m basis) for Ts in [150, 900] mm
    const tsFt = tsMm / 304.8
    const lf = log10(flv)
    // At Ts = 24 in (2 ft), Csb_ft/s ≈ 0.36 at FLV=0.05..0.1, dropping to ~0.07 at FLV=1
    const base24 = 10 ** (-0.795 - 0.505 * lf - 0.15 * lf * lf)
    const spacingScale = (tsFt / 2) ** 0.58
    const csb_fts = min(0.45 * spacingScale, base24 * spacingScale)
    return [csb_fts * 0.3048, csb_fts]
  }
  model(
    'fairFlood',
    5,
    'Souders–Brown / Fair Flooding',
    'Sieve & valve tray capacity factor Csb,20 vs flow parameter and tray spacing.',
    { flv: geom(0.01, 1.0, 60), traySpace: span(150, 900, 30) },
    [0.1, 610],
    'csbSI csbUS',
    fairCsb,
    'fairRef',
    'Csb,20 is based on surface tension σ = 20 mN/m and net area. Correct for actual σ using (σ/20)⁰·² and calculate flooding velocity below.',
    { logAxes: ['flv'] },
  )
  supplements.fairFlood = (v, _, fmt) => ({
    label: 'Liquid surface tension σ (mN/m)',
    initial: 20,
    compute: (sig) => {
      if (sig <= 0) return 'Enter a positive surface tension.'
      const csb = v.csbSI * (sig / 20) ** 0.2
      // Air-water style or typical organic hydrocarbon (rhoL=750, rhoV=2.5)
      const uf = csb * sqrt((750 - 2.5) / 2.5)
      return `Corrected Csb = ${fmt(csb)} m/s · Example u_flood (ρL=750, ρV=2.5 kg/m³) = ${fmt(uf)} m/s`
    },
  })

  // 29. O'Connell Tray Efficiency Correlation
  fields([
    ['alphaMu', 'Relative volatility × viscosity', 'αμL', 'cP'],
    ['eoDist', 'Distillation tray efficiency', 'Eo,dist', '%'],
    ['eoAbs', 'Absorber efficiency (at Hμ/ρ)', 'Eo,abs', '%'],
  ])
  model(
    'oconnell',
    5,
    'O’Connell Tray Efficiency',
    'Overall column tray efficiency for distillation and gas absorption.',
    { alphaMu: geom(0.05, 10, 80) },
    [0.5],
    'eoDist eoAbs',
    (am) => {
      const eoD = min(98, max(10, 50.3 * am ** -0.226))
      const eoA = min(90, max(5, 34 * am ** -0.31))
      return [eoD, eoA]
    },
    'oconnellRef fairRef',
    'Kessler–Wankat analytical fit to O’Connell curves. For distillation input α·μL (cP); for absorbers input (H·M·μL/ρL) equivalent scaling.',
    { logAxes: ['alphaMu'], compare: true },
  )

  // 30. Fenske-Underwood-Gilliland Shortcut Distillation
  fields([
    ['alphaKey', 'Key relative volatility', 'α'],
    ['purity', 'Distillate & bottoms purity', 'xD=1−xB', '%'],
    ['nMinF', 'Fenske minimum stages', 'Nmin'],
    ['rMinU', 'Underwood Rmin (xF=0.5)', 'Rmin'],
    ['rOp', 'Operating reflux (1.3 Rmin)', 'R'],
    ['stagesFUG', 'Gilliland stages (N)', 'N'],
  ])
  function fugCalc(alpha, purPct, xF = 0.5, ratio = 1.3, qFeed = 1.0) {
    const xd = purPct / 100,
      xb = 1 - xd
    const nMin = log((xd / (1 - xd)) * ((1 - xb) / xb)) / log(alpha)
    // Solve Underwood root theta between 1 and alpha: alpha*xF/(alpha-theta) + (1-xF)/(1-theta) = 1 - qFeed
    // Wait: quadratic in theta! For q=1 (sat liquid), theta_root gives Rmin = alpha*xd/(alpha-theta) + (1-xd)/(1-theta) - 1
    const aCoef = 1 - qFeed
    const bCoef = -(alpha * xF + (1 - xF) + (1 - qFeed) * (alpha + 1))
    const cCoef = alpha * xF + alpha * (1 - xF) + (1 - qFeed) * alpha
    let theta
    if (abs(aCoef) < 1e-12) {
      // alpha*xF*(1-theta) + (1-xF)*(alpha-theta) = 0 => theta*(alpha*xF + 1 - xF) = alpha
      theta = alpha / (1 + (alpha - 1) * xF)
    } else {
      // Solve by bisection in (1, alpha) since f(1+) = -inf, f(alpha-) = +inf
      let lo = 1 + 1e-9,
        hi = alpha - 1e-9
      const f = (th) => (alpha * xF) / (alpha - th) + (1 - xF) / (1 - th) - (1 - qFeed)
      for (let i = 0; i < 60; i++) {
        const m = (lo + hi) / 2
        if (f(m) < 0) lo = m
        else hi = m
      }
      theta = (lo + hi) / 2
    }
    const rMin = max(0.01, (alpha * xd) / (alpha - theta) + (1 - xd) / (1 - theta) - 1)
    const R = ratio * rMin
    const X = (R - rMin) / (R + 1)
    const Y = -expm1(((1 + 54.4 * X) * (X - 1)) / ((11 + 117.2 * X) * sqrt(X)))
    const N = (nMin + Y) / (1 - Y)
    return [nMin, rMin, R, N]
  }
  model(
    'fenskeUnderwood',
    5,
    'Fenske–Underwood–Gilliland',
    'Complete shortcut binary distillation: Nmin, Rmin and theoretical stages.',
    { alphaKey: geom(1.1, 8, 60), purity: span(90, 99.9, 45) },
    [2.2, 98],
    'nMinF rMinU rOp stagesFUG',
    (a, p) => fugCalc(a, p, 0.5, 1.3, 1.0),
    'distill',
    'Main table assumes saturated liquid feed (q = 1, xF = 0.5) and R = 1.3 Rmin. Adjust feed thermal quality q below.',
    { logAxes: ['alphaKey'] },
  )
  supplements.fenskeUnderwood = (_, inputs, fmt) => ({
    label: 'Feed thermal quality (q: 1=sat. liq, 0=sat. vap)',
    initial: 1.0,
    compute: (q) => {
      if (q < -0.5 || q > 1.5) return 'Use q between −0.5 and 1.5.'
      const [nm, rm, r, n] = fugCalc(inputs.alphaKey, inputs.purity, 0.5, 1.3, q)
      return `At q = ${fmt(q)} (xF = 0.5, R = 1.3 Rmin): Nmin = ${fmt(nm)} · Rmin = ${fmt(rm)} · R = ${fmt(r)} · Stages N = ${fmt(n)} (⌈N⌉ = ${Math.ceil(n)})`
    },
  })

  // 31. Activity Coefficient Models (Margules, Van Laar, Wilson)
  const actPairs = {
    'Ethanol / Water (78–100 °C)': { mA12: 1.602, mA21: 0.794, vlA12: 1.6798, vlA21: 0.9227, wL12: 0.165, wL21: 0.895 },
    'Methanol / Water (65–100 °C)': { mA12: 0.58, mA21: 0.46, vlA12: 0.60, vlA21: 0.48, wL12: 0.52, wL21: 0.78 },
    'Acetone / Water (56–100 °C)': { mA12: 1.85, mA21: 1.30, vlA12: 1.92, vlA21: 1.35, wL12: 0.25, wL21: 0.62 },
    'Acetone / Chloroform (56–65 °C)': { mA12: -0.78, mA21: -0.58, vlA12: -0.78, vlA21: -0.58, wL12: 1.52, wL21: 1.38 },
    'Benzene / Ethanol (68–80 °C)': { mA12: 1.96, mA21: 1.48, vlA12: 2.02, vlA21: 1.54, wL12: 0.28, wL21: 0.14 },
  }
  fields([
    ['g1Marg', 'Margules γ₁', 'γ₁,M'],
    ['g2Marg', 'Margules γ₂', 'γ₂,M'],
    ['g1VL', 'Van Laar γ₁', 'γ₁,VL'],
    ['g2VL', 'Van Laar γ₂', 'γ₂,VL'],
    ['g1Wil', 'Wilson γ₁', 'γ₁,W'],
    ['g2Wil', 'Wilson γ₂', 'γ₂,W'],
  ])
  function evalActivity(xPct, p) {
    const x1 = xPct / 100,
      x2 = 1 - x1
    const g1M = exp(x2 * x2 * (p.mA12 + 2 * (p.mA21 - p.mA12) * x1))
    const g2M = exp(x1 * x1 * (p.mA21 + 2 * (p.mA12 - p.mA21) * x2))
    let g1VL = 1,
      g2VL = 1
    if (p.vlA12 > 0 && p.vlA21 > 0) {
      g1VL = exp(p.vlA12 / (1 + (p.vlA12 * x1) / max(1e-12, p.vlA21 * x2)) ** 2)
      g2VL = exp(p.vlA21 / (1 + (p.vlA21 * x2) / max(1e-12, p.vlA12 * x1)) ** 2)
      if (x1 === 0) g1VL = exp(p.vlA12)
      if (x2 === 0) g2VL = exp(p.vlA21)
    } else {
      // Negative-deviation Van Laar / Margules fallback when parameters are negative
      g1VL = g1M
      g2VL = g2M
    }
    const ln1 = -log(x1 + p.wL12 * x2) + x2 * (p.wL12 / (x1 + p.wL12 * x2) - p.wL21 / (p.wL21 * x1 + x2))
    const ln2 = -log(x2 + p.wL21 * x1) - x1 * (p.wL12 / (x1 + p.wL12 * x2) - p.wL21 / (p.wL21 * x1 + x2))
    return [g1M, g2M, g1VL, g2VL, exp(ln1), exp(ln2)]
  }
  model(
    'activityModels',
    5,
    'Margules, Van Laar & Wilson',
    'Liquid-phase activity coefficients compared across three classical models.',
    { xi: span(0, 100, 100) },
    [25],
    'g1Marg g2Marg g1VL g2VL g1Wil g2Wil',
    (x) => evalActivity(x, actPairs['Ethanol / Water (78–100 °C)']),
    'prSrk nrtl',
    'Main table uses Ethanol–Water parameters. Compare five binary mixtures below.',
    { compare: true },
  )
  supplements.activityModels = (_, inputs, fmt) => ({
    selects: [
      {
        label: 'Binary mixture',
        initial: 'Ethanol / Water (78–100 °C)',
        options: Object.keys(actPairs).map((k) => [k, k]),
      },
    ],
    compute: (_, name) => {
      const [g1M, g2M, g1VL, g2VL, g1W, g2W] = evalActivity(inputs.xi, actPairs[name])
      return `Margules: γ₁ = ${fmt(g1M)}, γ₂ = ${fmt(g2M)} · Van Laar: γ₁ = ${fmt(g1VL)}, γ₂ = ${fmt(g2VL)} · Wilson: γ₁ = ${fmt(g1W)}, γ₂ = ${fmt(g2W)}`
    },
  })

  // 32. Register grids_v3 Unit Operations datasets
  fields([
    ['xRaf', 'Solute in raffinate (water-rich)', 'xA', 'wt%'],
    ['wRaf', 'Water in raffinate', 'wW', 'wt%'],
    ['sRaf', 'Solvent in raffinate', 'wS', 'wt%'],
    ['xExt', 'Solute in extract (solvent-rich)', 'yA', 'wt%'],
    ['wExt', 'Water in extract', 'yW', 'wt%'],
    ['sExt', 'Solvent in extract', 'yS', 'wt%'],
    ['kDist', 'Distribution coeff (yA/xA)', 'KD'],
    ['xWt', 'Liquid ethanol mass %', 'w₁', '%'],
    ['yWt', 'Vapor ethanol mass %', 'y₁,wt', '%'],
    ['hLiq', 'Saturated liquid enthalpy', 'hL', 'kJ/kg'],
    ['hVap', 'Saturated vapor enthalpy', 'HV', 'kJ/kg'],
    ['solNaCl', 'Sodium chloride (NaCl)', 'S₁', 'g/100g'],
    ['solKCl', 'Potassium chloride (KCl)', 'S₂', 'g/100g'],
    ['solKNO3', 'Potassium nitrate (KNO₃)', 'S₃', 'g/100g'],
    ['solNa2SO4', 'Sodium sulfate (Na₂SO₄)', 'S₄', 'g/100g'],
    ['solMgSO4', 'Magnesium sulfate (MgSO₄)', 'S₅', 'g/100g'],
    ['solCuSO4', 'Copper(II) sulfate (CuSO₄)', 'S₆', 'g/100g'],
    ['solNa2CO3', 'Sodium carbonate (Na₂CO₃)', 'S₇', 'g/100g'],
    ['solSucrose', 'Sucrose (C₁₂H₂₂O₁₁)', 'S₈', 'g/100g'],
  ])
  registerGrid('acetoneChloroformVLE', 5, 'Acetone–Chloroform VLE', 'Maximum-boiling negative azeotrope at 101.325 kPa (Margules + Antoine).', [35], 'prSrk', 'Acetone (1) – Chloroform (2) exhibits negative deviation from Raoult’s law with an azeotrope near 34 mol% acetone and 64.5 °C.')
  registerGrid('lleEther', 5, 'LLE · Water–Acetic Acid–Ether', 'Ternary tie-line compositions at 20 °C (isopropyl ether solvent).', [13], 'felderB', 'Compositions in weight percent. Distribution coefficient KD = yA / xA.')
  registerGrid('lleMibk', 5, 'LLE · Water–Acetone–MIBK', 'Ternary tie-line compositions at 25 °C (MIBK solvent).', [10], 'felderB', 'Compositions in weight percent. Distribution coefficient KD = yA / xA.')
  registerGrid('ponchon', 5, 'Ponchon–Savarit (EtOH–H₂O)', 'Enthalpy–concentration (H–x–y) at 1 atm on a mass-percent basis.', [30], 'distill', 'Reference liquids at 0 °C (h = 0). Uses NRTL equilibrium converted to mass basis with heat of mixing.', { compare: false })
  registerGrid('solubility', 5, 'Aqueous Salt Solubility', 'Anhydrous salt solubility per 100 g water from 0 to 100 °C.', [25], 'felderB', 'Note Na₂SO₄ hydrate transition peak near 32.4 °C. Expressed as g anhydrous solute per 100 g H₂O.', { compare: true })

  // =========================================================================
  // G. REACTION ENGINEERING (Group 6)
  // =========================================================================

  // 33. Unified Variable-Volume CSTR & PFR (replaces order0, order05, order1, order2, order3)
  function varVolSolve(n, d, e) {
    if (n === 0) {
      const x = 100 * min(1, d)
      return [x, x]
    }
    const solveInc = (fn, val, a, b) => {
      if (val > fn(b) || val < fn(a)) return null
      for (let i = 0; i < 55; i++) {
        const m = (a + b) / 2
        if (fn(m) < val) a = m
        else b = m
      }
      return (a + b) / 2
    }
    const fn = (x) => x * ((1 + e * x) / (1 - x)) ** n
    const cstr = solveInc(fn, d, 0, 1)
    const integral = (y) => {
      if (n === 1) return (1 + e) * y + e * expm1(-y)
      if (n === 2) return (1 + e) ** 2 * expm1(y) - 2 * e * (1 + e) * y - e * e * expm1(-y)
      if (n === 3)
        return ((1 + e) ** 3 * expm1(2 * y)) / 2 - 3 * e * (1 + e) ** 2 * expm1(y) + 3 * e * e * (1 + e) * y + e ** 3 * expm1(-y)
      let sum = 0
      for (let j = 0; j <= 60; j++) {
        const v = (y * j) / 60
        sum += (j === 0 || j === 60 ? 1 : j % 2 ? 4 : 2) * sqrt(1 + e * v * (2 - v))
      }
      return (2 * sum * y) / 180
    }
    const sol = solveInc(integral, d, 0, n === 0.5 ? 1 : 50)
    const pfr = n === 0.5 ? (sol === null ? 1 : sol * (2 - sol)) : -expm1(-sol)
    return [100 * cstr, 100 * pfr]
  }
  fields([
    ['cstr1', 'CSTR (1st order)', 'Xᴄ,₁', '%'],
    ['pfr1', 'PFR (1st order)', 'Xᴘ,₁', '%'],
    ['cstr2', 'CSTR (2nd order)', 'Xᴄ,₂', '%'],
    ['pfr2', 'PFR (2nd order)', 'Xᴘ,₂', '%'],
  ])
  model(
    'varVolume',
    6,
    'Variable-Volume CSTR & PFR',
    'Isothermal CSTR and PFR conversion with volume expansion εA.',
    { Da: span(0, 8, 80), expansion: span(-0.8, 2, 28) },
    [1, 0.2],
    'cstr1 pfr1 cstr2 pfr2',
    (d, e) => [...varVolSolve(1, d, e), ...varVolSolve(2, d, e)],
    'fogler',
    'Main table compares n = 1 and n = 2. Select any reaction order (0, 0.5, 1, 2, 3) below. Da = kτ Cᴀ₀ⁿ⁻¹.',
    { compare: true },
  )
  supplements.varVolume = (_, inputs, fmt) => ({
    selects: [
      {
        label: 'Reaction order (n)',
        initial: '1',
        options: [
          ['0', 'Order 0 (zero order)'],
          ['0.5', 'Order 0.5 (half order)'],
          ['1', 'Order 1 (first order)'],
          ['2', 'Order 2 (second order)'],
          ['3', 'Order 3 (third order)'],
        ],
      },
    ],
    compute: (_, nStr) => {
      const [xc, xp] = varVolSolve(Number(nStr), inputs.Da, inputs.expansion)
      return `Order n = ${nStr}: CSTR X = ${fmt(xc)}% · PFR X = ${fmt(xp)}%`
    },
  })

  // 34. Weisz-Hicks Non-Isothermal Pellet Effectiveness (from grids_v3.js)
  fields([
    ['betaPellet', 'Thermicity parameter', 'β'],
    ['eta10', 'γ = 10 effectiveness', 'η₁₀'],
    ['eta15', 'γ = 15 effectiveness', 'η₁₅'],
    ['eta20', 'γ = 20 effectiveness', 'η₂₀'],
  ])
  registerGrid(
    'weiszHicks',
    6,
    'Weisz–Hicks Non-Isothermal Pellet',
    'Spherical catalyst effectiveness with internal heat generation/absorption.',
    [1, 0.2],
    'weiszRef',
    'β = (−ΔHrxn) De CAs / (k_eff Ts); γ = E / (R Ts). Covers single-valued regime β ∈ [−0.2, 0.25], γ ≤ 20 (larger βγ exhibits multiplicity).',
    { compare: true },
  )

  // 35. 0th, 1st & 2nd Order Isothermal Pellet Effectiveness
  fields([
    ['slab0', 'Slab · 0th order', 'η₀,slab'],
    ['slab1', 'Slab · 1st order', 'η₁,slab'],
    ['slab2', 'Slab · 2nd order', 'η₂,slab'],
    ['sph0', 'Sphere · 0th order', 'η₀,sph'],
    ['sph1', 'Sphere · 1st order', 'η₁,sph'],
    ['sph2', 'Sphere · 2nd order', 'η₂,sph'],
  ])
  model(
    'pelletOrders',
    6,
    'Pellet Orders (n = 0, 1, 2)',
    'Isothermal slab and sphere effectiveness factors across reaction orders.',
    { thiele: geom(0.05, 100, 80) },
    [2],
    'slab0 slab1 slab2 sph0 sph1 sph2',
    (phi) => {
      // Exact 0th-order slab: dead zone appears for phi > sqrt(2) -> eta = sqrt(2)/phi
      const s0 = phi <= sqrt(2) ? 1 : sqrt(2) / phi
      // Exact 0th-order sphere: dead zone for phi > sqrt(6); solve 1 - 6/phi^2 = 3*lambda^2 - 2*lambda^3, eta = 1 - lambda^3
      let sp0 = 1
      if (phi > sqrt(6)) {
        const rhs = 1 - 6 / (phi * phi)
        let lo = 0,
          hi = 1
        for (let i = 0; i < 45; i++) {
          const m = (lo + hi) / 2
          if (3 * m * m - 2 * m ** 3 < rhs) lo = m
          else hi = m
        }
        const lam = (lo + hi) / 2
        sp0 = 1 - lam ** 3
      }
      const s1 = Math.tanh(phi) / phi
      const sp1 = (3 * (phi / Math.tanh(phi) - 1)) / (phi * phi)
      // Generalized Bischoff modulus for n = 2: phi_gen = phi * sqrt((n+1)/2) = phi * sqrt(1.5)
      const pg = phi * sqrt(1.5)
      const s2 = Math.tanh(pg) / pg
      const sp2 = (3 * (pg / Math.tanh(pg) - 1)) / (pg * pg)
      return [s0, s1, s2, sp0, sp1, sp2]
    },
    'pellet weiszRef',
    'Exact analytical solutions for n = 0 and n = 1; Bischoff generalized modulus for n = 2.',
    { logAxes: ['thiele'], compare: true },
  )

  // 36. Weisz-Prater & Mears Transport Criteria
  fields([
    ['BiM', 'Mass Biot number (kc R/De)', 'Biₘ'],
    ['cWP', 'Weisz–Prater parameter', 'Cwp'],
    ['cMears', 'Mears criterion (ηφ²/Biₘ)', 'CM'],
    ['etaOverall', 'Overall effectiveness (1st order)', 'Ω'],
  ])
  model(
    'catalystCriteria',
    6,
    'Weisz–Prater & Mears Criteria',
    'Internal pore-diffusion and external film-transport diagnostic parameters.',
    { thiele: geom(0.05, 20, 60), BiM: geom(0.1, 1000, 40) },
    [1, 50],
    'cWP cMears etaOverall',
    (phi, bim) => {
      const eta = (3 * (phi / Math.tanh(phi) - 1)) / (phi * phi)
      const cwp = eta * phi * phi
      const cm = cwp / (3 * bim) // using observable rate (-r_obs)*R/(kc*C_Ab) = (eta*phi^2/3)/Bi_m
      const omega = eta / (1 + cwp / (3 * bim))
      return [cwp, cm, omega]
    },
    'weiszRef',
    'Internal diffusion negligible when Cwp = ηφ² ≪ 1. External film resistance negligible when Mears CM = ηφ²/(3 Biₘ) < 0.15/n (sphere R = 3 Vp/Ap).',
    { logAxes: ['thiele'] },
  )

  // 37. Reversible Equilibrium Conversion (van 't Hoff)
  fields([
    ['dHrxn', 'Reaction enthalpy', 'ΔHrxn°', 'kJ/mol'],
    ['keq', 'Equilibrium constant', 'K(T)'],
    ['xeAB', 'Equilibrium X (A ⇌ B)', 'Xe,1:1', '%'],
    ['xeA2B', 'Equilibrium X (A ⇌ 2B, 1 bar)', 'Xe,1:2', '%'],
  ])
  function eqConvCalc(tC, dhKJ, k298) {
    const T = tC + 273.15
    const K = k298 * exp((-dhKJ * 1000 / R_GAS) * (1 / T - 1 / 298.15))
    const xe11 = (100 * K) / (1 + K)
    // A <-> 2B at P = 1 bar: K = 4 X^2 / (1 - X^2) => X = sqrt(K / (4 + K))
    const xe12 = 100 * sqrt(K / (4 + K))
    return [K, xe11, xe12]
  }
  model(
    'eqConversion',
    6,
    'Equilibrium Conversion (van ’t Hoff)',
    'Temperature dependence of K(T) and reversible equilibrium conversion.',
    { T: span(25, 900, 90), dHrxn: span(-120, 120, 48) },
    [250, -50],
    'keq xeAB xeA2B',
    (t, dh) => eqConvCalc(t, dh, 10),
    'fogler prSrk',
    'Main table anchors K(298.15 K) = 10 with constant ΔHrxn°; adjust K(298.15 K) below. Pure A feed at 1 bar.',
  )
  supplements.eqConversion = (_, inputs, fmt) => ({
    label: 'Reference K at 298.15 K',
    initial: 10,
    compute: (k0) => {
      if (k0 <= 0) return 'Enter a positive equilibrium constant.'
      const [K, x1, x2] = eqConvCalc(inputs.T, inputs.dHrxn, k0)
      return `K(${fmt(inputs.T)} °C) = ${fmt(K)} · Xe (A ⇌ B) = ${fmt(x1)}% · Xe (A ⇌ 2B, 1 bar) = ${fmt(x2)}%`
    },
  })

  // 38. RTD Curves E(θ) for Tanks-in-Series & Axial Dispersion
  fields([
    ['thetaRTD', 'Dimensionless time', 'θ = t/τ'],
    ['eTank1', 'CSTR (N = 1)', 'E₁(θ)'],
    ['eTank2', 'Tanks in series (N = 2)', 'E₂(θ)'],
    ['eTank5', 'Tanks in series (N = 5)', 'E₅(θ)'],
    ['eTank10', 'Tanks in series (N = 10)', 'E₁₀(θ)'],
    ['eDisp10', 'Axial dispersion (Pe = 10)', 'Ed,10'],
    ['eDisp50', 'Axial dispersion (Pe = 50)', 'Ed,50'],
  ])
  model(
    'rtdCurves',
    6,
    'RTD Age Distribution E(θ)',
    'Dimensionless exit age distribution for Tanks-in-Series and Axial Dispersion.',
    { thetaRTD: span(0.02, 4, 99) },
    [0.8],
    'eTank1 eTank2 eTank5 eTank10 eDisp10 eDisp50',
    (th) => {
      const tankE = (n) => {
        let fact = 1
        for (let i = 2; i < n; i++) fact *= i
        return (n ** n * th ** (n - 1) * exp(-n * th)) / fact
      }
      const openDispE = (pe) => sqrt(pe / (4 * PI * th)) * exp((-pe * (1 - th) ** 2) / (4 * th))
      return [tankE(1), tankE(2), tankE(5), tankE(10), openDispE(10), openDispE(50)]
    },
    'fogler',
    'Tanks-in-series E(θ) = N(Nθ)ᴺ⁻¹ exp(−Nθ)/(N−1)!. Dispersion uses open–open boundary analytical profile.',
    { compare: true },
  )

  // =========================================================================
  // H. PROCESS CONTROL (Group 7)
  // =========================================================================

  // 39. FOPDT PID Tuning (Cohen-Coon, IMC/SIMC, ITAE, Ziegler-Nichols)
  fields([
    ['deadRatio', 'Dead-time / time constant', 'θ/τ'],
    ['kcCC', 'Cohen–Coon PID (KcK)', 'KcK,cc'],
    ['tiCC', 'Cohen–Coon (τI/τ)', 'τI/τ,cc'],
    ['tdCC', 'Cohen–Coon (τD/τ)', 'τD/τ,cc'],
    ['kcSIMC', 'SIMC PI (KcK, τc=θ)', 'KcK,s'],
    ['tiSIMC', 'SIMC (τI/τ)', 'τI/τ,s'],
    ['kcITAE', 'ITAE Load PID (KcK)', 'KcK,i'],
    ['kcZN', 'ZN Open-Loop PID (KcK)', 'KcK,zn'],
  ])
  function fopdtRules(r) {
    // Cohen-Coon PID
    const kcCC = (1 / r) * (4 / 3 + r / 4)
    const tiCC = (r * (32 + 6 * r)) / (13 + 8 * r)
    const tdCC = (4 * r) / (11 + 2 * r)
    // Skogestad SIMC PI with aggressive/standard tuning tau_c = theta: Kc*K = tau/(tau_c + theta) = 1/(2r), tau_I = min(tau, 4*(tau_c + theta)) = min(1, 8r)
    const kcSIMC = 1 / (2 * r)
    const tiSIMC = min(1, 8 * r)
    // ITAE Disturbance rejection PID (Seborg Table 12.2): Kc*K = 1.357*(theta/tau)^-0.947
    const kcITAE = 1.357 * r ** -0.947
    // Ziegler-Nichols Open-Loop PID: Kc*K = 1.2 * tau/theta
    const kcZN = 1.2 / r
    return [kcCC, tiCC, tdCC, kcSIMC, tiSIMC, kcITAE, kcZN]
  }
  model(
    'fopdtTuning',
    7,
    'FOPDT PID Tuning Rules',
    'Cohen–Coon, SIMC (IMC), ITAE and Ziegler–Nichols tuning from process θ/τ.',
    { deadRatio: geom(0.05, 2.0, 70) },
    [0.25],
    'kcCC tiCC tdCC kcSIMC tiSIMC kcITAE kcZN',
    fopdtRules,
    'seborg pid',
    'For FOPDT model G(s) = K exp(−θs)/(τs + 1). SIMC uses τc = θ. Multiply dimensionless KcK by 1/K and τI/τ, τD/τ by τ.',
    { logAxes: ['deadRatio'], compare: true },
  )
  supplements.fopdtTuning = (v, inputs, fmt) => ({
    label: 'Process steady gain K',
    initial: 1.5,
    compute: (K) => {
      if (K === 0) return 'Enter a nonzero process gain.'
      const r = inputs.deadRatio
      return `At K = ${fmt(K)} (τ = 1): Cohen–Coon Kc = ${fmt(v.kcCC / K)}, τI/τ = ${fmt(v.tiCC)}, τD/τ = ${fmt(v.tdCC)} · SIMC Kc = ${fmt(v.kcSIMC / K)}, τI/τ = ${fmt(v.tiSIMC)} · ITAE Kc = ${fmt(v.kcITAE / K)}`
    },
  })

  // 40. Bode Frequency Response
  fields([
    ['wTau', 'Dimensionless frequency', 'ωτ'],
    ['ar1', '1st-order magnitude', 'AR₁', 'dB'],
    ['ph1', '1st-order phase', 'φ₁', '°'],
    ['ar2u', '2nd-order (ζ=0.25)', 'AR₂u', 'dB'],
    ['ph2u', '2nd-order phase (ζ=0.25)', 'φ₂u', '°'],
    ['ar2d', '2nd-order (ζ=0.707)', 'AR₂d', 'dB'],
    ['phDelay', 'Dead time (θ=τ) phase', 'φθ', '°'],
  ])
  model(
    'bode',
    7,
    'Bode Frequency Response',
    'Amplitude ratio (dB) and phase lag (°) for 1st-order, 2nd-order and delay elements.',
    { wTau: geom(0.01, 100, 100) },
    [1],
    'ar1 ph1 ar2u ph2u ar2d phDelay',
    (w) => {
      const ar1 = -10 * log10(1 + w * w)
      const ph1 = (-atan(w) * 180) / PI
      const mag2 = (z) => -10 * log10((1 - w * w) ** 2 + (2 * z * w) ** 2)
      const ph2 = (z) => {
        let ang = (atan((2 * z * w) / (1 - w * w)) * 180) / PI
        if (w * w > 1) ang += 180
        return -ang
      }
      return [ar1, ph1, mag2(0.25), ph2(0.25), mag2(0.70710678), (-w * 180) / PI]
    },
    'seborg control',
    'Normalized unity-gain elements: 1/(τs+1), 1/(τ²s²+2ζτs+1), and exp(−τs). Corner frequency at ωτ = 1.',
    { logAxes: ['wTau'], compare: true },
  )

  // 41. Expanded Laplace Transform Pairs (12 -> 22 pairs)
  dataset(
    'laplace',
    7,
    'Laplace Transform Pairs',
    'Signal',
    [['lap', 'Laplace transform', 'F(s)']],
    [
      ['Impulse δ(t)', '1'],
      ['Unit step u(t)', '1/s'],
      ['Ramp t', '1/s²'],
      ['Power tⁿ', 'n! / sⁿ⁺¹'],
      ['Exponential exp(−at)', '1/(s + a)'],
      ['t exp(−at)', '1/(s + a)²'],
      ['tⁿ exp(−at)', 'n! / (s + a)ⁿ⁺¹'],
      ['1 − exp(−at)', 'a/[s(s + a)]'],
      ['(exp(−at) − exp(−bt))/(b − a)', '1/[(s + a)(s + b)]'],
      ['sin(ωt)', 'ω/(s² + ω²)'],
      ['cos(ωt)', 's/(s² + ω²)'],
      ['sinh(at)', 'a/(s² − a²)'],
      ['cosh(at)', 's/(s² − a²)'],
      ['exp(−at) sin(ωt)', 'ω/[(s + a)² + ω²]'],
      ['exp(−at) cos(ωt)', '(s + a)/[(s + a)² + ω²]'],
      ['Delayed impulse δ(t − θ)', 'exp(−θs)'],
      ['Delayed step u(t − θ)', 'exp(−θs)/s'],
      ['Delayed function f(t − θ)u(t − θ)', 'exp(−θs) F(s)'],
      ['1st-order step: 1 − exp(−t/τ)', '1/[s(τs + 1)]'],
      ['2nd-order step (ζ < 1)', '1/[s(τ²s² + 2ζτs + 1)]'],
      ['Derivative df/dt', 's F(s) − f(0⁻)'],
      ['Integral ∫₀ᵗ f(u) du', 'F(s)/s'],
    ],
    'laplace seborg',
    'Unilateral Laplace transforms for causal signals (t ≥ 0), nonnegative delay θ, and integer n ≥ 0.',
  )

  const hideTables = [
    'lowSteam',
    'midSteam',
    'highSteam',
    'powerSteam',
    'coldWater',
    'warmWater',
    'hotWater',
    'drying80',
    'drying101',
    'drying120',
    'order0',
    'order05',
    'order1',
    'order2',
    'order3',
  ]

  root.v3 = { defs, labels, refs, hideTables, logAxes }
  root.v3Supplements = supplements
})(globalThis)
