;(function (root) {
  if (typeof module !== 'undefined') {
    require('./grids.js')
    if (require('fs').existsSync(require('path').join(__dirname, 'grids_v3.js'))) require('./grids_v3.js')
    require('./models.js')
    if (require('fs').existsSync(require('path').join(__dirname, 'v3.js'))) require('./v3.js')
  }
  function lookup(id, inputs) {
    const grid = root.grids[id]
    if (!grid || Object.keys(grid.axes).length !== Object.keys(inputs).length)
      throw new RangeError('Wrong inputs')
    if (grid.categories) {
      const k = Object.keys(grid.axes)[0],
        i = inputs[k]
      if (!Number.isInteger(i) || i < 0 || i >= grid.rows.length) throw Error('Choose a listed item')
      return {
        method: 'Exact match',
        points: [{ i, weight: 1, coords: inputs }],
        values: Object.fromEntries(grid.cols.map((c, j) => [c, grid.rows[i][j]])),
      }
    }
    let points = [{ i: 0, weight: 1, coords: {} }]
    for (const [key, axis] of Object.entries(grid.axes)) {
      const neighbors = bracket(axis, inputs[key], grid.logAxes?.includes(key))
      points = points.flatMap((p) =>
        neighbors.map(([i, weight]) => ({
          i: p.i * axis.length + i,
          weight: weight * p.weight,
          coords: { ...p.coords, [key]: axis[i] },
        })),
      )
    }
    if (grid.evaluate) {
      const numbers = grid.evaluate(inputs)
      if (numbers.every((v) => !Number.isFinite(v)))
        throw new RangeError('Outside the physical domain of this model.')
      const values = Object.fromEntries(
        grid.cols.map((k, i) => [k, Number.isFinite(numbers[i]) ? numbers[i] : null]),
      )
      return { method: 'Direct equation', values, points, direct: true }
    }
    return result(grid, points, inputs)
  }
  function bracket(axis, x, logarithmic) {
    if (!Number.isFinite(x) || x < axis[0] || x > axis.at(-1)) throw new RangeError('Outside table')
    const i = axis.findIndex((n) => n >= x)
    if (axis[i] === x) return [[i, 1]]
    const w = logarithmic
      ? Math.log(x / axis[i - 1]) / Math.log(axis[i] / axis[i - 1])
      : (x - axis[i - 1]) / (axis[i] - axis[i - 1])
    return [
      [i - 1, 1 - w],
      [i, w],
    ]
  }
  function result(grid, points, inputs = {}) {
    const values = Object.fromEntries(
      grid.cols.map((key, j) => [
        key,
        points.reduce((sum, p) => sum + p.weight * grid.rows[p.i][j], 0),
      ]),
    )
    if (grid.cols.includes('prig') && grid.cols.includes('sig') && Number.isFinite(inputs.T)) {
      values.prig = Math.exp(values.sig / 8.31446261815324)
      values.vrig = (inputs.T + 273.15) / 298.15 / values.prig
    }
    const method = { 1: 'Exact match', 2: 'Linear interpolation', 4: 'Bilinear interpolation' }[
      points.length
    ]
    const logAxes = (grid.logAxes || []).filter((k) => new Set(points.map((p) => p.coords[k])).size > 1)
    return { method: logAxes.length ? 'Log-axis interpolation' : method, values, points, logAxes }
  }
  const units = [
    { '°C': [1, 0], K: [1, -273.15], '°F': [5 / 9, -160 / 9] },
    {
      kPa: [1, 0],
      bar: [100, 0],
      MPa: [1000, 0],
      Pa: [0.001, 0],
      atm: [101.325, 0],
      psi: [6.894757293168, 0],
    },
    { '%': [1, 0], fraction: [100, 0] },
    { m: [1, 0], cm: [0.01, 0], mm: [0.001, 0], ft: [0.3048, 0], in: [0.0254, 0] },
    { 'mPa·s': [1, 0], cP: [1, 0], 'Pa·s': [1000, 0], 'lbm/(ft·s)': [1488.16394357, 0] },
    { 'kJ/kg': [1, 0], 'J/kg': [0.001, 0], 'Btu/lbm': [2.326, 0] },
    { 'W/(m²·K)': [1, 0], 'Btu/(h·ft²·°F)': [5.67826334, 0] },
    { 'W/(m·K)': [1, 0], 'Btu/(h·ft·°F)': [1.73073467, 0] },
    { 'm/s': [1, 0], 'ft/s': [0.3048, 0] },
  ]
  function convert(n, from, to) {
    const group = units.find((g) => Object.hasOwn(g, from) && Object.hasOwn(g, to))
    if (!Number.isFinite(n) || !group) throw new RangeError('Invalid unit conversion')
    const [a, b] = group[from],
      [c, d] = group[to]
    return Number(((n * a + b - d) / c).toPrecision(14))
  }
  // Search each continuous interval separately. Never interpolate a root across a phase jump.
  function inverse(id, axis, output, target, fixed) {
    const g = root.grids[id],
      samples = g.axes[axis]
    if (!samples || !g.cols.includes(output) || !Number.isFinite(target) || g.categories)
      throw Error('Choose a numeric axis and property.')
    function residual(x) {
      try {
        const y = lookup(id, { ...fixed, [axis]: x }).values[output]
        return y === null ? NaN : y - target
      } catch {
        return NaN
      }
    }
    const roots = []
    let a = samples[0],
      fa = residual(a)
    for (let i = 0; i < samples.length; i++) {
      const b = samples[i],
        fb = i ? residual(b) : fa
      if (i && fa === 0 && fb === 0)
        throw Error('Non-unique solution over an interval. Choose a different property.')
      if (fb === 0) roots.push(b)
      else if (fa * fb < 0) {
        let l = a,
          h = b
        for (let j = 0; j < 65; j++) {
          const mid = (l + h) / 2,
            v = residual(mid)
          if (!Number.isFinite(v)) break
          if (v * fa > 0) l = mid
          else h = mid
        }
        const x = (l + h) / 2
        if (absResidual(residual(x), target)) roots.push(x)
      }
      a = b
      fa = fb
    }
    return roots
  }
  function absResidual(delta, target) {
    return Math.abs(delta) <= 1e-8 * Math.max(Math.abs(target), 1e-9)
  }
  root.chem = { lookup, inverse, convert, units }
  if (typeof module !== 'undefined') module.exports = root.chem
})(globalThis)
