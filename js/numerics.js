/* Numerics.js: funciones matemáticas para el proyecto final.
   Todo se ejecuta en el navegador, sin servidor. */
const Numerics = (() => {
  const EPS = 1e-12;

  function cloneMatrix(A) { return A.map(row => row.slice()); }
  function zeros(n) { return Array.from({ length: n }, () => 0); }
  function dot(a, b) { return a.reduce((s, v, i) => s + v * b[i], 0); }
  function norm(v) { return Math.sqrt(dot(v, v)); }
  function subtract(a, b) { return a.map((v, i) => v - b[i]); }
  function add(a, b) { return a.map((v, i) => v + b[i]); }
  function scale(v, c) { return v.map(x => x * c); }
  function matVec(A, x) { return A.map(row => dot(row, x)); }
  function transpose(A) { return A[0].map((_, j) => A.map(row => row[j])); }
  function matMul(A, B) {
    const Bt = transpose(B);
    return A.map(row => Bt.map(col => dot(row, col)));
  }
  function matTVec(A, b) { return transpose(A).map(row => dot(row, b)); }

  function residual(A, x, b) { return norm(subtract(matVec(A, x), b)); }

  function jacobi(A, b, tol = 1e-6, maxIter = 100) {
    const n = b.length;
    let x = zeros(n);
    const rows = [];
    let error = Infinity;
    for (let k = 1; k <= maxIter; k++) {
      const xNew = zeros(n);
      for (let i = 0; i < n; i++) {
        let sum = 0;
        for (let j = 0; j < n; j++) if (j !== i) sum += A[i][j] * x[j];
        xNew[i] = (b[i] - sum) / A[i][i];
      }
      error = norm(subtract(xNew, x));
      rows.push({ k, values: xNew.slice(), error });
      x = xNew;
      if (error < tol) break;
    }
    return { x, iterations: rows.length, error: residual(A, x, b), rows };
  }

  function gaussSeidel(A, b, tol = 1e-6, maxIter = 100) {
    const n = b.length;
    let x = zeros(n);
    const rows = [];
    let error = Infinity;
    for (let k = 1; k <= maxIter; k++) {
      const old = x.slice();
      for (let i = 0; i < n; i++) {
        let sum = 0;
        for (let j = 0; j < n; j++) if (j !== i) sum += A[i][j] * x[j];
        x[i] = (b[i] - sum) / A[i][i];
      }
      error = norm(subtract(x, old));
      rows.push({ k, values: x.slice(), error });
      if (error < tol) break;
    }
    return { x, iterations: rows.length, error: residual(A, x, b), rows };
  }

  function sor(A, b, omega = 1.1, tol = 1e-6, maxIter = 100) {
    const n = b.length;
    let x = zeros(n);
    const rows = [];
    let error = Infinity;
    for (let k = 1; k <= maxIter; k++) {
      const old = x.slice();
      for (let i = 0; i < n; i++) {
        let sum = 0;
        for (let j = 0; j < n; j++) if (j !== i) sum += A[i][j] * x[j];
        const gs = (b[i] - sum) / A[i][i];
        x[i] = (1 - omega) * x[i] + omega * gs;
      }
      error = norm(subtract(x, old));
      rows.push({ k, values: x.slice(), error });
      if (error < tol) break;
    }
    return { x, iterations: rows.length, error: residual(A, x, b), rows };
  }

  function lu(A, b) {
    const n = A.length;
    const L = Array.from({ length: n }, () => zeros(n));
    const U = cloneMatrix(A);
    const P = Array.from({ length: n }, (_, i) => i);

    for (let i = 0; i < n; i++) L[i][i] = 1;

    for (let k = 0; k < n; k++) {
      let pivot = k;
      let max = Math.abs(U[k][k]);
      for (let i = k + 1; i < n; i++) {
        if (Math.abs(U[i][k]) > max) { max = Math.abs(U[i][k]); pivot = i; }
      }
      if (max < EPS) throw new Error('La matriz es singular o casi singular.');
      if (pivot !== k) {
        [U[k], U[pivot]] = [U[pivot], U[k]];
        [P[k], P[pivot]] = [P[pivot], P[k]];
        for (let j = 0; j < k; j++) [L[k][j], L[pivot][j]] = [L[pivot][j], L[k][j]];
      }
      for (let i = k + 1; i < n; i++) {
        const factor = U[i][k] / U[k][k];
        L[i][k] = factor;
        for (let j = k; j < n; j++) U[i][j] -= factor * U[k][j];
      }
    }

    const pb = P.map(idx => b[idx]);
    const y = zeros(n);
    for (let i = 0; i < n; i++) {
      let sum = 0;
      for (let j = 0; j < i; j++) sum += L[i][j] * y[j];
      y[i] = pb[i] - sum;
    }
    const x = zeros(n);
    for (let i = n - 1; i >= 0; i--) {
      let sum = 0;
      for (let j = i + 1; j < n; j++) sum += U[i][j] * x[j];
      x[i] = (y[i] - sum) / U[i][i];
    }
    return { x, iterations: n, error: residual(A, x, b), rows: [{ k: 1, values: x.slice(), error: residual(A, x, b) }], L, U };
  }

  function conjugateGradient(A, b, tol = 1e-6, maxIter = 100) {
    const n = b.length;
    let x = zeros(n);
    let r = subtract(b, matVec(A, x));
    let p = r.slice();
    let rsOld = dot(r, r);
    const rows = [];
    for (let k = 1; k <= maxIter; k++) {
      const Ap = matVec(A, p);
      const denom = dot(p, Ap);
      if (Math.abs(denom) < EPS) break;
      const alpha = rsOld / denom;
      x = add(x, scale(p, alpha));
      r = subtract(r, scale(Ap, alpha));
      const rsNew = dot(r, r);
      const error = Math.sqrt(rsNew);
      rows.push({ k, values: x.slice(), error });
      if (error < tol) break;
      p = add(r, scale(p, rsNew / rsOld));
      rsOld = rsNew;
    }
    return { x, iterations: rows.length, error: residual(A, x, b), rows };
  }

  function solveLinear(A, b, method, options = {}) {
    if (method === 'jacobi') return jacobi(A, b, options.tol, options.maxIter);
    if (method === 'gaussSeidel') return gaussSeidel(A, b, options.tol, options.maxIter);
    if (method === 'sor') return sor(A, b, options.omega, options.tol, options.maxIter);
    if (method === 'lu') return lu(A, b);
    if (method === 'cg') return conjugateGradient(A, b, options.tol, options.maxIter);
    throw new Error('Método lineal no reconocido.');
  }

  function odeSolve(f, y0, t0, tEnd, h, method) {
    let t = t0;
    let y = y0;
    const rows = [{ t, y, slope: f(t, y) }];
    while (t < tEnd - EPS) {
      const step = Math.min(h, tEnd - t);
      let yNext;
      if (method === 'euler') {
        yNext = y + step * f(t, y);
      } else if (method === 'heun') {
        const k1 = f(t, y);
        const predictor = y + step * k1;
        const k2 = f(t + step, predictor);
        yNext = y + (step / 2) * (k1 + k2);
      } else if (method === 'rk4') {
        const k1 = f(t, y);
        const k2 = f(t + step / 2, y + step * k1 / 2);
        const k3 = f(t + step / 2, y + step * k2 / 2);
        const k4 = f(t + step, y + step * k3);
        yNext = y + (step / 6) * (k1 + 2 * k2 + 2 * k3 + k4);
      } else {
        throw new Error('Método EDO no reconocido.');
      }
      t += step;
      y = Math.max(0, yNext);
      rows.push({ t, y, slope: f(t, y) });
      if (y <= 0) break;
    }
    return rows;
  }

  function parsePoints(text) {
    const points = text.trim().split(/\n+/).map((line, idx) => {
      const parts = line.split(/[;,\s]+/).filter(Boolean).map(Number);
      if (parts.length < 2 || parts.some(v => Number.isNaN(v))) {
        throw new Error(`Dato inválido en la línea ${idx + 1}. Usa formato: día,precio`);
      }
      return { x: parts[0], y: parts[1] };
    }).sort((a, b) => a.x - b.x);
    if (points.length < 2) throw new Error('Ingresa al menos dos puntos.');
    const unique = new Set(points.map(p => p.x));
    if (unique.size !== points.length) throw new Error('No repitas el mismo día en los datos.');
    return points;
  }

  function lagrange(points, x) {
    return points.reduce((sum, pi, i) => {
      let term = pi.y;
      for (let j = 0; j < points.length; j++) {
        if (j !== i) term *= (x - points[j].x) / (pi.x - points[j].x);
      }
      return sum + term;
    }, 0);
  }

  function dividedDifferences(points) {
    const n = points.length;
    const coef = points.map(p => p.y);
    for (let j = 1; j < n; j++) {
      for (let i = n - 1; i >= j; i--) {
        coef[i] = (coef[i] - coef[i - 1]) / (points[i].x - points[i - j].x);
      }
    }
    return coef;
  }

  function newtonInterp(points, x) {
    const coef = dividedDifferences(points);
    let result = coef[coef.length - 1];
    for (let i = coef.length - 2; i >= 0; i--) {
      result = result * (x - points[i].x) + coef[i];
    }
    return result;
  }

  function naturalSpline(points) {
    const n = points.length;
    const xs = points.map(p => p.x);
    const ys = points.map(p => p.y);
    const a = ys.slice();
    const b = zeros(n - 1);
    const d = zeros(n - 1);
    const h = Array.from({ length: n - 1 }, (_, i) => xs[i + 1] - xs[i]);
    const alpha = zeros(n);
    for (let i = 1; i < n - 1; i++) {
      alpha[i] = (3 / h[i]) * (a[i + 1] - a[i]) - (3 / h[i - 1]) * (a[i] - a[i - 1]);
    }
    const c = zeros(n);
    const l = zeros(n);
    const mu = zeros(n);
    const z = zeros(n);
    l[0] = 1;
    for (let i = 1; i < n - 1; i++) {
      l[i] = 2 * (xs[i + 1] - xs[i - 1]) - h[i - 1] * mu[i - 1];
      mu[i] = h[i] / l[i];
      z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i];
    }
    l[n - 1] = 1;
    for (let j = n - 2; j >= 0; j--) {
      c[j] = z[j] - mu[j] * c[j + 1];
      b[j] = (a[j + 1] - a[j]) / h[j] - (h[j] * (c[j + 1] + 2 * c[j])) / 3;
      d[j] = (c[j + 1] - c[j]) / (3 * h[j]);
    }
    function evalSpline(x) {
      let i = n - 2;
      if (x <= xs[0]) i = 0;
      else if (x >= xs[n - 1]) i = n - 2;
      else {
        for (let j = 0; j < n - 1; j++) {
          if (x >= xs[j] && x <= xs[j + 1]) { i = j; break; }
        }
      }
      const dx = x - xs[i];
      return a[i] + b[i] * dx + c[i] * dx * dx + d[i] * dx * dx * dx;
    }
    return { eval: evalSpline, coefficients: { a, b, c, d } };
  }

  function interpolate(points, x, method) {
    if (method === 'lagrange') return lagrange(points, x);
    if (method === 'newton') return newtonInterp(points, x);
    if (method === 'spline') return naturalSpline(points).eval(x);
    throw new Error('Método de interpolación no reconocido.');
  }

  function sampleInterpolation(points, method, samples = 120) {
    const minX = points[0].x;
    const maxX = points[points.length - 1].x;
    const xs = [];
    const ys = [];
    for (let i = 0; i < samples; i++) {
      const x = minX + (i * (maxX - minX)) / (samples - 1);
      xs.push(x);
      ys.push(interpolate(points, x, method));
    }
    return { xs, ys };
  }

  function integrateUniform(values, h, method) {
    const n = values.length - 1;
    if (n < 1) return 0;
    if (method === 'trapecio') {
      let sum = (values[0] + values[n]) / 2;
      for (let i = 1; i < n; i++) sum += values[i];
      return h * sum;
    }
    if (method === 'simpson13') {
      if (n % 2 !== 0) throw new Error('Simpson 1/3 requiere número par de intervalos.');
      let sum = values[0] + values[n];
      for (let i = 1; i < n; i++) sum += (i % 2 === 0 ? 2 : 4) * values[i];
      return (h / 3) * sum;
    }
    if (method === 'simpson38') {
      if (n % 3 !== 0) throw new Error('Simpson 3/8 requiere número de intervalos múltiplo de 3.');
      let sum = values[0] + values[n];
      for (let i = 1; i < n; i++) sum += (i % 3 === 0 ? 2 : 3) * values[i];
      return (3 * h / 8) * sum;
    }
    throw new Error('Método de integración no reconocido.');
  }

  function bisection(f, a, b, tol = 1e-6, maxIter = 60) {
    let fa = f(a), fb = f(b);
    if (fa * fb > 0) throw new Error('Bisección necesita que f(a) y f(b) tengan signos opuestos.');
    const rows = [];
    let c = a;
    for (let k = 1; k <= maxIter; k++) {
      c = (a + b) / 2;
      const fc = f(c);
      const error = Math.abs(b - a) / 2;
      rows.push({ k, x: c, fx: fc, error });
      if (Math.abs(fc) < tol || error < tol) break;
      if (fa * fc < 0) { b = c; fb = fc; }
      else { a = c; fa = fc; }
    }
    return { root: c, rows };
  }

  function numericalDerivative(f, x) {
    const h = 1e-5 * Math.max(1, Math.abs(x));
    return (f(x + h) - f(x - h)) / (2 * h);
  }

  function newtonRoot(f, x0, tol = 1e-6, maxIter = 60) {
    let x = x0;
    const rows = [];
    for (let k = 1; k <= maxIter; k++) {
      const fx = f(x);
      const dfx = numericalDerivative(f, x);
      if (Math.abs(dfx) < EPS) throw new Error('La derivada es demasiado pequeña para Newton-Raphson.');
      const xNext = x - fx / dfx;
      const error = Math.abs(xNext - x);
      rows.push({ k, x: xNext, fx: f(xNext), error });
      x = xNext;
      if (Math.abs(f(x)) < tol || error < tol) break;
    }
    return { root: x, rows };
  }

  function secantRoot(f, x0, x1, tol = 1e-6, maxIter = 60) {
    let a = x0, b = x1;
    const rows = [];
    for (let k = 1; k <= maxIter; k++) {
      const fa = f(a), fb = f(b);
      const denom = fb - fa;
      if (Math.abs(denom) < EPS) throw new Error('La secante tiene denominador casi cero.');
      const c = b - fb * (b - a) / denom;
      const error = Math.abs(c - b);
      rows.push({ k, x: c, fx: f(c), error });
      a = b;
      b = c;
      if (Math.abs(f(c)) < tol || error < tol) break;
    }
    return { root: b, rows };
  }

  function estimateOrder(rows) {
    if (rows.length < 4) return null;
    const e = rows.map(r => Math.abs(r.error)).filter(v => v > EPS && Number.isFinite(v));
    if (e.length < 3) return null;
    const n = e.length;
    const numerator = Math.log(e[n - 1] / e[n - 2]);
    const denominator = Math.log(e[n - 2] / e[n - 3]);
    const p = numerator / denominator;
    return Number.isFinite(p) ? p : null;
  }

  function rootSolve(f, method, opts) {
    if (method === 'biseccion') return bisection(f, opts.a, opts.b, opts.tol, opts.maxIter);
    if (method === 'newton') return newtonRoot(f, opts.x0, opts.tol, opts.maxIter);
    if (method === 'secante') return secantRoot(f, opts.x0, opts.x1, opts.tol, opts.maxIter);
    throw new Error('Método de raíz no reconocido.');
  }

  function fmt(value, digits = 3) {
    if (!Number.isFinite(value)) return '—';
    return Number(value).toLocaleString('es-BO', { maximumFractionDigits: digits, minimumFractionDigits: digits });
  }

  return {
    solveLinear, residual, matVec, parsePoints, interpolate, sampleInterpolation,
    integrateUniform, odeSolve, rootSolve, estimateOrder, fmt, naturalSpline
  };
})();
