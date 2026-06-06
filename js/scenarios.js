
if (!window.Plotly) {
  window.Plotly = {
    newPlot: (id) => {
      const el = document.getElementById(id);
      if (el) el.innerHTML = '<div class="notice">No se pudo cargar Plotly desde CDN. Con conexión a internet aparecerán las gráficas interactivas 2D y 3D.</div>';
    }
  };
}

const $ = (id) => document.getElementById(id);
const val = (id) => Number($(id).value);
const textVal = (id) => $(id).value.trim();
const fmt = Numerics.fmt;

const plotLayoutBase = {
  paper_bgcolor: 'rgba(0,0,0,0)',
  plot_bgcolor: 'rgba(0,0,0,0)',
  font: { color: '#eef6ff', family: 'Inter, system-ui, sans-serif' },
  margin: { l: 50, r: 20, t: 30, b: 50 },
  xaxis: { gridcolor: 'rgba(255,255,255,.12)', zerolinecolor: 'rgba(255,255,255,.2)' },
  yaxis: { gridcolor: 'rgba(255,255,255,.12)', zerolinecolor: 'rgba(255,255,255,.2)' },
  legend: { orientation: 'h', y: 1.12 }
};
const plotConfig = { responsive: true, displaylogo: false, modeBarButtonsToRemove: ['lasso2d', 'select2d'] };

function methodLabel(method) {
  const labels = {
    jacobi: 'Jacobi', gaussSeidel: 'Gauss-Seidel', sor: 'SOR', lu: 'LU', cg: 'Gradiente Conjugado',
    euler: 'Euler', heun: 'Heun', rk4: 'Runge-Kutta 4',
    lagrange: 'Lagrange', newton: 'Newton-Raphson / Newton', spline: 'Splines cúbicos',
    trapecio: 'Trapecio', simpson13: 'Simpson 1/3', simpson38: 'Simpson 3/8',
    biseccion: 'Bisección', secante: 'Secante'
  };
  return labels[method] || method;
}

function setText(id, value) { $(id).textContent = value; }
function showError(containerId, error) {
  $(containerId).innerHTML = `<h3>⚠️ Revisa los datos</h3><p>${escapeHtml(error.message || error)}</p>`;
}
function escapeHtml(str) {
  return String(str).replace(/[&<>'"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', "'": '&#039;', '"': '&quot;' }[c]));
}
function badge(text, type) { return `<span class="badge ${type}">${text}</span>`; }
function renderTable(containerId, headers, rows) {
  const head = headers.map(h => `<th>${escapeHtml(h)}</th>`).join('');
  const body = rows.map(row => `<tr>${row.map(cell => `<td>${typeof cell === 'string' && cell.includes('badge') ? cell : escapeHtml(cell)}</td>`).join('')}</tr>`).join('');
  $(containerId).innerHTML = `<table class="data-table"><thead><tr>${head}</tr></thead><tbody>${body}</tbody></table>`;
}
function linspace(a, b, n) { return Array.from({ length: n }, (_, i) => a + (b - a) * i / (n - 1)); }

// -------------------------- Escenario A --------------------------
function buildTransportMatrix(openN, openC, openS) {
  return [
    [0.50 + 2.20 * openN, -0.26, -0.18],
    [-0.26, 0.50 + 2.40 * openC, -0.31],
    [-0.18, -0.31, 0.50 + 2.10 * openS]
  ];
}
function diagonalDominance(A) {
  return Math.min(...A.map((row, i) => Math.abs(row[i]) / row.reduce((s, v, j) => j === i ? s : s + Math.abs(v), 0)));
}
function runA() {
  try {
    const method = $('a-method').value;
    const b = [val('a-demand-n'), val('a-demand-c'), val('a-demand-s')];
    const opens = [val('a-open-n'), val('a-open-c'), val('a-open-s')];
    const A = buildTransportMatrix(opens[0], opens[1], opens[2]);
    const options = { tol: val('a-tol'), maxIter: val('a-maxiter'), omega: val('a-omega') };
    const solution = Numerics.solveLinear(A, b, method, options);
    const zones = ['Norte', 'Centro', 'Sur'];
    const x = solution.x.map(v => Math.max(0, v));
    const pressure = x.map((v, i) => v / b[i]);
    const affectedIdx = pressure.indexOf(Math.max(...pressure));
    const dom = diagonalDominance(A);
    const stableText = dom > 2 ? 'Alta' : dom > 1.25 ? 'Media' : 'Sensible';

    setText('a-most-affected', zones[affectedIdx]);
    setText('a-error', fmt(solution.error, 6));
    setText('a-iterations', solution.iterations);
    setText('a-stability', stableText);

    Plotly.newPlot('plotA', [
      { type: 'bar', x: zones, y: x, name: 'Envío calculado', hovertemplate: '%{x}: %{y:.2f}<extra></extra>' },
      { type: 'scatter', mode: 'lines+markers', x: zones, y: b, name: 'Demanda de referencia', hovertemplate: '%{x}: %{y:.2f}<extra></extra>' }
    ], {
      ...plotLayoutBase,
      yaxis: { ...plotLayoutBase.yaxis, title: 'Unidades logísticas' },
      xaxis: { ...plotLayoutBase.xaxis, title: 'Zona urbana' }
    }, plotConfig);

    const aperturaCentro = linspace(0.45, 1.15, 24);
    const demandaEscala = linspace(0.8, 1.25, 24);
    const z = demandaEscala.map(scale => aperturaCentro.map(ap => {
      const As = buildTransportMatrix(opens[0], ap, opens[2]);
      const bs = b.map(v => v * scale);
      try { return Numerics.solveLinear(As, bs, 'lu').x.reduce((s, v) => s + Math.max(0, v), 0); }
      catch { return NaN; }
    }));
    Plotly.newPlot('plotA3D', [{ type: 'surface', x: aperturaCentro, y: demandaEscala, z, colorscale: 'Viridis', showscale: false }], {
      ...plotLayoutBase,
      scene: {
        xaxis: { title: 'Apertura Centro' },
        yaxis: { title: 'Demanda ×' },
        zaxis: { title: 'Total enviado' },
        bgcolor: 'rgba(0,0,0,0)'
      },
      margin: { l: 0, r: 0, t: 15, b: 0 }
    }, plotConfig);

    const resultRows = zones.map((zName, i) => [zName, fmt(b[i], 2), fmt(opens[i], 2), fmt(x[i], 3), fmt(pressure[i], 4)]);
    const iterRows = solution.rows.slice(0, 12).map(r => [`Iter. ${r.k}`, fmt(r.values[0], 4), fmt(r.values[1], 4), fmt(r.values[2], 4), fmt(r.error, 6)]);
    renderTable('tableA', ['Detalle', 'Norte', 'Centro', 'Sur', 'Indicador'], [
      ['Demanda', fmt(b[0], 2), fmt(b[1], 2), fmt(b[2], 2), 'b'],
      ['Apertura', fmt(opens[0], 2), fmt(opens[1], 2), fmt(opens[2], 2), '0=bloqueada · 1=normal'],
      ['Solución x', fmt(x[0], 4), fmt(x[1], 4), fmt(x[2], 4), methodLabel(method)],
      ['Dominancia diagonal', fmt(dom, 3), '', '', stableText],
      ...iterRows
    ]);

    $('interpA').innerHTML = `<h3>Interpretación del Escenario A</h3><p>Con el método <strong>${methodLabel(method)}</strong>, la zona <strong>${zones[affectedIdx]}</strong> muestra la mayor presión relativa de abastecimiento. La dominancia diagonal del sistema es <strong>${fmt(dom, 2)}</strong>, por lo que la estabilidad se clasifica como <strong>${stableText}</strong>. En la gráfica 3D, la superficie sube cuando aumenta la demanda o cuando baja la apertura de la ruta central: eso significa que el sistema necesita más esfuerzo logístico para cubrir la misma necesidad.</p>`;
  } catch (error) { showError('interpA', error); }
}

// -------------------------- Escenario B --------------------------
function runB() {
  try {
    const method = $('b-method').value;
    const r0 = val('b-r0');
    const inflow = val('b-inflow');
    const consumption = val('b-consumption');
    const growth = val('b-growth') / 100;
    const days = val('b-days');
    const critical = val('b-critical');
    const f = (t, R) => inflow - consumption * (1 + growth * t);
    const rows = Numerics.odeSolve(f, r0, 0, days, 1, method);
    const criticalRow = rows.find(r => r.y <= critical);
    const finalReserve = rows[rows.length - 1].y;
    const risk = criticalRow ? (criticalRow.t <= days / 2 ? 'Alto' : 'Medio') : 'Bajo';

    setText('b-critical-day', criticalRow ? `Día ${fmt(criticalRow.t, 1)}` : 'No llega');
    setText('b-final', `${fmt(finalReserve, 2)} u.`);
    setText('b-method-used', methodLabel(method));
    setText('b-risk', risk);

    Plotly.newPlot('plotB', [
      { type: 'scatter', mode: 'lines+markers', x: rows.map(r => r.t), y: rows.map(r => r.y), name: 'Reserva', fill: 'tozeroy', hovertemplate: 'Día %{x}: %{y:.2f}<extra></extra>' },
      { type: 'scatter', mode: 'lines', x: [0, days], y: [critical, critical], name: 'Nivel crítico', line: { dash: 'dash' } }
    ], {
      ...plotLayoutBase,
      xaxis: { ...plotLayoutBase.xaxis, title: 'Días' },
      yaxis: { ...plotLayoutBase.yaxis, title: 'Reserva disponible' }
    }, plotConfig);

    const dayAxis = linspace(0, days, Math.min(31, days + 1));
    const growthAxis = linspace(Math.max(0, growth * 0.25), growth * 2.1 + 0.005, 24);
    const z = growthAxis.map(g => dayAxis.map(d => {
      const rr = Numerics.odeSolve((t, R) => inflow - consumption * (1 + g * t), r0, 0, d, 1, 'rk4');
      return rr[rr.length - 1].y;
    }));
    Plotly.newPlot('plotB3D', [{ type: 'surface', x: dayAxis, y: growthAxis.map(g => g * 100), z, colorscale: 'Cividis', showscale: false }], {
      ...plotLayoutBase,
      scene: {
        xaxis: { title: 'Día' },
        yaxis: { title: 'Aumento %/día' },
        zaxis: { title: 'Reserva' },
        bgcolor: 'rgba(0,0,0,0)'
      },
      margin: { l: 0, r: 0, t: 15, b: 0 }
    }, plotConfig);

    renderTable('tableB', ['Día', 'Reserva', 'Variación R\'(t)', 'Estado'], rows.map(r => {
      const state = r.y <= critical ? badge('Crítico', 'danger') : r.y <= critical * 1.5 ? badge('Alerta', 'warn') : badge('Normal', 'good');
      return [fmt(r.t, 0), fmt(r.y, 3), fmt(r.slope, 3), state];
    }));

    $('interpB').innerHTML = `<h3>Interpretación del Escenario B</h3><p>Con <strong>${methodLabel(method)}</strong>, la reserva final es <strong>${fmt(finalReserve, 2)}</strong>. ${criticalRow ? `El nivel crítico se cruza cerca del <strong>día ${fmt(criticalRow.t, 1)}</strong>, lo que exige reabastecimiento antes de ese punto.` : 'La reserva no cae por debajo del nivel crítico dentro del horizonte simulado.'} La superficie 3D muestra que pequeños aumentos en la demanda diaria aceleran el vaciado: una pendiente descendente fuerte indica mayor vulnerabilidad del sistema.</p>`;
  } catch (error) { showError('interpB', error); }
}

// -------------------------- Escenario C --------------------------
function runC() {
  try {
    const method = $('c-method').value;
    const points = Numerics.parsePoints($('c-data').value);
    const q = val('c-query');
    const product = textVal('c-product') || 'Producto';
    const price = Numerics.interpolate(points, q, method);
    const sample = Numerics.sampleInterpolation(points, method, 140);
    const increase = ((points[points.length - 1].y - points[0].y) / points[0].y) * 100;
    const avgGap = (points[points.length - 1].x - points[0].x) / (points.length - 1);
    const reliability = avgGap <= 5 ? 'Alta' : avgGap <= 8 ? 'Media' : 'Baja';

    setText('c-price', `${fmt(price, 2)} Bs`);
    setText('c-increase', `${fmt(increase, 2)} %`);
    setText('c-method-used', methodLabel(method));
    setText('c-reliability', reliability);

    Plotly.newPlot('plotC', [
      { type: 'scatter', mode: 'markers', x: points.map(p => p.x), y: points.map(p => p.y), name: 'Datos reales/supuestos', marker: { size: 9 } },
      { type: 'scatter', mode: 'lines', x: sample.xs, y: sample.ys, name: `Curva ${methodLabel(method)}` },
      { type: 'scatter', mode: 'markers', x: [q], y: [price], name: 'Día estimado', marker: { size: 13, symbol: 'diamond' } }
    ], {
      ...plotLayoutBase,
      xaxis: { ...plotLayoutBase.xaxis, title: 'Día' },
      yaxis: { ...plotLayoutBase.yaxis, title: `Precio de ${product} (Bs)` }
    }, plotConfig);

    const products = [product, 'Carne', 'Arroz'];
    const z = products.map((_, pi) => sample.xs.map((x, i) => {
      const base = sample.ys[i];
      if (pi === 0) return base;
      if (pi === 1) return base * 1.65 + 4 * Math.sin(x / 8);
      return base * 0.72 + 1.2 * Math.cos(x / 6);
    }));
    Plotly.newPlot('plotC3D', [{ type: 'surface', x: sample.xs, y: [0, 1, 2], z, colorscale: 'Viridis', showscale: false }], {
      ...plotLayoutBase,
      scene: {
        xaxis: { title: 'Día' },
        yaxis: { title: 'Producto', tickvals: [0, 1, 2], ticktext: products },
        zaxis: { title: 'Precio Bs' },
        bgcolor: 'rgba(0,0,0,0)'
      },
      margin: { l: 0, r: 0, t: 15, b: 0 }
    }, plotConfig);

    const estimateDays = linspace(points[0].x, points[points.length - 1].x, 7);
    renderTable('tableC', ['Tipo', 'Día', 'Precio Bs', 'Comentario'], [
      ...points.map(p => ['Dato ingresado', fmt(p.x, 1), fmt(p.y, 2), 'Punto base']),
      ...estimateDays.map(d => ['Estimación', fmt(d, 1), fmt(Numerics.interpolate(points, d, method), 2), methodLabel(method)]),
      ['Consulta puntual', fmt(q, 1), fmt(price, 2), 'Valor solicitado']
    ]);

    $('interpC').innerHTML = `<h3>Interpretación del Escenario C</h3><p>El precio estimado de <strong>${escapeHtml(product)}</strong> en el día <strong>${fmt(q, 1)}</strong> es <strong>${fmt(price, 2)} Bs</strong>. El incremento entre el primer y último dato es <strong>${fmt(increase, 2)}%</strong>. La confiabilidad se clasifica como <strong>${reliability}</strong> porque la separación promedio entre mediciones es de ${fmt(avgGap, 2)} días. En 3D se observa cómo una misma presión de mercado puede afectar productos con distinta intensidad.</p>`;
  } catch (error) { showError('interpC', error); }
}

// -------------------------- Escenario D --------------------------
function integrateScenario(points, qty, method, intervals = 30) {
  const a = points[0].x;
  const b = points[points.length - 1].x;
  let n = intervals;
  if (method === 'simpson13' && n % 2 !== 0) n += 1;
  if (method === 'simpson38' && n % 3 !== 0) n += 3 - (n % 3);
  const h = (b - a) / n;
  const values = Array.from({ length: n + 1 }, (_, i) => Numerics.interpolate(points, a + i * h, 'spline') * qty);
  return { cost: Numerics.integrateUniform(values, h, method), n, h, values, a, b };
}
function runD() {
  try {
    const method = $('d-method').value;
    const points = Numerics.parsePoints($('d-data').value);
    const qty = val('d-qty');
    const base = val('d-base');
    const income = val('d-income');
    const selected = integrateScenario(points, qty, method);
    const duration = selected.b - selected.a;
    const baseline = base * qty * duration;
    const loss = selected.cost - baseline;
    const share = (selected.cost / income) * 100;
    const allMethods = ['trapecio', 'simpson13', 'simpson38'].map(m => ({ method: m, ...integrateScenario(points, qty, m) }));

    setText('d-cost', `${fmt(selected.cost, 2)} Bs`);
    setText('d-baseline', `${fmt(baseline, 2)} Bs`);
    setText('d-loss', `${fmt(loss, 2)} Bs`);
    setText('d-income-share', `${fmt(share, 2)} %`);

    const dailyX = linspace(selected.a, selected.b, 80);
    const dailyCost = dailyX.map(d => Numerics.interpolate(points, d, 'spline') * qty);
    Plotly.newPlot('plotD', [
      { type: 'scatter', mode: 'lines', x: dailyX, y: dailyCost, name: 'Costo diario', fill: 'tozeroy' },
      { type: 'scatter', mode: 'lines', x: [selected.a, selected.b], y: [base * qty, base * qty], name: 'Costo estable', line: { dash: 'dash' } }
    ], {
      ...plotLayoutBase,
      xaxis: { ...plotLayoutBase.xaxis, title: 'Día' },
      yaxis: { ...plotLayoutBase.yaxis, title: 'Bs por día' }
    }, plotConfig);

    const qtyAxis = linspace(Math.max(0.5, qty * 0.35), qty * 2.1, 18);
    const dayAxis = linspace(selected.a, selected.b, 24);
    const z = qtyAxis.map(q => dayAxis.map(day => {
      const partialPoints = points.filter(p => p.x <= day);
      if (partialPoints.length < 2) return 0;
      const tempPoints = partialPoints.concat([{ x: day, y: Numerics.interpolate(points, day, 'spline') }]).sort((a, b) => a.x - b.x);
      return integrateScenario(tempPoints, q, 'trapecio', 20).cost;
    }));
    Plotly.newPlot('plotD3D', [{ type: 'surface', x: dayAxis, y: qtyAxis, z, colorscale: 'Cividis', showscale: false }], {
      ...plotLayoutBase,
      scene: {
        xaxis: { title: 'Día' },
        yaxis: { title: 'Cantidad diaria' },
        zaxis: { title: 'Gasto acumulado' },
        bgcolor: 'rgba(0,0,0,0)'
      },
      margin: { l: 0, r: 0, t: 15, b: 0 }
    }, plotConfig);

    renderTable('tableD', ['Método', 'Intervalos usados', 'Gasto Bs', 'Diferencia vs base', 'Lectura'], allMethods.map(m => {
      const diff = m.cost - baseline;
      const status = diff > baseline * 0.25 ? badge('Impacto alto', 'danger') : diff > baseline * 0.1 ? badge('Impacto medio', 'warn') : badge('Impacto bajo', 'good');
      return [methodLabel(m.method), m.n, fmt(m.cost, 3), fmt(diff, 3), status];
    }));

    $('interpD').innerHTML = `<h3>Interpretación del Escenario D</h3><p>Usando <strong>${methodLabel(method)}</strong>, el gasto acumulado estimado es <strong>${fmt(selected.cost, 2)} Bs</strong>. Si el precio se mantenía en <strong>${fmt(base, 2)} Bs</strong>, el gasto aproximado habría sido <strong>${fmt(baseline, 2)} Bs</strong>. La diferencia, <strong>${fmt(loss, 2)} Bs</strong>, representa pérdida de poder adquisitivo atribuida al aumento de precios dentro del modelo. La superficie 3D muestra que el gasto se acelera cuando sube la cantidad diaria o se prolonga el período de precios altos.</p>`;
  } catch (error) { showError('interpD', error); }
}

// -------------------------- Escenario E --------------------------
const rootProblems = {
  costo: {
    label: 'Día donde el gasto supera el ingreso',
    defaults: { a: 1, b: 30, x0: 22, x1: 26 },
    f: (x) => 40 * x + 0.95 * x * x - 1200,
    description: 'f(t)=40t+0.95t²−1200. La raíz indica el día en que el gasto acumulado iguala un presupuesto de 1200 Bs.'
  },
  reposicion: {
    label: 'Tasa de reposición crítica',
    defaults: { a: 40, b: 130, x0: 85, x1: 105 },
    f: (x) => x - 72 * (1 + 0.03 * 10),
    description: 'f(r)=r−72(1+0.03·10). La raíz es la entrada diaria necesaria para equilibrar consumo al día 10.'
  },
  opinion: {
    label: 'Umbral de opinión/descontento',
    defaults: { a: 0.05, b: 0.45, x0: 0.18, x1: 0.33 },
    f: (x) => 4 * x * (1 - x) - 0.75,
    description: 'f(s)=4s(1−s)−0.75. La raíz representa un umbral donde el crecimiento social cambia de régimen.'
  }
};
function applyRootDefaults() {
  const d = rootProblems[$('e-problem').value].defaults;
  $('e-a').value = d.a;
  $('e-b').value = d.b;
  $('e-x0').value = d.x0;
  $('e-x1').value = d.x1;
}
function runE() {
  try {
    const problem = rootProblems[$('e-problem').value];
    const method = $('e-method').value;
    const opts = { a: val('e-a'), b: val('e-b'), x0: val('e-x0'), x1: val('e-x1'), tol: val('e-tol'), maxIter: val('e-maxiter') };
    const result = Numerics.rootSolve(problem.f, method, opts);
    const root = result.root;
    const froot = problem.f(root);
    const order = Numerics.estimateOrder(result.rows);

    setText('e-root', fmt(root, 6));
    setText('e-froot', fmt(froot, 8));
    setText('e-iterations', result.rows.length);
    setText('e-order', order ? fmt(order, 3) : 'No estimable');

    const minX = Math.min(opts.a, opts.b, opts.x0, opts.x1, root);
    const maxX = Math.max(opts.a, opts.b, opts.x0, opts.x1, root);
    const xs = linspace(minX, maxX, 160);
    const ys = xs.map(x => problem.f(x));
    Plotly.newPlot('plotE', [
      { type: 'scatter', mode: 'lines', x: xs, y: ys, name: 'f(x)' },
      { type: 'scatter', mode: 'lines', x: [minX, maxX], y: [0, 0], name: 'Eje cero', line: { dash: 'dash' } },
      { type: 'scatter', mode: 'markers', x: [root], y: [froot], name: 'Raíz', marker: { size: 13, symbol: 'diamond' } }
    ], {
      ...plotLayoutBase,
      xaxis: { ...plotLayoutBase.xaxis, title: 'Variable x' },
      yaxis: { ...plotLayoutBase.yaxis, title: 'f(x)' }
    }, plotConfig);

    const xAxis = linspace(minX, maxX, 36);
    const pAxis = linspace(0.75, 1.25, 24);
    const z = pAxis.map(p => xAxis.map(x => {
      if ($('e-problem').value === 'costo') return 40 * x + 0.95 * x * x - 1200 * p;
      if ($('e-problem').value === 'reposicion') return x - 72 * p * (1 + 0.03 * 10);
      return 4 * p * x * (1 - x) - 0.75;
    }));
    Plotly.newPlot('plotE3D', [{ type: 'surface', x: xAxis, y: pAxis, z, colorscale: 'Viridis', showscale: false }], {
      ...plotLayoutBase,
      scene: {
        xaxis: { title: 'x' },
        yaxis: { title: 'Factor sensibilidad' },
        zaxis: { title: 'f(x,p)' },
        bgcolor: 'rgba(0,0,0,0)'
      },
      margin: { l: 0, r: 0, t: 15, b: 0 }
    }, plotConfig);

    renderTable('tableE', ['Iteración', 'x aproximado', 'f(x)', 'Error', 'Lectura'], result.rows.map(r => [
      r.k, fmt(r.x, 8), fmt(r.fx, 8), fmt(r.error, 8), Math.abs(r.fx) < opts.tol ? badge('Converge', 'good') : badge('Ajustando', 'warn')
    ]));

    $('interpE').innerHTML = `<h3>Interpretación del Escenario E</h3><p>Para el problema <strong>${escapeHtml(problem.label)}</strong>, el método <strong>${methodLabel(method)}</strong> encontró la raíz <strong>${fmt(root, 6)}</strong>. En términos prácticos, ese valor marca el punto crítico donde la función cambia de signo. ${escapeHtml(problem.description)} La superficie 3D permite observar cómo el umbral se desplaza cuando cambia un factor de sensibilidad del modelo.</p>`;
  } catch (error) { showError('interpE', error); }
}

// -------------------------- Inicialización --------------------------
function init() {
  $('menuToggle').addEventListener('click', () => $('navLinks').classList.toggle('open'));
  document.querySelectorAll('.nav-links a').forEach(a => a.addEventListener('click', () => $('navLinks').classList.remove('open')));
  $('runA').addEventListener('click', runA);
  $('runB').addEventListener('click', runB);
  $('runC').addEventListener('click', runC);
  $('runD').addEventListener('click', runD);
  $('runE').addEventListener('click', runE);
  $('e-problem').addEventListener('change', () => { applyRootDefaults(); runE(); });
  runA();
  runB();
  runC();
  runD();
  applyRootDefaults();
  runE();
}

window.redrawAllNumerics = () => { runA(); runB(); runC(); runD(); runE(); };

document.addEventListener('DOMContentLoaded', init);
