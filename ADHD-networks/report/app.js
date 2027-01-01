/* Report logic: charts, brain maps and an in-browser copy of the simulator's fixed-point solver (model.py). */
(function () {
  'use strict';
  const D = JSON.parse(document.getElementById('data').textContent);
  const N = 128, NAMES = D.regions.names, NET = D.regions.net, KIND = D.regions.kind;
  const NET7 = D.net7;
  const NETLABEL = {Vis: 'Visual', SomMot: 'Somatomotor', DorsAttn: 'Dorsal attention', SalVentAttn: 'Salience / ventral attention',
    Limbic: 'Limbic', Cont: 'Frontoparietal control', Default: 'Default mode', Subcortex: 'Deep structures', Cerebellum: 'Cerebellum'};
  const TASKLABEL = {stopsignal: 'Stop signal (go trials)', taskswitch: 'Task switching (all trials)', bart: 'Balloon risk task (pumps)',
    scap: 'Spatial working memory (all trials)', pamret: 'Paired-associate retrieval (all trials)'};
  const TASKSHORT = {stopsignal: 'Stop signal', taskswitch: 'Task switching', bart: 'Balloon risk', scap: 'Working memory', pamret: 'Memory retrieval'};
  const METHOD = {
    timed: ['Simulator with event timing and BOLD', 'Balloon model followed by regression'],
    simulator: ['Simulator (fixed point)', 'Population dynamics on the connectome, with inhibition, deep loops and gain'],
    sim_excitatory_only: ['Simulator, no long-range inhibition', 'No feedforward inhibition and no default-network suppression; local inhibition and the deep loop stay'],
    sim_no_dmn_suppression: ['Simulator, no default-network suppression', 'Targeted suppression switched off'],
    sim_no_subcortex: ['Simulator, cortex only', 'Deep structures and cerebellum both disconnected'],
    group_mean: ['Average of other tasks', 'Uses no information about the new task'],
    structural: ['Structural spread', 'Seed values diffused along the model wiring, no dynamics'],
    distance: ['Distance from seeds', 'Smoothness control'],
    actflow_seeds: ['Activity flow, seeds only', 'Resting connectivity times seed activity'],
    actflow_full: ['Activity flow, whole map (reference)', 'Sees the measured activity of every other region'],
    ceiling: ['Split-half agreement (reference)', 'Training half of the same task against the test half']};
  const PARAM = {g: 'Global gain', g_str: 'Striatal gain', kappa: 'Default-network suppression', lam_thal: 'Reticular gating',
    w_cs: 'Cortico-striatal coupling', G: 'Cortico-cortical coupling'};
  const $ = (s, el) => (el || document).querySelector(s);
  const $$ = (s, el) => Array.from((el || document).querySelectorAll(s));
  const pf = p => (p === null || p === undefined || !isFinite(p)) ? 'n/a' : p < 0.001 ? '< 0.001' : p.toFixed(3);
  const fmt = (x, k) => (x === null || x === undefined || !isFinite(x)) ? 'n/a' : Number(x).toFixed(k === undefined ? 2 : k);
  const esc = s => String(s).replace(/[&<>"]/g, c => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;'}[c]));
  const short = n => n.replace('7Networks_', '').replace(/_/g, ' ');

  /* ---------- colours from the theme ---------- */
  const probe = document.createElement('canvas'); probe.width = probe.height = 1;
  const pctx = probe.getContext('2d', {willReadFrequently: true});
  function rgbOf(token) {
    const v = getComputedStyle(document.documentElement).getPropertyValue(token).trim() || '#888';
    pctx.clearRect(0, 0, 1, 1); pctx.fillStyle = '#000'; pctx.fillStyle = v; pctx.fillRect(0, 0, 1, 1);
    const d = pctx.getImageData(0, 0, 1, 1).data; return [d[0], d[1], d[2]];
  }
  const str = c => 'rgb(' + c.map(Math.round).join(',') + ')';
  const mix = (a, b, t) => a.map((x, i) => x * t + b[i] * (1 - t));
  function theme() {
    const fg = rgbOf('--foreground'), bg = rgbOf('--background');
    return {neg: str(rgbOf('--chart-1')), pos: str(rgbOf('--chart-5')), zero: str(mix(fg, bg, 0.24)), nodata: str(mix(fg, bg, 0.10)),
      wall: str(mix(fg, bg, 0.13)), text: str(fg), outline: str(fg)};
  }
  function netPalette() {
    const fg = rgbOf('--foreground'), bg = rgbOf('--background');
    const p = ['--chart-4', '--chart-1', '--chart-6', '--chart-5', '--muted-foreground', '--chart-3', '--chart-2'].map(t => str(rgbOf(t)));
    p.push(str(mix(fg, bg, 0.16)));            // index 7: deep structures
    return p;
  }
  const netIndex = NET.map((n, i) => { const k = NET7.indexOf(n); return k >= 0 ? k : 7; });

  /* ---------- brain maps ---------- */
  const redraws = [];
  function brain(canvas, getValues, getOpts) {
    const draw = () => {
      const o = Object.assign({colors: theme()}, getOpts ? getOpts() : {});
      return window.drawBrain(canvas, getValues(), o);
    };
    redraws.push(draw); return draw;
  }
  function pctl(v, q) { const a = v.filter(x => x !== null && isFinite(x)).map(Math.abs).sort((x, y) => x - y); return a.length ? a[Math.min(a.length - 1, Math.floor(q * a.length))] : 1; }

  /* ---------- small SVG helpers ---------- */
  const SVG = 'http://www.w3.org/2000/svg';
  function svg(tag, attrs, parent, text) {
    const e = document.createElementNS(SVG, tag);
    for (const k in attrs) e.setAttribute(k, attrs[k]);
    if (text !== undefined) e.textContent = text;
    if (parent) parent.appendChild(e); return e;
  }
  function barChart(el, rows, opt) {
    opt = opt || {};
    const W = Math.max(250, el.clientWidth || 700), stacked = W < 660;
    const labelW = stacked ? 10 : 278, rowH = stacked ? 46 : 30, top = 22;
    const H = top + rows.length * rowH + 6, x0 = labelW, x1 = W - 58;
    const lo = opt.min !== undefined ? opt.min : Math.min(0, ...rows.map(r => r.lo !== undefined ? r.lo : r.value));
    const hi = opt.max !== undefined ? opt.max : Math.max(...rows.map(r => r.hi !== undefined ? r.hi : r.value)) * 1.05;
    const X = v => x0 + (v - lo) / (hi - lo) * (x1 - x0);
    el.innerHTML = '';
    const s = svg('svg', {viewBox: `0 0 ${W} ${H}`, width: '100%', height: H, role: 'img', 'aria-label': opt.label || 'bar chart'}, el);
    const ticks = opt.ticks || [0, 0.25, 0.5, 0.75, 1].filter(t => t >= lo && t <= hi);
    ticks.forEach(t => {
      svg('line', {x1: X(t), x2: X(t), y1: top - 4, y2: H - 6, stroke: 'var(--border)'}, s);
      svg('text', {x: X(t), y: 12, 'text-anchor': 'middle', 'font-size': 11, fill: 'var(--muted-foreground)'}, s, t);
    });
    rows.forEach((r, i) => {
      const y = top + i * rowH + (stacked ? 16 : 0);
      svg('text', {x: stacked ? x0 : labelW - 8, y: stacked ? y - 1 : y + 18, 'text-anchor': stacked ? 'start' : 'end', 'font-size': stacked ? 11.5 : 12.5, fill: r.muted ? 'var(--muted-foreground)' : 'var(--foreground)',
        'font-weight': r.bold ? 600 : 400}, s, r.label);
      const a = X(Math.min(0, r.value) < lo ? lo : Math.min(0, r.value)), b = X(Math.max(0, r.value));
      svg('rect', {x: Math.min(a, b), y: y + 6, width: Math.max(1, Math.abs(b - a)), height: 17, rx: 3, fill: r.color || 'var(--chart-1)',
        opacity: r.muted ? 0.45 : 1}, s);
      if (r.lo !== undefined) {
        svg('line', {x1: X(r.lo), x2: X(r.hi), y1: y + 15, y2: y + 15, stroke: 'var(--foreground)', 'stroke-width': 1.5}, s);
        [r.lo, r.hi].forEach(v => svg('line', {x1: X(v), x2: X(v), y1: y + 15 - 4, y2: y + 15 + 4, stroke: 'var(--foreground)', 'stroke-width': 1.5}, s));
      }
      svg('text', {x: Math.max(X(r.hi !== undefined ? r.hi : r.value), X(0)) + 6, y: y + 18, 'font-size': 12, fill: 'var(--foreground)'}, s, fmt(r.value, opt.digits === undefined ? 2 : opt.digits));
    });
  }
  function scatter(el, x, y, col, opt) {
    const W = Math.max(280, el.clientWidth || 340), H = 260, m = {l: 44, r: 10, t: 10, b: 36};
    const ok = x.map((v, i) => v !== null && y[i] !== null && isFinite(v) && isFinite(y[i]));
    const xs = x.filter((v, i) => ok[i]), ys = y.filter((v, i) => ok[i]);
    const ext = a => { const lo = Math.min(...a), hi = Math.max(...a), p = (hi - lo) * 0.06 || 1; return [lo - p, hi + p]; };
    const [xa, xb] = ext(xs), [ya, yb] = ext(ys);
    const X = v => m.l + (v - xa) / (xb - xa) * (W - m.l - m.r), Y = v => H - m.b - (v - ya) / (yb - ya) * (H - m.t - m.b);
    el.innerHTML = '';
    const s = svg('svg', {viewBox: `0 0 ${W} ${H}`, width: '100%', height: H, role: 'img', 'aria-label': opt.label}, el);
    svg('rect', {x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b, fill: 'none', stroke: 'var(--border)'}, s);
    if (ya < 0 && yb > 0) svg('line', {x1: m.l, x2: W - m.r, y1: Y(0), y2: Y(0), stroke: 'var(--border)'}, s);
    if (xa < 0 && xb > 0) svg('line', {x1: X(0), x2: X(0), y1: m.t, y2: H - m.b, stroke: 'var(--border)'}, s);
    x.forEach((v, i) => { if (ok[i]) { const c = svg('circle', {cx: X(v), cy: Y(y[i]), r: 3.2, fill: col[i], opacity: 0.85}, s); svg('title', {}, c, short(NAMES[opt.idx ? opt.idx[i] : i])); } });
    svg('text', {x: (W + m.l) / 2, y: H - 8, 'text-anchor': 'middle', 'font-size': 11.5, fill: 'var(--muted-foreground)'}, s, opt.xlabel);
    svg('text', {x: 12, y: (H - m.b) / 2, 'text-anchor': 'middle', 'font-size': 11.5, fill: 'var(--muted-foreground)', transform: `rotate(-90 12 ${(H - m.b) / 2})`}, s, opt.ylabel);
    [[xa, xb, X, true], [ya, yb, Y, false]].forEach(([a, b, F, isx]) => {
      [a + (b - a) * 0.08, b - (b - a) * 0.08].forEach(v => {
        const lab = Math.abs(v) >= 10 ? v.toFixed(0) : Math.abs(v) >= 1 ? v.toFixed(1) : v.toPrecision(1);
        if (isx) svg('text', {x: F(v), y: H - m.b + 13, 'text-anchor': 'middle', 'font-size': 10.5, fill: 'var(--muted-foreground)'}, s, lab);
        else svg('text', {x: m.l - 5, y: F(v) + 4, 'text-anchor': 'end', 'font-size': 10.5, fill: 'var(--muted-foreground)'}, s, lab);
      });
    });
  }
  function lines(el, t, series, opt) {
    const W = Math.max(300, el.clientWidth || 700), H = opt.height || 170, m = {l: 46, r: 10, t: 10, b: 28};
    const all = [].concat(...series.map(s => s.y));
    let ya = Math.min(0, ...all), yb = Math.max(...all); const pad = (yb - ya) * 0.08; ya -= pad; yb += pad;
    const X = v => m.l + (v - t[0]) / (t[t.length - 1] - t[0]) * (W - m.l - m.r), Y = v => H - m.b - (v - ya) / (yb - ya) * (H - m.t - m.b);
    el.innerHTML = '';
    const s = svg('svg', {viewBox: `0 0 ${W} ${H}`, width: '100%', height: H, role: 'img', 'aria-label': opt.label}, el);
    (opt.bands || []).forEach(([a, b]) => svg('rect', {x: X(a), y: m.t, width: Math.max(1, X(b) - X(a)), height: H - m.t - m.b, fill: 'var(--foreground)', opacity: 0.07}, s));
    svg('line', {x1: m.l, x2: W - m.r, y1: Y(0), y2: Y(0), stroke: 'var(--border)'}, s);
    series.forEach(q => svg('path', {d: q.y.map((v, i) => (i ? 'L' : 'M') + X(t[i]).toFixed(1) + ' ' + Y(v).toFixed(1)).join(''), fill: 'none', stroke: q.color, 'stroke-width': 1.6}, s));
    for (let v = 0; v <= t[t.length - 1]; v += 60) svg('text', {x: X(v), y: H - 10, 'text-anchor': 'middle', 'font-size': 10.5, fill: 'var(--muted-foreground)'}, s, v + ' s');
    [ya + pad, yb - pad].forEach(v => svg('text', {x: m.l - 5, y: Y(v) + 4, 'text-anchor': 'end', 'font-size': 10.5, fill: 'var(--muted-foreground)'}, s, Math.abs(v) < 0.005 ? '0' : v.toFixed(2)));
    svg('text', {x: 11, y: (H - m.b) / 2 + m.t, 'text-anchor': 'middle', 'font-size': 11, fill: 'var(--muted-foreground)', transform: `rotate(-90 11 ${(H - m.b) / 2 + m.t})`}, s, opt.ylabel);
  }
  function legend(el, items) { el.innerHTML = items.map(([c, l]) => `<span class="key"><i style="background:${c}"></i>${esc(l)}</span>`).join(''); }

  /* ---------- the simulator, as in model.py ---------- */
  const MP = D.model.params;
  const BLK = {}; for (const k in D.model.blocks) BLK[k] = D.model.blocks[k];
  const restE = Float64Array.from(D.model.rest_E), restI = Float64Array.from(D.model.rest_I);
  const bE = Float64Array.from(D.model.bE), bI = Float64Array.from(D.model.bI);
  const Sg = x => 1 / (1 + Math.exp(-Math.max(-60, Math.min(60, x))));
  function couplings(p) {
    const exc = [], inh = [], dd = [];
    const add = (list, blk, w) => { if (w) for (const [i, j, v] of BLK[blk]) list.push(i, j, v * w); };
    add(exc, 'ee_ctx', p.G); add(exc, 'ee_thal', p.w_sub); add(exc, 'ee_cs', p.w_sub * p.w_cs); add(exc, 'ee_other', p.w_sub); add(exc, 'cb', p.w_cb);
    add(inh, 'inh', p.w_sub); add(dd, 'D', p.kappa);
    const lam = new Float64Array(N).fill(p.lam), gain = new Float64Array(N).fill(p.g);
    for (let i = 0; i < N; i++) { if (KIND[i] === 'thalamus' && p.lam_thal >= 0) lam[i] = p.lam_thal; if (KIND[i] === 'striatum') gain[i] *= p.g_str; }
    return {exc, inh, dd, lam, gain};
  }
  function accum(list, E, out) { out.fill(0); for (let k = 0; k < list.length; k += 3) out[list[k]] += list[k + 2] * E[list[k + 1]]; }
  function fixedPoint(c, p, u) {
    const E = Float64Array.from(restE), I = Float64Array.from(restI);
    const ex = new Float64Array(N), ih = new Float64Array(N), ds = new Float64Array(N);
    const dt = 0.01, tol = 1e-6; let ok = false;
    for (let k = 0; k < 800; k++) {
      accum(c.exc, E, ex); accum(c.inh, E, ih); accum(c.dd, E, ds);
      let worst = 0;
      for (let i = 0; i < N; i++) {
        const xE = p.wEE * E[i] - p.wEI * I[i] + ex[i] - ih[i] + u[i] + bE[i];
        const xI = p.wIE * E[i] - p.wII * I[i] + c.lam[i] * ex[i] + ds[i] + bI[i];
        const dE = (-E[i] + Sg(c.gain[i] * xE)) / p.tauE, dI = (-I[i] + Sg(c.gain[i] * xI)) / p.tauI;
        worst = Math.max(worst, Math.abs(dE) * p.tauE, Math.abs(dI) * p.tauI);
        ex[i] = dE; ih[i] = dI;                       // reuse buffers for the derivatives
      }
      for (let i = 0; i < N; i++) { E[i] += dt * ex[i]; I[i] += dt * ih[i]; }
      if (k % 25 === 24 && worst < tol) { ok = true; break; }
    }
    return {E, ok};
  }
  function steadyMap(p, seed) {
    const c = couplings(p), zero = new Float64Array(N), u = Float64Array.from(seed, v => p.A * (v || 0));
    const a = fixedPoint(c, p, zero), b = fixedPoint(c, p, u);
    return {map: Array.from(b.E, (v, i) => v - a.E[i]), rest: a.E, ok: a.ok && b.ok};
  }
  const maxdiff = (a, b) => Math.max(...a.map((v, i) => Math.abs(v - b[i])));

  /* ---------- sections ---------- */
  function figNetworks() {
    const c = $('#net-brain'); if (!c) return;
    brain(c, () => netIndex, () => ({mode: 'categorical', palette: netPalette()}))();
    const pal = netPalette();
    legend($('#net-legend'), NET7.map((n, i) => [pal[i], NETLABEL[n] + ' (' + NET.filter((x, j) => x === n && j < 100).length + ')']).concat([[pal[7], 'Deep structures (14)']]));
  }

  function figSeries() {
    const s = D.series; if (!s || !$('#series-neural')) return;
    const bands = []; let start = null;
    s.box.forEach((b, i) => { if (b && start === null) start = s.t[i]; if (!b && start !== null) { bands.push([start, s.t[i]]); start = null; } });
    const cols = ['var(--chart-5)', 'var(--chart-1)', 'var(--chart-3)'];
    lines($('#series-neural'), s.t, s.E.map((y, i) => ({y, color: cols[i]})), {bands, ylabel: 'activity change', label: 'simulated neural activity'});
    lines($('#series-bold'), s.t, s.bold.map((y, i) => ({y, color: cols[i]})), {bands, ylabel: 'BOLD, %', label: 'simulated BOLD signal'});
    legend($('#series-legend'), s.regions.map((n, i) => [cols[i], short(n) + [' (driven)', ' (default network, not driven)', ' (thalamus, not driven)'][i]]).concat([['color-mix(in srgb, var(--foreground) 12%, transparent)', 'trial on']]));
  }

  function figScores() {
    const P = D.prediction, el = $('#scores'); if (!el) return;
    const order = ['ceiling', 'actflow_full', 'group_mean', 'simulator', 'sim_excitatory_only', 'sim_no_dmn_suppression', 'sim_no_subcortex', 'structural', 'actflow_seeds', 'distance'];
    const col = m => m === 'simulator' ? 'var(--primary)' : m.startsWith('sim_') ? 'var(--chart-2)' : (m === 'ceiling' || m === 'actflow_full') ? 'var(--muted-foreground)' : 'var(--chart-3)';
    const draw = () => barChart(el, order.filter(m => m in P.mean_r).map(m => ({label: METHOD[m][0], value: P.mean_r[m], lo: P.bootstrap[m].mean_r_ci[0], hi: P.bootstrap[m].mean_r_ci[1],
      color: col(m), muted: m === 'ceiling' || m === 'actflow_full', bold: m === 'simulator'})), {min: 0, max: 1, label: 'mean correlation with held-out maps by method'});
    draw(); redraws.push(draw);
    legend($('#scores-legend'), [['var(--primary)', 'Simulator'], ['var(--chart-2)', 'Simulator with a part removed'], ['var(--chart-3)', 'Baselines with the same input'], ['var(--muted-foreground)', 'References that see more']]);
    // table of differences
    const rows = order.filter(m => m !== 'simulator' && m in P.mean_r).map(m => {
      const b = P.bootstrap[m], ex = b.diff_ci[0] > 0 ? 'higher' : b.diff_ci[1] < 0 ? 'lower' : 'tied';
      const pt = P.tasks.map(t => { const v = b.per_task_diff ? b.per_task_diff[t] : NaN; return `<td class="num">${v >= 0 ? '+' : ''}${fmt(v)}</td>`; }).join('');
      return `<tr><td>${METHOD[m][0]}</td><td class="num">${fmt(P.mean_r[m])}</td><td class="num"><b>${b.simulator_minus_this >= 0 ? '+' : ''}${fmt(b.simulator_minus_this)}</b></td><td class="num">${fmt(b.diff_ci[0])} to ${fmt(b.diff_ci[1])}</td><td>${ex}</td>${pt}</tr>`;
    });
    $('#diff-table').innerHTML = '<table><thead><tr><th>Compared with</th><th class="num">Its score</th><th class="num">Simulator minus it</th><th class="num">95% interval</th><th>Simulator is</th>' +
      P.tasks.map(t => `<th class="num">${TASKSHORT[t]}</th>`).join('') + '</tr></thead><tbody>' + rows.join('') + '</tbody></table>';
    // per task
    const tasks = P.tasks, show = ['simulator', 'group_mean', 'structural', 'actflow_seeds', 'distance', 'actflow_full', 'ceiling'];
    const hd = {actflow_full: 'Activity flow, whole map', ceiling: 'Split-half agreement'};
    const cell = (t, m) => { const s = P.per_task[t][m]; return `<td class="num">${fmt(s.r)}${s.p_spatial < 0.05 ? '<sup title="above the spatial null, p below 0.05">*</sup>' : ''}</td>`; };
    $('#task-table').innerHTML = '<table><thead><tr><th>Held-out task</th><th class="num">Test n</th>' + show.map(m => `<th class="num">${hd[m] || METHOD[m][0]}</th>`).join('') +
      '</tr></thead><tbody>' + tasks.map(t => `<tr><td>${TASKSHORT[t]}</td><td class="num">${P.n_test[t]}</td>` + show.map(m => cell(t, m)).join('') + '</tr>').join('') + '</tbody></table>';
    const pr = ['simulator', 'structural', 'actflow_seeds', 'distance'];
    const passes = m => tasks.filter(t => P.per_task[t][m].partial_p_spatial < 0.05).length;
    const meanp = m => tasks.reduce((a, t) => a + P.per_task[t][m].partial_r, 0) / tasks.length;
    if ($('#partial-table')) $('#partial-table').innerHTML = '<table><thead><tr><th>Held-out task</th>' + pr.map(m => `<th class="num">${METHOD[m][0]}</th>`).join('') + '</tr></thead><tbody>' +
      tasks.map(t => `<tr><td>${TASKSHORT[t]}</td>` + pr.map(m => { const s = P.per_task[t][m]; return `<td class="num">${fmt(s.partial_r)} <span class="muted">(p ${pf(s.partial_p_spatial)})</span></td>`; }).join('') + '</tr>').join('') + '</tbody></table>';
    if ($('#partial-text')) $('#partial-text').textContent = `Tasks above the spatial null out of ${tasks.length}: simulator ${passes('simulator')}, structural spread ${passes('structural')}, seed-only activity flow ${passes('actflow_seeds')}, distance ${passes('distance')}. Mean correlation: ${fmt(meanp('simulator'))}, ${fmt(meanp('structural'))}, ${fmt(meanp('actflow_seeds'))}, ${fmt(meanp('distance'))}.`;
    if ($('#partial-verdict')) $('#partial-verdict').textContent = `The written rule needed the simulator to be above the spatial null in at least four tasks. It is in ${passes('simulator')} of ${tasks.length}. The distance baseline, which knows only where the seeds are, is in ${passes('distance')} and structural spread in ${passes('structural')}.`;
    const sp = P.other_splits || [];
    if (sp.length && $('#split-table')) {
      const ms = ['simulator', 'group_mean', 'structural', 'sim_excitatory_only', 'sim_no_dmn_suppression', 'sim_no_subcortex', 'actflow_seeds', 'distance'].filter(m => m in sp[0]);
      const stat = m => { const a = sp.map(s => s[m]); return [Math.min(...a), a.reduce((x, y) => x + y, 0) / a.length, Math.max(...a)]; };
      const ahead = m => sp.filter(s => s.simulator > s[m]).length;
      $('#split-table').innerHTML = '<table><thead><tr><th>Method</th><th class="num">Lowest</th><th class="num">Mean</th><th class="num">Highest</th><th class="num">Simulator ahead in</th></tr></thead><tbody>' +
        ms.map(m => { const [a, b, c] = stat(m); return `<tr><td>${METHOD[m][0]}</td><td class="num">${fmt(a)}</td><td class="num">${fmt(b)}</td><td class="num">${fmt(c)}</td><td class="num">${m === 'simulator' ? '' : ahead(m) + ' of ' + sp.length}</td></tr>`; }).join('') + '</tbody></table>';
      const el2 = $('#sp-text'); if (el2) el2.textContent = `Across ${sp.length} other random splits it averaged ${fmt(stat('simulator')[1])} against ${fmt(stat('group_mean')[1])} for the average of other tasks, and was ahead in ${ahead('group_mean')}.`;
      const el3 = $('#sp-text-struct'); if (el3) el3.textContent = `Across ${sp.length} other splits the margin over structural spread averaged ${fmt(stat('simulator')[1] - stat('structural')[1])} (ahead in ${ahead('structural')}).`;
      const el4 = $('#sp-text-abl'); if (el4 && 'sim_excitatory_only' in sp[0]) el4.textContent = `Across ${sp.length} other splits the full simulator was ahead of the version without long-range inhibition in ${ahead('sim_excitatory_only')}, of the version without default-network suppression in ${ahead('sim_no_dmn_suppression')}, and of the cortex-only version in ${ahead('sim_no_subcortex')} (mean margins ${fmt(stat('simulator')[1] - stat('sim_excitatory_only')[1])}, ${fmt(stat('simulator')[1] - stat('sim_no_dmn_suppression')[1])} and ${fmt(stat('simulator')[1] - stat('sim_no_subcortex')[1])}).`;
    }
    const sk = P.sensitivity_k || {};
    if ($('#k-table')) {
      const ms = ['simulator', 'group_mean', 'structural', 'actflow_seeds', 'distance'];
      const rowsK = [['5 driven regions', sk.k5], ['10 driven regions (primary)', P.mean_r], ['20 driven regions', sk.k20], ['10, chosen from all 128 regions (original rule)', sk.seeds_from_all_128_regions]].filter(r => r[1]);
      $('#k-table').innerHTML = '<table><thead><tr><th>Setting</th>' + ms.map(m => `<th class="num">${METHOD[m][0]}</th>`).join('') + '</tr></thead><tbody>' +
        rowsK.map(([l, o]) => `<tr><td>${l}</td>` + ms.map(m => `<td class="num">${fmt(o[m])}</td>`).join('') + '</tr>').join('') + '</tbody></table>';
    }
  }

  function figCompare() {
    const selT = $('#cmp-task'), selM = $('#cmp-method'); if (!selT) return;
    const P = D.prediction;
    selT.innerHTML = P.tasks.map(t => `<option value="${t}">${TASKLABEL[t]}</option>`).join('');
    const timed = P.tasks.every(t => D.full_pipeline[t].scores);
    if (timed) for (const t of P.tasks) D.maps[t].timed = D.full_pipeline[t].map;
    selM.innerHTML = ['simulator', 'timed', 'group_mean', 'structural', 'actflow_seeds', 'distance', 'actflow_full', 'sim_excitatory_only', 'sim_no_dmn_suppression', 'sim_no_subcortex'].filter(m => m in P.mean_r || (m === 'timed' && timed))
      .map(m => `<option value="${m}">${METHOD[m][0]}</option>`).join('');
    const cm = $('#cmp-measured'), cp = $('#cmp-predicted');
    const seedsOf = t => D.maps[t].seed.map((v, i) => v > 0 ? i : -1).filter(i => i >= 0);
    const pal = netPalette();
    const memory = D.maps.scap, timedMemory = D.full_pipeline.scap.map;
    brain($('#intro-measured'), () => memory.test, () => ({highlight: seedsOf('scap'), vmax: pctl(memory.test, 0.98)}))();
    brain($('#intro-predicted'), () => timedMemory, () => ({highlight: seedsOf('scap'), vmax: pctl(timedMemory.filter((_, i) => !memory.seed[i]), 0.98)}))();
    const dm = brain(cm, () => D.maps[selT.value].test, () => ({highlight: seedsOf(selT.value), vmax: pctl(D.maps[selT.value].test, 0.98)}));
    const dp = brain(cp, () => D.maps[selT.value][selM.value], () => ({highlight: seedsOf(selT.value), vmax: pctl(D.maps[selT.value][selM.value].filter((v, i) => D.maps[selT.value].seed[i] === 0), 0.98)}));
    const upd = () => {
      dm(); dp();
      const t = selT.value, m = selM.value, s = m === 'timed' ? D.full_pipeline[t].scores : P.per_task[t][m], seed = D.maps[t].seed;
      const idx = []; for (let i = 0; i < 114; i++) if (seed[i] === 0 && D.maps[t][m][i] !== null && D.maps[t].test[i] !== null) idx.push(i);
      scatter($('#cmp-scatter'), idx.map(i => D.maps[t][m][i]), idx.map(i => D.maps[t].test[i]), idx.map(i => pal[netIndex[i]]),
        {xlabel: m === 'timed' ? 'predicted BOLD coefficient' : 'predicted (model units)', ylabel: 'measured t, test half', label: 'predicted against measured, one dot per region', idx});
      $('#cmp-caption').innerHTML = `<b>${METHOD[m][0]}</b> on <b>${TASKSHORT[t]}</b>: r = ${fmt(s.r)} over ${s.n_regions} regions that were not driven (spatial-null p ${pf(s.p_spatial).replace(/^(\d)/, '= $1')}). ` +
        (s.partial_r !== undefined ? `After removing the average of other tasks: r = ${fmt(s.partial_r)} (p ${pf(s.partial_p_spatial).replace(/^(\d)/, '= $1')}). ` : '') +
        `Default-network regions: predicted mean ${s.dmn_mean_pred < 0 ? 'below' : 'above'} baseline, measured mean t = ${fmt(s.dmn_mean_target, 1)}. ` +
        `Driven regions: ${seedsOf(t).map(i => short(NAMES[i])).join(', ')}.`;
    };
    selT.onchange = selM.onchange = upd; upd(); redraws.push(upd);
  }

  function figFull() {
    const el = $('#full-table'); if (!el) return;
    const F = D.full_pipeline;
    el.innerHTML = '<table><thead><tr><th>Held-out task</th><th class="num">Events</th><th class="num">Scans</th><th class="num">Full pipeline vs fixed point</th><th class="num">Score, full pipeline</th><th class="num">Score, fixed point</th></tr></thead><tbody>' +
      Object.keys(F).map(t => `<tr><td>${TASKSHORT[t]}</td><td class="num">${F[t].n_events}</td><td class="num">${F[t].n_scans}</td><td class="num">${fmt(F[t].r_full_vs_steady, 3)}</td><td class="num">${fmt(F[t].r_full)}</td><td class="num">${fmt(F[t].r_steady)}</td></tr>`).join('') + '</tbody></table>';
  }

  function interactive() {
    const cv = $('#sim-brain'); if (!cv) return;
    const seed = new Array(N).fill(0);
    let p = Object.assign({}, MP), showDiff = false, lastBase = null;
    const sliders = [
      ['g', 'Global gain (noradrenaline)', 0.7, 1.3, v => v, 1],
      ['g_str', 'Striatal gain (dopamine)', 0.5, 1.5, v => v, 1],
      ['kappa', 'Default-network suppression', 0, 2, v => v * MP.kappa, 1],
      ['lam_thal', 'Reticular gating of thalamus', 0, 2, v => v * MP.lam, 1],
      ['w_cs', 'Cortico-striatal coupling', 0, 2, v => v, 1],
      ['G', 'Cortico-cortical coupling', 0.5, 1.2, v => v * MP.G, 1]];
    $('#sim-sliders').innerHTML = sliders.map(([k, l, a, b]) => `<label><span>${l}</span><input type="range" data-k="${k}" min="${a}" max="${b}" step="0.01" value="1"><output>1.00 x</output></label>`).join('');
    const presets = Object.keys(D.control_seeds).map(t => [TASKSHORT[t], D.control_seeds[t]]).concat(
      ['Vis', 'SomMot', 'DorsAttn', 'SalVentAttn', 'Cont', 'Default'].map(n => [NETLABEL[n].split(' /')[0] + ' network', NET.map((x, i) => (x === n && i < 100) ? 1 : 0)]));
    $('#sim-presets').innerHTML = presets.map((q, i) => `<button type="button" data-i="${i}">${q[0]}</button>`).join('') + '<button type="button" data-i="-1">Clear</button>';
    let current = null;
    const compute = () => {
      const r = steadyMap(p, seed);
      const changed = sliders.some(([k]) => Math.abs(+$(`#sim-sliders input[data-k="${k}"]`).value - 1) > 1e-9);
      lastBase = changed ? steadyMap(MP, seed).map : null;
      const any = seed.some(v => v > 0);
      const vals = showDiff ? r.map.map((v, i) => v - (lastBase || r.map)[i]) : r.map;
      current = vals;
      const hl = seed.map((v, i) => v > 0 ? i : -1).filter(i => i >= 0);
      const vm = pctl(vals.filter((v, i) => seed[i] === 0), 0.98) || 1e-6;
      window.drawBrain(cv, any ? vals : new Array(N).fill(0), {colors: theme(), highlight: hl, vmax: vm});
      const groups = NET7.map(n => [NETLABEL[n].split(' /')[0], i => NET[i] === n && i < 100]).concat([['Striatum', i => KIND[i] === 'striatum'], ['Pallidum', i => KIND[i] === 'pallidum'],
        ['Thalamus', i => KIND[i] === 'thalamus'], ['Amygdala, hippocampus', i => KIND[i] === 'amygdala' || KIND[i] === 'hippocampus'], ['Cerebellum', i => KIND[i] === 'cerebellum']]);
      const rows = groups.map(([l, f]) => { const ix = []; for (let i = 0; i < N; i++) if (f(i) && seed[i] === 0) ix.push(i); const v = ix.length ? ix.reduce((a, i) => a + vals[i], 0) / ix.length : 0;
        return {label: l, value: v, color: v >= 0 ? 'var(--chart-5)' : 'var(--chart-1)'}; });
      const mx = Math.max(1e-6, ...rows.map(r => Math.abs(r.value)));
      barChart($('#sim-bars'), rows, {min: -mx * 1.15, max: mx * 1.15, ticks: [0], digits: 4, label: 'mean predicted change by network, driven regions left out'});
      $('#sim-status').innerHTML = !any ? 'Click regions on the map, or pick a preset, to drive them.' :
        `${hl.length} driven region${hl.length > 1 ? 's' : ''}` + (r.ok ? '' : ' · <span class="warn">the network did not settle at these settings (runaway or oscillation)</span>') +
        (showDiff && !lastBase ? ' · move a slider to see a change from the control settings' : '') +
        `<br><span class="muted">${hl.slice(0, 14).map(i => short(NAMES[i])).join(', ')}${hl.length > 14 ? ', and more' : ''}</span>`;
    };
    $('#sim-sliders').addEventListener('input', e => {
      const k = e.target.dataset.k, s = sliders.find(q => q[0] === k), v = +e.target.value;
      p[k] = s[4](v); if (k === 'lam_thal' && Math.abs(v - 1) < 1e-9) p[k] = MP.lam_thal;
      e.target.nextElementSibling.textContent = v.toFixed(2) + ' x'; compute();
    });
    $('#sim-presets').addEventListener('click', e => {
      const i = e.target.dataset.i; if (i === undefined) return;
      seed.fill(0); if (+i >= 0) presets[+i][1].forEach((v, j) => { seed[j] = v || 0; }); compute();
    });
    $('#sim-reset').onclick = () => { p = Object.assign({}, MP); $$('#sim-sliders input').forEach(x => { x.value = 1; x.nextElementSibling.textContent = '1.00 x'; }); compute(); };
    $('#sim-diff').onchange = e => { showDiff = e.target.checked; compute(); };
    cv.addEventListener('click', e => { const i = window.pickRegion(cv, e); if (i >= 0) { seed[i] = seed[i] > 0 ? 0 : 1; compute(); } });
    cv.addEventListener('mousemove', e => { const i = window.pickRegion(cv, e); cv.title = i >= 0 ? short(NAMES[i]) + (current ? ': ' + current[i].toFixed(4) : '') : ''; });
    D.control_seeds[Object.keys(D.control_seeds)[0]].forEach((v, j) => { seed[j] = v || 0; });
    // self-check against the Python code
    const a = steadyMap(MP, D.check.seed).map, b = steadyMap(Object.assign({}, MP, {g: 1.2, kappa: MP.kappa * 0.7}), D.check.seed).map;
    const d1 = maxdiff(a, D.check.expected), d2 = maxdiff(b, D.check.expected_changed);
    const good = d1 < 1e-4 && d2 < 1e-4;
    $('#sim-check').innerHTML = (good ? '<span class="ok">Check passed.</span> ' : '<span class="warn">Check failed.</span> ') +
      `This page's copy of the simulator reproduces the Python code on two test cases (largest difference ${Math.max(d1, d2).toExponential(1)} in activity units).`;
    window.__simcheck = {d1, d2, good};
    compute(); redraws.push(compute);
  }

  function figAdhd() {
    const A = D.adhd; if (!A || !$('#adhd-diff-table')) return;
    const labs = [['all_participants', 'Everyone'], ['after_exclusions', 'After exclusions']];
    $('#adhd-diff-table').innerHTML = '<table><thead><tr><th>Task</th><th>Sample</th><th class="num">ADHD n</th><th class="num">Control n</th><th class="num">Largest |t|</th><th class="num">Permutation p</th><th class="num">Split-half r</th><th class="num">Permutation p</th></tr></thead><tbody>' +
      A.all_participants.tasks.map(t => labs.map(([k, l]) => { const d = A[k].difference[t]; if (!d) return ''; return `<tr><td>${TASKSHORT[t]}</td><td>${l}</td><td class="num">${d.n_adhd}</td><td class="num">${d.n_control}</td><td class="num">${fmt(d.max_abs_t)}</td><td class="num">${pf(d.p_max)}</td><td class="num">${fmt(d.split_half_r)}</td><td class="num">${pf(d.split_half_p)}</td></tr>`; }).join('')).join('') + '</tbody></table>';
    const ptab = k => '<table><thead><tr><th>Parameter changed</th>' + A[k].tasks.map(t => `<th class="num">${TASKSHORT[t]}</th>`).join('') + '<th class="num">Mean</th><th class="num">p of mean</th><th class="num">Tasks above null</th><th>Verdict</th></tr></thead><tbody>' +
      Object.keys(A[k].parameters).map(n => { const v = A[k].parameters[n];
        return `<tr><td>${PARAM[n]}</td>` + A[k].tasks.map(t => { const q = v.per_task[t]; return `<td class="num">${fmt(q.held_out_r)}${q.held_out_r > q.null_95 ? '<sup>*</sup>' : ''} <span class="muted">${q.step_chosen > 0 ? '+' : ''}${Math.round(q.step_chosen * 100)}%</span></td>`; }).join('') +
          `<td class="num">${fmt(v.mean_held_out_r)}</td><td class="num">${pf(v.mean_held_out_p)}</td><td class="num">${v.tasks_above_null} of ${A[k].tasks.length}</td><td>${v.supported ? '<span class="ok">supported</span>' : 'not supported'}</td></tr>`; }).join('') + '</tbody></table>';
    $('#adhd-param-table').innerHTML = ptab('all_participants');
    $('#adhd-param-table-ex').innerHTML = ptab('after_exclusions');
    if ($('#adhd-param-table-psc') && A.percent_signal_change) $('#adhd-param-table-psc').innerHTML = ptab('percent_signal_change');
    const selT = $('#adhd-task'), selP = $('#adhd-param');
    selT.innerHTML = A.all_participants.tasks.map(t => `<option value="${t}">${TASKLABEL[t]}</option>`).join('');
    selP.innerHTML = Object.keys(PARAM).map(n => `<option value="${n}">${PARAM[n]}</option>`).join('');
    const M0 = () => D.adhd_maps.all_participants[selT.value];
    const d1 = brain($('#adhd-measured'), () => M0().welch, () => ({vmax: 3.5}));
    const d2 = brain($('#adhd-model'), () => M0()[selP.value], () => ({vmax: pctl(M0()[selP.value], 0.98) || 1e-6}));
    const upd = () => { d1(); d2(); const q = A.all_participants.parameters[selP.value].per_task[selT.value];
      $('#adhd-caption').innerHTML = `Left: measured ADHD minus control, Welch t per region (colour range fixed at ±3.5). Right: what the simulator predicts when <b>${PARAM[selP.value].toLowerCase()}</b> is changed by ${q.step_chosen > 0 ? '+' : ''}${Math.round(q.step_chosen * 100)}%, the change chosen on the other tasks. Correlation between the two on this task: ${fmt(q.held_out_r)}; 95th percentile with diagnosis labels shuffled: ${fmt(q.null_95)}.`; };
    selT.onchange = selP.onchange = upd; upd(); redraws.push(upd);
    const ex = A.exclusion_rules;
    if ($('#adhd-stars')) {
      const ks = ['all_participants', 'after_exclusions', 'percent_signal_change'];
      const cnt = k => { let n = 0, st = 0; Object.values(A[k].parameters).forEach(v => Object.values(v.per_task).forEach(d => { n++; if (d.held_out_r > d.null_95) st++; })); return [st, n]; };
      const c = ks.map(cnt);
      $('#adhd-stars').textContent = `The tables hold ${c[0][1]}, ${c[1][1]} and ${c[2][1]} tests, so one or two stars each are expected by chance. They have ${c[0][0]}, ${c[1][0]} and ${c[2][0]}. The tests are not independent: several parameters scale the same map up or down, and no parameter has more than ${Math.max(...ks.map(k => Math.max(...Object.values(A[k].parameters).map(v => v.tasks_above_null))))} star.`;
      const ps = ['all_participants', 'after_exclusions'].flatMap(k => Object.values(A[k].difference).map(d => d.split_half_p));
      const lo = ps.filter(x => x < 0.05).length;
      if ($('#adhd-split-count')) $('#adhd-split-count').textContent = `${ps.length} such tests are shown; ${lo === 0 ? 'none is' : lo + (lo === 1 ? ' is' : ' are')} below 0.05 (smallest ${pf(Math.min(...ps))}).`;
    }
    if ($('#adhd-hint')) {
      const pv = (k, n) => pf(A[k].parameters[n].mean_held_out_p);
      const one = n => ['all_participants', 'after_exclusions', 'percent_signal_change'].every(k => A[k].parameters[n].tasks_above_null <= 1);
      $('#adhd-hint').textContent = `Their uncorrected p-values are ${pv('all_participants', 'g')} and ${pv('all_participants', 'G')} for everyone, ` +
        `${pv('after_exclusions', 'g')} and ${pv('after_exclusions', 'G')} after exclusions, and ${pv('percent_signal_change', 'g')} and ${pv('percent_signal_change', 'G')} in percent signal change, where only three tasks are available. ` +
        `Stronger reticular gating is at ${pv('all_participants', 'lam_thal')} in raw units and ${pv('percent_signal_change', 'lam_thal')} in percent signal change.` +
        (one('g') && one('G') ? '' : ' (The next sentence no longer holds for this run: see the tables above.)');
    }
    if ($('#adhd-excl')) {
      const ts = A.all_participants.tasks, u = ex.head_motion_unknown || {};
      $('#adhd-excl').textContent = 'Participants flagged: ' + ts.map(t => `${TASKSHORT[t].toLowerCase()} ${ex.n_excluded_by_task[t]}`).join(', ') +
        '. Head-motion values are missing for part of the sample (controls / ADHD with a map but no value: ' + ts.map(t => u[t] ? `${TASKSHORT[t].toLowerCase()} ${u[t].CONTROL} / ${u[t].ADHD}` : '').filter(Boolean).join(', ') +
        '), and those participants were kept. ' + ((ex.tasks_without_response_rule || []).length ? 'The missed-response rule could not be applied to ' + ex.tasks_without_response_rule.map(t => TASKSHORT[t].toLowerCase()).join(' and ') + ', whose event files do not record misses in a comparable way.' : '');
    }
  }

  function figQc() {
    const q = D.qc || []; if (!q.length || !$('#qc-table')) return;
    const a = q.find(r => r.task === 'scap' && r.group === 'ADHD'), c = q.find(r => r.task === 'scap' && r.group === 'CONTROL');
    if (a && c) $('#qc-scap').textContent = `${a.n} adults with ADHD missed ${a.total_missed} responses between them, and four of them account for ${a.top4}, one run opening with ${a.longest_opening_run} misses in a row. The ${c.n} controls missed ${c.total_missed} in total.`;
    $('#qc-table').innerHTML = '<table><thead><tr><th>Task</th><th>Group</th><th class="num">Participants</th><th class="num">Missed responses</th><th class="num">Of which top four</th><th class="num">Over 25% missed</th></tr></thead><tbody>' +
      q.map(r => `<tr><td>${TASKSHORT[r.task]}</td><td>${r.group === 'ADHD' ? 'ADHD' : 'Control'}</td><td class="num">${r.n}</td><td class="num">${r.total_missed}</td><td class="num">${r.top4}</td><td class="num">${r.over_25pct}</td></tr>`).join('') + '</tbody></table>';
  }

  function bind() {
    $$('[data-v]').forEach(e => {
      try { const v = e.dataset.v.split('.').reduce((o, k) => o[k], D); e.textContent = typeof v === 'number' ? fmt(v, e.dataset.d === undefined ? 2 : +e.dataset.d) : v; } catch (err) { e.textContent = 'n/a'; }
    });
  }

  function start() {
    bind();
    [figNetworks, figSeries, figScores, figCompare, figFull, interactive, figQc, figAdhd].forEach(f => { try { f(); } catch (e) { console.error(f.name, e); } });
    let timer = null;
    const again = () => { clearTimeout(timer); timer = setTimeout(() => redraws.forEach(f => { try { f(); } catch (e) { console.error(e); } }), 120); };
    window.addEventListener('resize', again);
    if (window.matchMedia) window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', again);
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', start); else start();
})();
