// Small chart helpers. Colors come from theme tokens only.
const $ = (s, r = document) => r.querySelector(s);
const NS = 'http://www.w3.org/2000/svg';
function el(tag, attrs = {}, parent, text) {
  const e = document.createElementNS(NS, tag);
  for (const k in attrs) e.setAttribute(k, attrs[k]);
  if (text != null) e.textContent = text;
  if (parent) parent.appendChild(e);
  return e;
}
function h(tag, attrs = {}, parent, html) {
  const e = document.createElement(tag);
  for (const k in attrs) e.setAttribute(k, attrs[k]);
  if (html != null) e.innerHTML = html;
  if (parent) parent.appendChild(e);
  return e;
}
const C = i => `var(--chart-${i})`;
const f2 = (v, k = 2) => v == null ? 'n/a' : (+v).toFixed(k).replace(/^(-?)0\./, '$1.');
const pct = v => v == null ? 'n/a' : Math.round(v * 100) + '%';
const charts = [];
function chart(host, draw) {
  host = typeof host === 'string' ? $(host) : host;
  const f = () => { host.innerHTML = ''; draw(host); };
  charts.push(f); f(); return f;
}
let _rt, _w = window.innerWidth;
window.addEventListener('resize', () => {
  if (window.innerWidth === _w) return;
  _w = window.innerWidth; clearTimeout(_rt); _rt = setTimeout(() => charts.forEach(f => f()), 150);
});
const tip = h('div', { id: 'tip', role: 'status' }, document.body);
function showTip(ev, html) {
  tip.innerHTML = html; tip.style.display = 'block';
  const p = ev.touches ? ev.touches[0] : ev, r = tip.getBoundingClientRect();
  let x = p.clientX + 14, y = p.clientY + 14;
  if (x + r.width > window.innerWidth - 8) x = p.clientX - r.width - 14;
  if (y + r.height > window.innerHeight - 8) y = p.clientY - r.height - 14;
  tip.style.left = Math.max(4, x) + 'px'; tip.style.top = Math.max(4, y) + 'px';
}
function hideTip() { tip.style.display = 'none'; }
function ticks(a, b, n) {
  const span = b - a, raw = span / n, p = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 2.5, 5, 10].map(m => m * p).find(s => s >= raw) || raw;
  const out = [];
  for (let v = Math.ceil(a / step - 1e-9) * step; v <= b + 1e-9; v += step) out.push(+v.toFixed(10));
  return out;
}
function legend(host, items) {
  const box = h('div', { class: 'legend' }, host);
  items.forEach(s => {
    const it = h('span', { class: 'lg' }, box);
    const sw = h('i', {}, it);
    sw.style.background = s.dots && !s.line ? 'transparent' : s.color;
    if (s.dots && !s.line) { sw.style.border = `2px solid ${s.color}`; sw.style.height = '6px'; sw.style.width = '6px'; sw.style.borderRadius = '50%'; }
    if (s.dash) sw.style.background = `repeating-linear-gradient(90deg, ${s.color} 0 4px, transparent 4px 7px)`;
    it.appendChild(document.createTextNode(s.name));
  });
}
// cfg: {h,x:[a,b],y:[a,b],xlabel,ylabel,series:[{name,color,pts,band,dash,dots,line,width}],vlines,hlines,fmt,xfmt,label}
function plot(host, cfg) {
  legend(host, cfg.series.filter(s => s.name));
  const W = host.clientWidth || 680, H = cfg.h || 260, m = { l: cfg.ml || 46, r: 14, t: 14, b: 40 };
  const svg = el('svg', { width: W, height: H, viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': cfg.label || '' }, host);
  const [x0, x1] = cfg.x, [y0, y1] = cfg.y;
  const X = v => m.l + (v - x0) / (x1 - x0) * (W - m.l - m.r), Y = v => H - m.b - (v - y0) / (y1 - y0) * (H - m.t - m.b);
  const fy = cfg.fmt || (v => f2(v)), fx = cfg.xfmt || (v => String(+v.toFixed(3)));
  ticks(y0, y1, cfg.yn || 5).forEach(t => {
    el('line', { x1: m.l, x2: W - m.r, y1: Y(t), y2: Y(t), class: 'grid' }, svg);
    el('text', { x: m.l - 6, y: Y(t) + 4, 'text-anchor': 'end', class: 'tick' }, svg, fy(t));
  });
  ticks(x0, x1, W < 480 ? 4 : (cfg.xn || 8)).forEach(t => {
    el('line', { x1: X(t), x2: X(t), y1: H - m.b, y2: H - m.b + 4, class: 'axis' }, svg);
    el('text', { x: X(t), y: H - m.b + 16, 'text-anchor': 'middle', class: 'tick' }, svg, fx(t));
  });
  el('line', { x1: m.l, x2: W - m.r, y1: H - m.b, y2: H - m.b, class: 'axis' }, svg);
  if (cfg.xlabel) el('text', { x: (m.l + W - m.r) / 2, y: H - 6, 'text-anchor': 'middle', class: 'lab' }, svg, cfg.xlabel);
  if (cfg.ylabel) el('text', { x: 12, y: (m.t + H - m.b) / 2, 'text-anchor': 'middle', class: 'lab', transform: `rotate(-90 12 ${(m.t + H - m.b) / 2})` }, svg, cfg.ylabel);
  (cfg.spans || []).forEach(s => el('rect', { x: X(s.a), width: Math.max(1, X(s.b) - X(s.a)), y: m.t, height: H - m.t - m.b, fill: s.color || 'var(--muted-foreground)', opacity: .12 }, svg));
  (cfg.hlines || []).forEach(l => {
    el('line', { x1: m.l, x2: W - m.r, y1: Y(l.y), y2: Y(l.y), stroke: l.color || 'var(--muted-foreground)', 'stroke-dasharray': '4 3', 'stroke-width': 1 }, svg);
    if (l.label) el('text', { x: W - m.r - 2, y: Y(l.y) - 4, 'text-anchor': 'end', class: 'tick' }, svg, l.label);
  });
  (cfg.vlines || []).forEach((l, i) => {
    el('line', { x1: X(l.x), x2: X(l.x), y1: m.t, y2: H - m.b, stroke: l.color || 'var(--muted-foreground)', 'stroke-dasharray': l.solid ? '' : '4 3', 'stroke-width': l.solid ? 1.5 : 1 }, svg);
    if (l.label) el('text', { x: X(l.x) + (l.left ? -4 : 4), y: m.t + 10 + (l.row || 0) * 12, 'text-anchor': l.left ? 'end' : 'start', class: 'tick' }, svg, l.label);
  });
  cfg.series.forEach(s => {
    if (s.band) {
      const up = s.band.map(p => `${X(p[0])},${Y(Math.min(y1, p[2]))}`), dn = s.band.slice().reverse().map(p => `${X(p[0])},${Y(Math.max(y0, p[1]))}`);
      el('polygon', { points: up.concat(dn).join(' '), fill: s.color, opacity: .15 }, svg);
    }
    const pts = s.pts.filter(p => p[1] != null);
    if (s.line !== false) el('polyline', { points: pts.map(p => `${X(p[0])},${Y(Math.max(y0, Math.min(y1, p[1])))}`).join(' '), fill: 'none', stroke: s.color, 'stroke-width': s.width || 2, 'stroke-dasharray': s.dash ? '5 4' : '', 'stroke-linejoin': 'round' }, svg);
    if (s.dots) pts.forEach(p => el('circle', { cx: X(p[0]), cy: Y(p[1]), r: 3.5, fill: s.line === false ? 'var(--background)' : s.color, stroke: s.color, 'stroke-width': 2 }, svg));
    (s.err || []).forEach(p => el('line', { x1: X(p[0]), x2: X(p[0]), y1: Y(p[1]), y2: Y(p[2]), stroke: s.color, 'stroke-width': 1.5 }, svg));
  });
  const guide = el('line', { y1: m.t, y2: H - m.b, stroke: 'var(--foreground)', 'stroke-width': 1, opacity: 0 }, svg);
  const over = el('rect', { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b, fill: 'transparent' }, svg);
  const move = ev => {
    const p = ev.touches ? ev.touches[0] : ev, r = svg.getBoundingClientRect();
    const xv = x0 + (p.clientX - r.left - m.l) / (W - m.l - m.r) * (x1 - x0);
    let best = null;
    cfg.series.forEach(s => s.pts.forEach(q => { if (q[1] != null && (best == null || Math.abs(q[0] - xv) < Math.abs(best - xv))) best = q[0]; }));
    if (best == null) return;
    guide.setAttribute('x1', X(best)); guide.setAttribute('x2', X(best)); guide.setAttribute('opacity', .35);
    const tol = (x1 - x0) / 60;
    const rows = cfg.series.filter(s => s.name).map(s => {
      const q = s.pts.reduce((a, b) => b[1] != null && (a == null || Math.abs(b[0] - best) < Math.abs(a[0] - best)) ? b : a, null);
      return q && Math.abs(q[0] - best) <= tol ? `<div><i style="background:${s.color}"></i>${s.name}: <b>${fy(q[1])}</b></div>` : '';
    }).join('');
    showTip(ev, `<div class="th">${cfg.xname || cfg.xlabel || 'x'} ${fx(best)}</div>${rows}`);
  };
  over.addEventListener('mousemove', move); over.addEventListener('touchstart', move, { passive: true });
  over.addEventListener('touchmove', move, { passive: true });
  over.addEventListener('mouseleave', () => { hideTip(); guide.setAttribute('opacity', 0); });
  return { svg, X, Y, m, W, H };
}
// rows: [{label,v,lo,hi,color,note}] horizontal dot and interval chart
function dots(host, cfg) {
  const W = host.clientWidth || 680, rh = cfg.rh || 26, ml = Math.min(cfg.ml || 190, W * .46), m = { l: ml, r: 16, t: 8, b: 36 };
  const H = m.t + m.b + rh * cfg.rows.length;
  const svg = el('svg', { width: W, height: H, viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': cfg.label || '' }, host);
  const [x0, x1] = cfg.x, X = v => m.l + (Math.max(x0, Math.min(x1, v)) - x0) / (x1 - x0) * (W - m.l - m.r);
  const fx = cfg.fmt || (v => f2(v));
  (cfg.spans || []).forEach(s => el('rect', { x: X(s.a), width: X(s.b) - X(s.a), y: m.t, height: H - m.t - m.b, fill: s.color || 'var(--muted-foreground)', opacity: .12 }, svg));
  ticks(x0, x1, W < 480 ? 3 : 6).forEach(t => {
    el('line', { x1: X(t), x2: X(t), y1: m.t, y2: H - m.b, class: 'grid' }, svg);
    el('text', { x: X(t), y: H - m.b + 15, 'text-anchor': 'middle', class: 'tick' }, svg, fx(t));
  });
  if (cfg.zero != null) el('line', { x1: X(cfg.zero), x2: X(cfg.zero), y1: m.t, y2: H - m.b, class: 'axis' }, svg);
  if (cfg.xlabel) el('text', { x: (m.l + W - m.r) / 2, y: H - 5, 'text-anchor': 'middle', class: 'lab' }, svg, cfg.xlabel);
  cfg.rows.forEach((r, i) => {
    const y = m.t + rh * (i + .5), col = r.color || C(1);
    el('text', { x: m.l - 8, y: y + 4, 'text-anchor': 'end', class: r.strong ? 'rowlab strong' : 'rowlab' }, svg, r.label);
    if (r.bar) el('rect', { x: X(Math.min(cfg.zero || 0, r.v)), width: Math.abs(X(r.v) - X(cfg.zero || 0)), y: y - 6, height: 12, fill: col, opacity: .85, rx: 2 }, svg);
    if (r.lo != null) el('line', { x1: X(r.lo), x2: X(r.hi), y1: y, y2: y, stroke: r.bar ? 'var(--foreground)' : col, 'stroke-width': 2 }, svg);
    if (!r.bar) el('circle', { cx: X(r.v), cy: y, r: 4.5, fill: col }, svg);
    const hit = el('rect', { x: 0, y: y - rh / 2, width: W, height: rh, fill: 'transparent' }, svg);
    const html = `<div class="th">${r.label}</div><div><b>${fx(r.v)}</b>${r.lo != null ? ` [${fx(r.lo)}, ${fx(r.hi)}]` : ''}</div>${r.note ? `<div>${r.note}</div>` : ''}`;
    hit.addEventListener('mousemove', ev => showTip(ev, html)); hit.addEventListener('touchstart', ev => showTip(ev, html), { passive: true });
    hit.addEventListener('mouseleave', hideTip);
  });
}
// cfg: {xs,ys,z:[y][x],fill:(v)=>css,text:(v)=>string,tip:(x,y,v)=>html,xlabel,ylabel,cell}
function heat(host, cfg) {
  const W = host.clientWidth || 680, ml = cfg.ml || 52, mb = 38, mt = 6;
  const cw = (W - ml - 8) / cfg.xs.length, ch = cfg.cell || 26, H = mt + mb + ch * cfg.ys.length;
  const svg = el('svg', { width: W, height: H, viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': cfg.label || '' }, host);
  cfg.ys.forEach((yv, j) => {
    const y = mt + j * ch;
    if (j % (cfg.yevery || 1) === 0) el('text', { x: ml - 6, y: y + ch / 2 + 4, 'text-anchor': 'end', class: 'tick' }, svg, cfg.yfmt ? cfg.yfmt(yv) : yv);
    cfg.xs.forEach((xv, i) => {
      const v = cfg.z[j][i];
      const r = el('rect', { x: ml + i * cw + .5, y: y + .5, width: Math.max(1, cw - 1), height: ch - 1, fill: cfg.fill(v), rx: 2 }, svg);
      if (cfg.text && cw > 34) el('text', { x: ml + (i + .5) * cw, y: y + ch / 2 + 4, 'text-anchor': 'middle', class: 'cell' }, svg, cfg.text(v));
      const html = cfg.tip(xv, yv, v);
      r.addEventListener('mousemove', ev => showTip(ev, html)); r.addEventListener('touchstart', ev => showTip(ev, html), { passive: true });
      r.addEventListener('mouseleave', hideTip);
    });
  });
  const every = Math.ceil(cfg.xs.length / (W < 480 ? 5 : 11));
  cfg.xs.forEach((xv, i) => { if (i % every === 0) el('text', { x: ml + (i + .5) * cw, y: H - mb + 14, 'text-anchor': 'middle', class: 'tick' }, svg, cfg.xfmt ? cfg.xfmt(xv) : xv); });
  if (cfg.xlabel) el('text', { x: ml + (W - ml - 8) / 2, y: H - 5, 'text-anchor': 'middle', class: 'lab' }, svg, cfg.xlabel);
  if (cfg.ylabel) el('text', { x: 11, y: mt + ch * cfg.ys.length / 2, 'text-anchor': 'middle', class: 'lab', transform: `rotate(-90 11 ${mt + ch * cfg.ys.length / 2})` }, svg, cfg.ylabel);
}
const mix = (col, p) => `color-mix(in srgb, ${col} ${Math.round(Math.max(0, Math.min(1, p)) * 100)}%, transparent)`;

// Eight-region circuit in the browser. Same drift as kernel.c, Euler-Maruyama.
function mulberry(a) { return () => { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
function circuitParams(P, lam) {
  const a = P['0'], b = P['1'], mixv = (u, v) => u.map((x, i) => Array.isArray(x) ? mixv(x, v[i]) : x + lam * (v[i] - x));
  return { P: mixv(a.P, b.P), C: mixv(a.c_EE, b.c_EE), W: mixv(a.W, b.W), V: mixv(a.V, b.V), sd: a.sigma };
}
// opts: {lam,g,tau,noise,pulses:[{regions:[i],t0,t1,amp}],T,dt,paths,seed}; returns 10 ms means of ACC, AMY, a
function simulate(P, o) {
  const p = circuitParams(P, o.lam), dt = o.dt || .0005, per = Math.round(.01 / dt), bins = Math.round(o.T / .01);
  const out = { acc: new Float64Array(bins), amy: new Float64Array(bins), a: new Float64Array(bins), last: null, occupied: 0, lateHigh: 0 };
  const rnd = mulberry(o.seed || 1), sc = Math.sqrt(dt / .001);
  const gauss = () => { let u = 0; while (u === 0) u = rnd(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(6.283185307179586 * rnd()); };
  const E = new Float64Array(8), I = new Float64Array(8), dE = new Float64Array(8), dI = new Float64Array(8), u = new Float64Array(8);
  const from = Math.round((o.scoreFrom || 0) / .01);
  for (let n = 0; n < o.paths; n++) {
    E.fill(0); I.fill(0); let a = 0, late = 0;
    if (o.init) { for (let j = 0; j < 8; j++) { E[j] = o.init[j]; I[j] = o.init[j + 8]; } a = o.init[16] || 0; }
    for (let b = 0; b < bins; b++) {
      let sa = 0, sm = 0, sx = 0;
      for (let k = 0; k < per; k++) {
        const t = (b * per + k) * dt;
        u.fill(0);
        for (const q of o.pulses) if (t >= q.t0 - 1e-9 && t < q.t1 - 1e-9) for (const j of q.regions) u[j] += q.amp;
        const excess = Math.max(0, Math.max(E[0], E[1]) - .05);
        for (let j = 0; j < 8; j++) {
          let e = p.C[j] * E[j] - 10 * I[j] + p.P[j] + u[j] - (j < 2 ? o.g * a : 0), i = 8 * E[j] - 3 * I[j];
          const w = p.W[j], v = p.V[j];
          for (let l = 0; l < 8; l++) { e += w[l] * E[l]; i += v[l] * E[l]; }
          dE[j] = dt / .010 * (-E[j] + (1 - E[j]) / (1 + Math.exp(-1.3 * (e - 4))));
          dI[j] = dt / .020 * (-I[j] + (1 - I[j]) / (1 + Math.exp(-2 * (i - 3.7))));
        }
        for (let j = 0; j < 8; j++) {
          const z = o.noise > 0 ? sc * p.sd[j] * o.noise * gauss() : 0;
          E[j] = Math.min(1, Math.max(0, E[j] + dE[j] + z)); I[j] = Math.min(1, Math.max(0, I[j] + dI[j]));
        }
        a += dt / o.tau * (excess - a);
        sa += E[0]; sm += E[1]; sx += a;
      }
      sa /= per; sm /= per; sx /= per;
      out.acc[b] += sa / o.paths; out.amy[b] += sm / o.paths; out.a[b] += sx / o.paths;
      if (b >= from && Math.max(sa, sm) > .15) out.occupied += .01 / o.paths;
      if (b >= bins - 100) late += Math.max(sa, sm) / 100;
    }
    if (late > .15) out.lateHigh += 1 / o.paths;
    out.last = Array.from(E).concat(Array.from(I), [a]);
  }
  return out;
}
if (typeof module !== 'undefined') module.exports = { simulate, circuitParams };
