// Figures and tables. D is the embedded aggregate data.
const CLS = { 'neither': 'var(--muted-foreground)', 'ACC-only': C(1), 'AMY-only': C(3), 'joint': C(5) };
const STATE = ['quiet', 'ACC only', 'amygdala only', 'both'];
const ci = (x, k = 2) => x ? `${f2(x[0], k)} ± ${f2(x[1], k)}` : 'n/a';
const table = (id, head, rows) => {
  $(id).innerHTML = '<tr>' + head.map(c => `<th${c.n ? ' class="n"' : ''}>${c.t ?? c}</th>`).join('') + '</tr>' +
    rows.map(r => `<tr${r.hl ? ' class="hl"' : ''}>` + r.c.map((v, i) => `<td${head[i].n ? ' class="n"' : ''}>${v}</td>`).join('') + '</tr>').join('');
};

// 1. Stable segments on the lambda axis
let lam = .5;
const THR = D.adaptive.map(a => a.threshold);
const segs = D.stability.slice().sort((a, b) => Object.keys(CLS).indexOf(a.cls) - Object.keys(CLS).indexOf(b.cls) || a.lo - b.lo);
const redrawSeg = chart('#segChart', host => {
  legend(host, Object.entries(CLS).map(([k, v]) => ({ name: k === 'neither' ? 'neither high' : k.replace('AMY', 'amygdala').replace('-only', ' only'), color: v })));
  const W = host.clientWidth || 680, narrow = W < 520, rh = 15, ml = narrow ? 118 : 186, m = { l: ml, r: 12, t: 26, b: 34 };
  const H = m.t + m.b + rh * segs.length;
  const svg = el('svg', { width: W, height: H, viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': 'Stable equilibria along lambda' }, host);
  const X = v => m.l + v * (W - m.l - m.r);
  ticks(0, 1, narrow ? 5 : 10).forEach(t => {
    el('line', { x1: X(t), x2: X(t), y1: m.t, y2: H - m.b, class: 'grid' }, svg);
    el('text', { x: X(t), y: H - m.b + 15, 'text-anchor': 'middle', class: 'tick' }, svg, f2(t, 1));
  });
  el('text', { x: (m.l + W - m.r) / 2, y: H - 5, 'text-anchor': 'middle', class: 'lab' }, svg, 'λ (0 healthy, 1 full depression setting)');
  segs.forEach((s, i) => {
    const y = m.t + i * rh;
    el('text', { x: m.l - 6, y: y + 11, 'text-anchor': 'end', class: 'tick', style: narrow ? 'font-size:9px' : '' }, svg, s.label.replace(/AMY/g, 'amyg'));
    const on = lam >= s.lo - 1e-9 && lam <= s.hi + 1e-9;
    const r = el('rect', { x: X(s.lo), width: Math.max(2, X(s.hi) - X(s.lo)), y: y + 3, height: rh - 6, fill: CLS[s.cls], opacity: on ? 1 : .38, rx: 2 }, svg);
    const html = `<div class="th">${s.label}</div><div>stable for λ <b>${f2(s.lo, 4)}</b> to <b>${f2(s.hi, 4)}</b></div><div>lower end: ${s.lower}${s.hi < 1 ? ', upper end: ' + s.upper : ''}</div><div>with the original 0.5 ms Euler step: from ${f2(s.euler_lo, 4)}</div>`;
    r.addEventListener('mousemove', ev => showTip(ev, html)); r.addEventListener('touchstart', ev => showTip(ev, html), { passive: true });
    r.addEventListener('mouseleave', hideTip);
  });
  [[THR[0], '1.5 pulse', true], [THR[1], '3.0 pulse', false]].forEach(([x, t, left]) => {
    el('line', { x1: X(x), x2: X(x), y1: m.t - 4, y2: H - m.b, stroke: 'var(--foreground)', 'stroke-dasharray': '4 3', 'stroke-width': 1 }, svg);
    el('text', { x: X(x) + (left ? -4 : 4), y: m.t - 8, 'text-anchor': left ? 'end' : 'start', class: 'tick' }, svg, t);
  });
  el('line', { x1: X(lam), x2: X(lam), y1: m.t - 4, y2: H - m.b, stroke: 'var(--primary)', 'stroke-width': 2 }, svg);
});
function lamCards() {
  const n = c => D.stability.filter(s => s.cls === c && lam >= s.lo - 1e-9 && lam <= s.hi + 1e-9).length;
  const amp = $('#ampSel').value, rows = D.grid[amp];
  const g = rows.reduce((a, b) => Math.abs(b.lam - lam) < Math.abs(a.lam - lam) ? b : a);
  const det = a => lam >= a.threshold ? 'amygdala stays high' : 'returns to rest';
  $('#lamCards').innerHTML =
    `<div class="card"><h4>Stable equilibria at λ = ${f2(lam)}</h4><div class="big">${n('joint')} joint, ${n('ACC-only')} ACC only, ${n('AMY-only')} amygdala only</div><div class="small muted">plus rest${n('neither') > 1 ? ' and a dlPFC-active state' : ''}. Noise-free, local stability.</div></div>` +
    `<div class="card"><h4>One amygdala pulse, no noise</h4><div>Size 1.5: <b>${det(D.adaptive[0])}</b></div><div>Size 3.0: <b>${det(D.adaptive[1])}</b></div><div class="small muted">Boundaries at ${f2(THR[0], 4)} and ${f2(THR[1], 4)}.</div></div>` +
    `<div class="card"><h4>With the model's noise, nearest run λ = ${f2(g.lam)}</h4><div>Enters the joint state within 1 s: <b>${pct(g.entry_joint[0])}</b></div><div>Mean joint spell: <b>${g.dwell_joint ? f2(g.dwell_joint[0]) + ' s' : 'none'}</b></div><div>Still high at 8 to 9 s: ACC <b>${pct(g.late_acc[0])}</b>, amygdala <b>${pct(g.late_amy[0])}</b></div></div>`;
}
const redrawGrid = chart('#gridChart', host => {
  const rows = D.grid[$('#ampSel').value], S = (k, name, color, dash) => ({ name, color, dash, dots: true, pts: rows.map(r => [r.lam, r[k][0]]), band: rows.map(r => [r.lam, r[k][1], r[k][2]]) });
  plot(host, { h: 270, x: [0, 1], y: [0, 1], xlabel: 'λ', ylabel: 'share of trials', fmt: pct, label: 'Noisy entry and persistence against lambda',
    series: [S('entry_joint', 'enters joint state within 1 s', C(5), true), S('late_acc', 'ACC high at 8 to 9 s', C(1)), S('late_amy', 'amygdala high at 8 to 9 s', C(3)), S('late_four', 'four regions high at 8 to 9 s', C(4))],
    vlines: [{ x: .2543, label: 'main joint state stable', row: 0 }, { x: THR[0], label: 'access, 1.5', left: true, row: 1 }, { x: THR[1], label: 'access, 3.0', row: 2 }, { x: lam, color: 'var(--primary)', solid: true }] });
});
$('#lam').addEventListener('input', e => { lam = +e.target.value; $('#lamOut').textContent = f2(lam); redrawSeg(); redrawGrid(); lamCards(); });
$('#ampSel').addEventListener('change', () => { redrawGrid(); lamCards(); });
lamCards();

// 2. Pulse sweep, swap and shape
chart('#sweepChart', host => heat(host, { xs: D.sweep.lams, ys: D.sweep.amps.slice().reverse(), z: D.sweep.states.slice().reverse(), cell: 13, ml: 44, yevery: 2,
  fill: v => v === 2 ? C(3) : 'var(--accent-surface)', xfmt: v => f2(v), yfmt: v => (+v).toFixed(1), xlabel: 'λ', ylabel: 'pulse size', label: 'Final state by pulse size and lambda',
  tip: (x, y, v) => `<div class="th">λ ${f2(x, 3)}, pulse ${(+y).toFixed(1)}</div><div><b>${v === 2 ? 'amygdala high' : 'rest'}</b> at 8 s</div>` }));
table('#swapTable', ['Pulse at λ = .72', 'Value copied from the other run at pulse offset', { t: 'Amygdala inhibition at offset', n: 1 }, { t: 'Amygdala at 8 s', n: 1 }, 'Outcome'],
  D.swap.exact.map(e => ({ hl: e.swap === 9, c: [e.amp === 1.5 ? 'standard, 1.5' : 'strong, 3.0', e.swap == null ? 'none' : e.swap === 1 ? 'amygdala excitatory activity' : 'amygdala inhibitory activity', f2(e.inh, 3), f2(e.amy, 3), e.amy > .15 ? 'stays high' : 'returns to rest'] })));
{
  const full = D.extras.shape.filter(s => s.amp[2] > 0), names = { square: 'flat, lower peak', taper_off: 'plateau, then taper', taper_on: 'ramp up, then abrupt end' };
  table('#shapeTable', ['Input shape', { t: 'Taper length', n: 1 }, { t: 'Duration', n: 1 }, 'ACC, amygdala and insula', 'ACC and amygdala only'],
    full.map(s => { const two = D.extras.shape.find(q => q.amp[2] === 0 && q.ramp === s.ramp && q.kind === s.kind); return { hl: s.state === 'both', c: [names[s.kind], s.kind === 'square' ? 'none' : f2(s.ramp) + ' s', f2(s.duration, 3) + ' s', s.state, two ? two.state : 'not run'] }; }));
}

// 3. Dwell from the joint equilibrium
chart('#highChart', host => plot(host, { h: 250, x: [.2, 1], y: [0, 9], xlabel: 'λ', ylabel: 'seconds', fmt: v => f2(v, 1), label: 'Dwell when started on the joint state',
  series: [{ name: 'mean unbroken joint spell', color: C(5), dots: true, pts: D.from_high.map(f => [f.lam, f.joint[0]]), err: D.from_high.map(f => [f.lam, f.joint[0] - f.joint[1], f.joint[0] + f.joint[1]]) },
    { name: 'mean time with either signal high', color: C(1), dots: true, dash: true, pts: D.from_high.map(f => [f.lam, f.any[0]]) }],
  vlines: [{ x: .2543, label: 'this state stable from here' }, { x: THR[1], label: 'access, 3.0 pulse', left: true }] }));

// 4. Factorial and rival
table('#facTable', [{ t: 'Recurrence', n: 1 }, { t: 'Tonic drive', n: 1 }, { t: 'Reward gain', n: 1 }, { t: 'Striatal drive', n: 1 }, { t: 'Late four-region, no pulse', n: 1 }, { t: 'Late four-region, pulse', n: 1 }, { t: 'Striatal reward response', n: 1 }],
  D.factorial.map(f => ({ hl: f.event[0] - f.sham[0] > .5, c: [f.recurrence, f2(f.tonic), f2(f.reward_gain, 1), f2(f.vs_drive, 1), pct(f.sham[0]), pct(f.event[0]), f2(f.reward[0], 3)] })));
{
  const r = D.rivals, lab = ['Resting ACC and amygdala', 'Amygdala peak', 'Enters joint state', 'Seconds high after pulse', 'Share of time high without pulse'];
  table('#rivalTable', ['', { t: `Recurrent: c ${r.reference[0]}, inhibition ${r.reference[1]}, drive ${r.reference[2]}`, n: 1 }, { t: `Weak inhibition: c ${r.best[0]}, inhibition ${r.best[1]}, drive ${r.best[2]}`, n: 1 }, { t: 'Difference', n: 1 }],
    lab.map((l, i) => ({ c: ['Training: ' + l, f2(r.replication[0][i], 3), f2(r.replication[1][i], 3), f2(r.replication[1][i] - r.replication[0][i], 3)] }))
      .concat([{ c: ['Withheld: repeat-pulse interaction at 6 s', ci(r.heldout[0][0], 3), ci(r.heldout[1][0], 3), ci(r.heldout[2][0], 3)] },
        { hl: 1, c: ['Withheld: change in seconds high under distraction', ci(r.heldout[0][1]), ci(r.heldout[1][1]), ci(r.heldout[2][1])] }]));
}

// 5. Simulator
let seed = 7;
const sim = { lam: 'sLam', g: 'sG', tau: 'sTau', noise: 'sNoise', amp: 'sAmp' };
let simData = null;
function runSim() {
  const v = k => +$('#' + sim[k]).value, second = +$('#sSecond').value, regions = $('#sTarget').value === 'amy' ? [1] : [0, 1, 2];
  $('#oLam').textContent = f2(v('lam')); $('#oG').textContent = f2(v('g')); $('#oTau').textContent = v('tau').toFixed(1);
  $('#oNoise').textContent = f2(v('noise')); $('#oAmp').textContent = v('amp').toFixed(1);
  const pulses = [{ regions, t0: 1, t1: 1.5, amp: v('amp') }];
  if (second) pulses.push({ regions, t0: 1 + second, t1: 1.5 + second, amp: v('amp') });
  if (+$('#sDis').value) pulses.push({ regions: [3], t0: 2, t1: 4, amp: .65 });
  const T = second === 12 ? 22 : 16, paths = +$('#sPaths').value;
  const o = simulate(D.params, { lam: v('lam'), g: v('g'), tau: v('tau'), noise: v('noise'), pulses, T, paths, seed, scoreFrom: 1.5 });
  simData = { o, T, pulses, paths };
  $('#simOut').innerHTML = `ACC or amygdala above .15 for <b>${f2(o.occupied, 1)} s</b> of the ${T - 1.5} s after the first pulse${paths > 1 ? ', averaged over ' + paths + ' trials' : ''}. Still high in the last second: <b>${pct(o.lateHigh)}</b> of trials. Browser run at a 0.5 ms step, for illustration.`;
  redrawSim();
}
const redrawSim = chart('#simChart', host => {
  if (!simData) return;
  const { o, T, pulses } = simData, pts = a => Array.from(a, (y, i) => [(i + .5) * .01, y]).filter((_, i) => i % 2 === 0);
  plot(host, { h: 280, x: [0, T], y: [0, .6], xlabel: 'seconds', ylabel: 'activity', xname: 't', label: 'Browser simulation of the circuit',
    series: [{ name: 'ACC', color: C(1), pts: pts(o.acc), width: 1.6 }, { name: 'amygdala', color: C(3), pts: pts(o.amy), width: 1.6 }, { name: 'recovery variable a', color: C(2), pts: pts(o.a), dash: true }],
    hlines: [{ y: .15, label: 'high above .15' }], spans: pulses.map(q => ({ a: q.t0, b: q.t1, color: q.regions[0] === 3 ? C(4) : 'var(--muted-foreground)' })) });
});
let simT;
['sLam', 'sG', 'sTau', 'sNoise', 'sAmp', 'sTarget', 'sSecond', 'sDis', 'sPaths'].forEach(id => $('#' + id).addEventListener('input', () => { clearTimeout(simT); simT = setTimeout(runSim, 30); }));
$('#sSeed').addEventListener('click', () => { seed += 1; runSim(); });
runSim();

// Saved single-pulse curves
const redrawSingle = chart('#singleChart', host => {
  const k = +$('#sigSel').value;
  plot(host, { h: 260, x: [0, 10.5], y: [0, k === 3 ? .5 : .6], xlabel: 'seconds', ylabel: 'mean activity', xname: 't', label: 'Saved single-pulse means',
    series: D.single.map((s, i) => ({ name: `g ${s.g}, τ ${s.tau} s`, color: C(i + 1), width: s.g === 2 && s.tau === 5 ? 2.6 : 1.5, pts: s.curve.map((r, j) => [(j + .5) * .05, r[k]]) })),
    spans: [{ a: 1, b: 1.5 }], hlines: k === 3 ? [] : [{ y: .15 }] });
});
$('#sigSel').addEventListener('change', redrawSingle);
table('#singleTable', [{ t: 'g', n: 1 }, { t: 'τ (s)', n: 1 }, { t: 'Time high after pulse (s)', n: 1 }, { t: 'Enters joint state', n: 1 }, { t: 'ACC high at 8 to 9 s', n: 1 }, { t: 'Amygdala high at 8 to 9 s', n: 1 }],
  D.single.map(s => ({ hl: s.g === 2 && s.tau === 5, c: [s.g, s.tau, ci(s.occupied), pct(s.entry_joint), pct(s.late_acc), pct(s.late_amy)] })));
table('#escapeTable', [{ t: 'g', n: 1 }, { t: 'Noise (× original)', n: 1 }, { t: 'Reached quiet within 9 s', n: 1 }, { t: 'Mean joint spell (s)', n: 1 }, 'State at 9 s'],
  D.escape.map(e => ({ c: [e.g, f2(e.noise), pct(e.quiet), f2(e.joint[0], 1), e.final.map((p, i) => p > .005 ? `${STATE[i]} ${pct(p)}` : '').filter(Boolean).join(', ')] })));

{
  const B = D.branches, L = B.last['1.0'], H = B.last['0.5'], j2 = B.at_g2.filter(s => s.cls === 'joint'), lo = Math.min(...j2.map(s => s.lo));
  $('#branchText').innerHTML = `The recovery variable moves the boundaries. It does not abolish the high states at the default gain. At λ = 1 the last joint equilibrium loses stability at g = <b>${f2(L.joint.g)}</b>, the last amygdala-only one at ${f2(L['AMY-only'].g)} and the last ACC-only one at <b>${f2(L['ACC-only'].g)}</b>. So g = 2 leaves ${j2.length} stable joint equilibria at λ = 1, which exist from λ = ${f2(lo, 3)} upward, and clearing every stable high equilibrium at λ = 1 takes g above ${f2(L['ACC-only'].g)}. At λ = .50 it takes ${f2(H['ACC-only'].g)}. The time constant hardly matters for this: the joint boundary is ${f2(B.tau['2.5'], 4)} at τ<sub>a</sub> = 2.5 s and ${f2(B.tau['10.0'], 4)} at 10 s. τ<sub>a</sub> sets how fast the circuit leaves, and g sets whether there is anywhere to stay. The default sits close to the edge: the joint state followed in the table below ends at g = 2.07, and at the 0.25 ms simulation step the last joint limit drops to 2.18. Every one of these boundaries is a Hopf point between 12.8 and 13.9 Hz, the fast excitatory and inhibitory loop, and not a slow oscillation created by the recovery variable.`;
  $('#sumBranches').innerHTML = `At λ = 1 joint equilibria stay stable up to g = ${f2(L.joint.g)} and ACC-only ones up to ${f2(L['ACC-only'].g)}.`;
  chart('#branchChart', host => {
    const S = (k, name, color) => ({ name, color, dots: true, pts: B.boundary.filter(b => b[k] != null).map(b => [b.lam, b[k]]) });
    plot(host, { h: 250, x: [0, 1], y: [0, 3.5], xlabel: 'λ', ylabel: 'largest g with a stable state', fmt: v => f2(v, 1), label: 'Stability boundary in lambda and gain',
      series: [S('joint', 'joint', C(5)), S('ACC-only', 'ACC only', C(1)), S('AMY-only', 'amygdala only', C(3))], hlines: [{ y: 2, label: 'default g = 2' }] });
  });
}

// 6. Paired pulse and distraction
const redrawPair = chart('#pairChart', host => {
  const g = +$('#pModel').value, d = +$('#pDelay').value, p = D.paired.find(r => r.g === g && r.tau === 5 && r.delay === d && r.dt === .00025);
  const [sham, first, second, both, capped] = p.responses, t = i => (i + .5) * .05, S = (a, b) => a.map((v, i) => [t(i), v - b[i]]);
  plot(host, { h: 250, x: [0, 6], y: [-.1, .55], xlabel: 'seconds from the second pulse', ylabel: 'amygdala response', xname: 't', label: 'Second-pulse response',
    series: [{ name: 'second pulse alone', color: 'var(--muted-foreground)', pts: S(second, sham) }, { name: 'second pulse after a first', color: C(3), pts: S(both, first), width: 2.6 }, { name: 'ceiling account', color: C(4), dash: true, pts: S(capped, first) }],
    spans: [{ a: 0, b: .5 }], hlines: [{ y: 0 }] });
});
$('#pModel').addEventListener('change', redrawPair); $('#pDelay').addEventListener('change', redrawPair);
chart('#pairDots', host => {
  legend(host, [{ name: 'original, g = 0', color: C(1) }, { name: 'revised, g = 2', color: C(3) }]);
  dots(host, { x: [-.24, .04], zero: 0, xlabel: 'amygdala activity, second response minus ceiling account', ml: 150, label: 'Deficit beyond ceiling',
    rows: D.paired.filter(p => p.tau === 5 && p.dt === .00025 && (p.g === 0 || p.g === 2)).sort((a, b) => a.delay - b.delay || a.g - b.g)
      .map(p => ({ label: `${p.delay} s gap, ${p.g ? 'revised' : 'original'}`, v: p.beyond[0], lo: p.beyond[0] - p.beyond[1], hi: p.beyond[0] + p.beyond[1], color: p.g ? C(3) : C(1), note: `quiet before the second pulse in ${pct(p.pre_quiet)} of trials` })) });
});
table('#disTable', ['Circuit', { t: 'Distraction starts after pulse', n: 1 }, { t: 'Change in seconds high', n: 1 }, { t: 'Change in ACC during task', n: 1 }, { t: 'Change in amygdala during task', n: 1 }],
  D.distraction.map(r => ({ hl: r.g === 2, c: [r.g ? 'revised, g = 2' : 'original, g = 0', f2(r.delay, 1) + ' s', ci(r.occupied), ci(r.acc, 3), ci(r.amy, 3)] })));

// 7. Siegle 2007 under the trial train
const R = D.rescore, TM = R.scan_midpoints_after_word, MOD = [['brief', 'brief 200 ms response', C(2)], ['decay', 'response with exponential decay', C(4)], ['revised', 'revised circuit, g = 2', C(3)], ['original', 'original circuit, g = 0', C(1)]];
function s07() {
  const ow = +$('#owSel').value, key = $('#hemiSel').value, b = R.baselines[ow.toFixed(ow ? 2 : 1)][key];
  const circ = g => R.circuit.find(c => c.bilateral.g === g && c.bilateral.other_word === ow)[key];
  return { ow, key, y: R.targets[key], m: { brief: b.brief, decay: b.decay, revised: circ(2), original: circ(0) }, zero: b.zero, carry: b.carry };
}
const redraw07 = chart('#s07Chart', host => {
  const s = s07();
  plot(host, { h: 280, x: [-.6, 10.6], y: [-.06, .3], xlabel: 'seconds after the word (scan midpoints)', ylabel: '% signal, depressed − control', xname: 't', label: 'Siegle 2007 contrast and model curves',
    series: [{ name: 'observed (digitized)', color: 'var(--foreground)', line: false, dots: true, pts: TM.map((t, i) => [t, s.y.contrast[i]]), err: TM.map((t, i) => [t, s.y.contrast[i] - R.se, s.y.contrast[i] + R.se]) }]
      .concat(MOD.map(([k, name, color]) => ({ name, color, pts: TM.map((t, i) => [t, s.m[k].prediction[i]]), width: k === 'revised' ? 2.6 : 1.8 }))),
    spans: [{ a: .5, b: 6.5 }], hlines: [{ y: 0 }] });
  const row = (name, m, hl) => ({ hl, c: [name, m.early != null ? f2(m.early, 3) : '', f2(m.late, 3), f2(m.late / R.se, 1), m.full != null ? f2(m.full, 3) : '', m.scale != null ? f2(m.scale, 2) : ''] });
  table('#s07Table', ['Candidate', { t: 'Fitted scans 2–5, error', n: 1 }, { t: 'Last three scans, error', n: 1 }, { t: 'in units of .03', n: 1 }, { t: 'All scans, own best scale', n: 1 }, { t: 'Scale β', n: 1 }],
    MOD.map(([k, name]) => row(name + (k === 'decay' ? `, τ ${f2(s.m.decay.tau, 2)} s` : ''), s.m[k], k === 'revised'))
      .concat([row('carry the fifth scan forward', s.carry), row('predict zero', s.zero)]));
  const o = s.m.original, zeroed = o.scale === 0;
  $('#s07Text').innerHTML = `Errors are root mean square, in percentage points of signal. ` + (zeroed
    ? `With input on every word the original circuit stays high across trials, its trial-locked response is flat, and the best scale is zero. Its score is then the same as predicting nothing.`
    : `The original circuit misses the last three scans by ${f2(o.late, 3)}, ${f2(o.late / R.se, 1)} times the assumed error of .03, because its response keeps growing.`) +
    ` The revised circuit misses by ${f2(s.m.revised.late, 3)} and the brief response by ${f2(s.m.brief.late, 3)}. The gap between those two is ${f2((s.m.revised.late - s.m.brief.late) / R.se, 1)} times the assumed sampling error, so the data cannot separate them with any confidence. They do not call for a recovery variable either: under these assumptions the candidate with no circuit in it fits best.`;
});
const redrawGrp = chart('#grpChart', host => {
  const s = s07(), g = s.m.revised.groups;
  plot(host, { h: 240, x: [-.6, 10.6], y: [-.1, .16], xlabel: 'seconds after the word', ylabel: '% signal', xname: 't', label: 'Signed group curves',
    series: [{ name: 'depressed, observed', color: C(5), line: false, dots: true, pts: TM.map((t, i) => [t, s.y.depressed[i]]) }, { name: 'control, observed', color: C(2), line: false, dots: true, pts: TM.map((t, i) => [t, s.y.control[i]]) },
      { name: 'depressed, revised model', color: C(5), pts: TM.map((t, i) => [t, g.depressed.prediction[i]]) }, { name: 'control, revised model', color: C(2), pts: TM.map((t, i) => [t, g.control.prediction[i]]) }], hlines: [{ y: 0 }] });
});
const redrawHeat = chart('#ngHeat', host => {
  const ow = +$('#owSel').value, gs = [0, 1, 2, 4], ns = [0, .5, .75, 1, 1.25], get = (g, n) => R.sweep.find(s => s.g === g && s.noise === n && s.other_word === ow);
  heat(host, { xs: ns, ys: gs, z: gs.map(g => ns.map(n => get(g, n))), cell: 34, ml: 50, xlabel: 'noise (× original)', ylabel: 'gain g', yfmt: v => 'g ' + v, xfmt: v => f2(v), label: 'Late error by noise and gain',
    fill: v => mix(C(5), Math.min(1, v.late / .2) * .85 + .05), text: v => f2(v.late, 3),
    tip: (n, g, v) => `<div class="th">g ${g}, noise ${f2(n)}</div><div>last three scans: <b>${f2(v.late, 3)}</b></div><div>all scans: ${f2(v.full, 3)}</div><div>scale β: ${f2(v.scale, 2)}${v.scale === 0 ? ' (no trial-locked response)' : ''}</div>` });
});
function hrfTable() {
  const ow = +$('#owSel').value, rows = [];
  [5, 6, 7].forEach(peak => [false, true].forEach(sm => {
    const a = R.hrf_cases.find(c => c.g === 0 && c.other_word === ow && c.peak === peak && c.smooth === sm), b = R.hrf_cases.find(c => c.g === 2 && c.other_word === ow && c.peak === peak && c.smooth === sm);
    const v = [a.late, b.late, a.brief_late, a.decay_late], best = Math.min(...v);
    rows.push({ c: [peak + ' s', sm ? 'yes' : 'no'].concat(v.map(x => x === best ? `<b>${f2(x, 3)}</b>` : f2(x, 3))) });
  }));
  table('#hrfTable', ['Kernel peak', 'Temporal filter', { t: 'Original', n: 1 }, { t: 'Revised', n: 1 }, { t: 'Brief', n: 1 }, { t: 'Decay', n: 1 }], rows);
}
['owSel', 'hemiSel'].forEach(id => $('#' + id).addEventListener('change', () => { redraw07(); redrawGrp(); redrawHeat(); hrfTable(); }));
hrfTable();

// Siegle 2002
chart('#s02Chart', host => {
  const T = D.transfer, r = T.timing['0'], t = T.times;
  plot(host, { h: 270, x: [-2, 28], y: [-.12, .32], xlabel: 'seconds after the word (scan midpoints)', ylabel: '% signal, depressed − control', xname: 't', label: 'Siegle 2002 contrast and predictions',
    series: [{ name: 'observed (digitized)', color: 'var(--foreground)', dots: true, width: 1, pts: t.map((x, i) => [x, T.targets.negative.contrast[i]]) }]
      .concat(MOD.map(([k, name, color]) => ({ name, color, pts: t.map((x, i) => [x, r[k].prediction[i]]), width: k === 'revised' ? 2.6 : 1.8 }))),
    spans: [{ a: 13, b: 28, color: C(4) }], hlines: [{ y: 0 }] });
});

{
  const T = D.transfer, r = T.timing['0'], z = T.other075;
  $('#s02Text').innerHTML = `The observed difference grows late, to a mean of +${f2(T.observed.late, 3)} over the last three scans. No candidate reproduces it. The revised model (${f2(r.revised.late, 3)}), the brief response (${f2(r.brief.late, 3)}) and the decay model (${f2(r.decay.late, 3)}) all predict about zero there. The original circuit, carrying the scale it needed for the 2007 curve, stays high and predicts +${f2(r.original.late, 2)}, more than four times too much; with input on other words its fitted scale is zero and it predicts no difference at all. The late rise has its own problems: it spans a second task, it comes from 17 people, and the positive-word contrast rises late as well. It is still direct evidence against a model whose main feature is recovery within seconds, and it does not rescue the original.`;
  const tm = D.timing, names = ['brief', 'decay', 'revised', 'original'];
  table('#timingTable', ['Assumed scan time', { t: 'Brief', n: 1 }, { t: 'Decay', n: 1 }, { t: 'Revised', n: 1 }, { t: 'Original', n: 1 }],
    tm.map(x => { const best = Math.min(...names.map(k => x[k])); return { hl: x.shift === 0, c: [x.shift === 0 ? 'midpoint of the scan (used above)' : `${x.shift < 0 ? 'start' : 'end'} of the scan (${x.shift > 0 ? '+' : '−'}.75 s)`].concat(names.map(k => x[k] === best ? `<b>${f2(x[k], 3)}</b>` : f2(x[k], 3))) }; }));
  const late = tm.find(x => x.shift > 0), flips = late.revised < late.brief;
  $('#timingText').innerHTML = `Late-scan error when every scan time moves by half a scan, no input on other words, 48 simulated runs per group. The amygdala slice could have been acquired anywhere within the 1.5 s scan. ` + (flips ? `With scans taken at the end of the interval the revised circuit fits best, so the order of the top candidates is not robust. The original circuit stays last in every case.` : `The brief response fits best in every case and the original circuit stays last.`);
  $('#sumTiming').innerHTML = flips ? ', and moving the assumed scan time half a scan later reverses their order' : '';
}

// 8. Mood
chart('#moodChart', host => {
  const c = D.mood.curves, S = (k, name, color) => ({ name, color, dots: true, pts: c[k].seconds_after_last_loss_block_rating.map((t, i) => [t, c[k].deficit_mean[i]]), band: c[k].seconds_after_last_loss_block_rating.map((t, i) => [t, c[k].ci95_lo[i], c[k].ci95_hi[i]]) });
  plot(host, { h: 260, x: [40, 560], y: [-.05, .32], xlabel: 'seconds after the last rating of the loss block', ylabel: 'mood deficit (0 to 1 scale)', xname: 't', label: 'Mood recovery by group',
    series: [S('MDD', `depressed, n = ${D.mood.n.MDD}`, C(5)), S('HV', `healthy, n = ${D.mood.n.HV}`, C(2))], hlines: [{ y: 0, label: 'own baseline' }] });
});
const HM = [['base_carry', 'carry last rating forward'], ['base_block1_mean', 'own block-1 mean'], ['single_indiv', 'one integrator, per participant'], ['single_sharedtau', 'one integrator, shared τ'], ['two_tau_indiv', 'two time constants, per participant'], ['two_tau_sharedtau', 'two time constants, shared τ'], ['asymmetric_indiv', 'gain and loss weights, per participant'], ['asymmetric_sharedtau', 'gain and loss weights, shared τ']];
const redrawHeld = chart('#heldChart', host => {
  const g = $('#moodGrp').value;
  dots(host, { x: [.05, .33], xlabel: 'held-out error in the recovery block (RMSE)', ml: 250, label: 'Held-out error by model',
    rows: HM.map(([k, name]) => { const r = D.heldout.models[k].groups[g].rmse; return { label: name, v: r[0], lo: r[1], hi: r[2], color: k.startsWith('base') ? 'var(--muted-foreground)' : k.startsWith('single') ? C(1) : k.startsWith('two') ? C(4) : C(3), strong: k === 'single_indiv' }; }) });
});
$('#moodGrp').addEventListener('change', redrawHeld);
{
  const iv = (a, k = 3) => `${f2(a[0], k)} [${f2(a[1], k)}, ${f2(a[2], k)}]`, m = D.heldout.models, p = D.heldout.tau;
  table('#heldTable', ['Model', { t: 'Depressed − healthy, error', n: 1 }, { t: 'Minus one integrator, all', n: 1 }, { t: 'Late residual, all', n: 1 }],
    HM.map(([k, name]) => ({ hl: k === 'single_indiv', c: [name, iv(m[k].mdd_minus_hv.rmse), m[k].vs_single ? iv(m[k].vs_single) : (k.startsWith('single') ? 'reference' : ''), iv(m[k].groups.ALL.late3_resid)] }))  );
  $('#tauText').innerHTML = `Differences are paired across participants, with 95% bootstrap intervals; negative means lower error than one integrator. The late residual is observed minus forecast over the last three ratings. Group-level time constant of the one integrator: depressed <b>${Math.round(p.MDD[0])} s</b> [${Math.round(p.MDD[1])}, ${Math.round(p.MDD[2])}], healthy <b>${Math.round(p.HV[0])} s</b> [${Math.round(p.HV[1])}, ${Math.round(p.HV[2])}], ratio ${f2(Math.pow(10, p.ratio[0]), 1)} [${f2(Math.pow(10, p.ratio[1]), 1)}, ${f2(Math.pow(10, p.ratio[2]), 1)}]. <span class="tag ok">participant data</span>`;
}

// 9. Slow loop
chart('#slowChart', host => {
  const s = D.extras.slow;
  plot(host, { h: 230, x: [0, .6], y: [.6, 1.4], xlabel: 'coupling α', ylabel: 'loop multiplier ρ + α·dB/dz', xname: 'α', label: 'Slow loop multiplier',
    series: [{ name: 'central slope', color: C(1), pts: s.alphas.map((a, i) => [a, s.multiplier_central[i]]) }, { name: 'steepest sampled secant', color: C(3), dash: true, pts: s.alphas.map((a, i) => [a, s.multiplier_secant[i]]) }],
    hlines: [{ y: 1, label: 'runaway above 1' }], vlines: [{ x: s.alpha_used, label: 'value first tried' }, { x: s.critical_alpha.central, label: 'critical', left: true }], spans: [{ a: s.critical_alpha.central_interval[0], b: s.critical_alpha.central_interval[1] }] });
});
