"""Small SVG helpers for the walkthrough: circuit diagrams with routed edges, and a log-time chart."""

import math
from html import escape

BOX_H = 38


def box_w(label):
    return max(92, int(7.6 * len(label)) + 26)


def _clip(cx, cy, tx, ty, w, h):
    """Point where the ray from the box centre (cx, cy) towards (tx, ty) leaves a w x h box."""
    dx, dy = tx - cx, ty - cy
    if dx == 0 and dy == 0:
        return cx, cy
    sx = (w / 2) / abs(dx) if dx else math.inf
    sy = (h / 2) / abs(dy) if dy else math.inf
    s = min(sx, sy)
    return cx + dx * s, cy + dy * s


def _rect_dist(px, py, x, y, w, h):
    dx = max(abs(px - x) - w / 2, 0)
    dy = max(abs(py - y) - h / 2, 0)
    return math.hypot(dx, dy)


def _route(a, b, others, paired):
    """Choose the bend of a quadratic edge from a to b that keeps clear of the other boxes.

    a, b: (x, y, w, h). Returns (start, control, end). Paired edges always bend to their left so a two-way pair
    separates into a lens.
    """
    (x0, y0, w0, h0), (x1, y1, w1, h1) = a, b
    L = math.hypot(x1 - x0, y1 - y0)
    nx, ny = -(y1 - y0) / L, (x1 - x0) / L
    cands = [0.12, 0.22, 0.32] if paired else [0.0, 0.12, -0.12, 0.22, -0.22, 0.32, -0.32]
    best = None
    for k in cands:
        bend = k * L + (14 if paired else 0)
        cx, cy = (x0 + x1) / 2 + nx * bend, (y0 + y1) / 2 + ny * bend
        clear = math.inf
        for i in range(3, 18):
            t = i / 20
            px = (1 - t) ** 2 * x0 + 2 * (1 - t) * t * cx + t ** 2 * x1
            py = (1 - t) ** 2 * y0 + 2 * (1 - t) * t * cy + t ** 2 * y1
            for (ox, oy, ow, oh) in others:
                clear = min(clear, _rect_dist(px, py, ox, oy, ow + 8, oh + 8))
        if best is None or (clear >= 12 and best[0] < 12) or (clear < 12 and best[0] < 12 and clear > best[0]):
            best = (clear, cx, cy)
        if clear >= 12:
            break
    _, cx, cy = best
    s = _clip(x0, y0, cx, cy, w0 + 6, h0 + 6)
    e = _clip(x1, y1, cx, cy, w1 + 12, h1 + 12)
    return s, (cx, cy), e


def circuit(nodes, edges, width, height, groups, title, legend_extra=()):
    """nodes: key -> (label, x, y, group, tooltip). edges: (src, tgt, kind, weight, note).

    kind: "exc" (arrow), "inh" (tee), "mod" / "slow" (dashed arrow: neuromodulatory or slow input).
    """
    geo = {k: (x, y, box_w(lab), BOX_H) for k, (lab, x, y, *_) in nodes.items()}
    pairs = {(s, t) for s, t, *_ in edges}
    uid = abs(hash(title)) % 10000
    out = [f'<svg viewBox="0 0 {width} {height}" class="circuit" role="img" aria-label="{escape(title)}">',
           '<defs>',
           f'<marker id="ah{uid}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6.5" markerHeight="6.5" '
           'orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="m-exc"/></marker>',
           f'<marker id="ahm{uid}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6.5" markerHeight="6.5" '
           'orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="m-mod"/></marker>',
           f'<marker id="tee{uid}" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="9" '
           'orient="auto"><rect x="6" y="0" width="3" height="10" class="m-inh"/></marker>',
           '</defs>']
    for src, tgt, kind, w, note in edges:
        others = [g for k, g in geo.items() if k not in (src, tgt)]
        (sx, sy), (cx, cy), (ex, ey) = _route(geo[src], geo[tgt], others, (tgt, src) in pairs)
        sw = 1.6 if kind in ("mod", "slow") else 0.9 + 1.4 * min(w, 1.5)
        marker = {"exc": "ah", "inh": "tee", "mod": "ahm", "slow": "ahm"}[kind] + str(uid)
        verb = "inhibits" if kind == "inh" else ("modulates" if kind == "mod" else "drives")
        tip = f"{nodes[src][0]} → {nodes[tgt][0]}: {verb}" + (f", weight {w:g}" if w else "") + (
            f" ({note})" if note else "")
        out.append(f'<path d="M{sx:.1f},{sy:.1f} Q{cx:.1f},{cy:.1f} {ex:.1f},{ey:.1f}" class="e-{kind}" fill="none" '
                   f'stroke-width="{sw:.2f}" marker-end="url(#{marker})"><title>{escape(tip)}</title></path>')
    for key, (label, x, y, group, tooltip) in nodes.items():
        _, _, bw, bh = geo[key]
        out.append(f'<g class="node g-{group}"><title>{escape(tooltip)}</title>'
                   f'<rect x="{x - bw / 2:.1f}" y="{y - bh / 2:.1f}" width="{bw}" height="{bh}" rx="8"/>'
                   f'<text x="{x:.1f}" y="{y + 4.5:.1f}" text-anchor="middle">{escape(label)}</text></g>')
    out.append('</svg>')
    leg = ['<div class="legend">']
    for g, name in groups:
        leg.append(f'<span><i class="sw g-{g}"></i>{escape(name)}</span>')
    leg.append('<span><svg width="30" height="10"><line x1="0" y1="5" x2="22" y2="5" class="e-exc" stroke-width="1.8"/>'
               '<path d="M20,1 L28,5 L20,9 z" class="m-exc"/></svg>excites</span>')
    leg.append('<span><svg width="30" height="10"><line x1="0" y1="5" x2="22" y2="5" class="e-inh" stroke-width="1.8"/>'
               '<rect x="22" y="0" width="3" height="10" class="m-inh"/></svg>inhibits</span>')
    for item in legend_extra:
        leg.append(item)
    leg.append('</div>')
    return "\n".join(out) + "\n" + "\n".join(leg)


# ---------------------------------------------------------------- log time axis
SEC = {"ms": 1e-3, "s": 1.0, "min": 60.0, "h": 3600.0, "d": 86400.0, "wk": 604800.0, "mo": 2.63e6, "yr": 3.156e7}


def timescales(rows, width=760, left=230, right=20, row_h=30, top=34):
    """rows: (label, lo_s, hi_s, kind, note) with kind 'model' or 'target', or a section header (label, None, ...)."""
    lo, hi = -3.3, 9.2
    pw = width - left - right

    def X(s):
        return left + (math.log10(s) - lo) / (hi - lo) * pw

    height = top + row_h * len(rows) + 16
    out = [f'<svg viewBox="0 0 {width} {height}" class="tscale" role="img" '
           f'aria-label="Time scales covered by each model and needed by each target">']
    ticks = [("1 ms", 1e-3), ("1 s", 1), ("1 min", 60), ("1 h", 3600), ("1 day", 86400),
             ("1 mo", 2.63e6), ("1 yr", 3.156e7), ("10 yr", 3.156e8)]
    for name, s in ticks:
        x = X(s)
        out.append(f'<line x1="{x:.1f}" y1="{top - 8}" x2="{x:.1f}" y2="{height - 12}" class="grid"/>')
        out.append(f'<text x="{x:.1f}" y="{top - 14}" text-anchor="middle" class="tick">{name}</text>')
    y = top
    for label, a, b, kind, note in rows:
        if a is None:
            out.append(f'<text x="8" y="{y + 19}" class="rowhead">{escape(label)}</text>')
            y += row_h
            continue
        out.append(f'<text x="{left - 10}" y="{y + 19}" text-anchor="end" class="rowlab">{escape(label)}</text>')
        x0, x1 = X(a), X(b)
        if kind == "target":  # open-ended: a marker at the minimum duration, dashed to the end of the axis
            x1 = width - right
            out.append(f'<g class="bar-target"><title>{escape(label)}: {escape(note)}</title>'
                       f'<line x1="{x0:.1f}" y1="{y + 15}" x2="{x1:.1f}" y2="{y + 15}"/>'
                       f'<rect x="{x0 - 5:.1f}" y="{y + 10}" width="10" height="10" rx="2" '
                       f'transform="rotate(45 {x0:.1f} {y + 15})"/></g>')
            out.append(f'<text x="{x0 - 10:.1f}" y="{y + 19}" class="note" text-anchor="end">{escape(note)}</text>')
            y += row_h
            continue
        out.append(f'<g class="bar-{kind}"><title>{escape(label)}: {escape(note)}</title>'
                   f'<rect x="{x0:.1f}" y="{y + 7}" width="{max(x1 - x0, 4):.1f}" height="16" rx="4"/></g>')
        if x1 + 6 < width - 170:
            out.append(f'<text x="{x1 + 6:.1f}" y="{y + 19}" class="note">{escape(note)}</text>')
        else:
            out.append(f'<text x="{x0 - 6:.1f}" y="{y + 19}" class="note" text-anchor="end">{escape(note)}</text>')
        y += row_h
    out.append('</svg>')
    return "\n".join(out)
