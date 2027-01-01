"""Draw the report figures from results/*.json. Nothing is simulated or refitted here.

    ./run figures.py            # all seven
    ./run figures.py alerts     # only the named ones

Shapes come from report.py, so these figures and report.html read the same numbers.
Writes PDF and PNG to figures/sim/.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

import report as R  # noqa: E402

OUT = Path(__file__).resolve().parent / 'figures' / 'sim'
WIDTH = 7.2

# Palette and rcParams copied from ../bpd/simulations/style.py.
HEALTHY = "#2a78d6"
BD = "#eb6834"
AQUA = "#1baf7a"
EXTRA = "#6250d6"
RED = "#d64550"
AMBER = "#e0a100"
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#8a8984"
GRID = "#e6e5e1"
BAND = "#e7e5df"
NAVY = "#104281"

plt.rcParams.update({
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "font.size": 8.5,
    "axes.titlesize": 9,
    "axes.titleweight": "bold",
    "axes.titlelocation": "left",
    "axes.labelsize": 8.5,
    "axes.labelcolor": INK_2,
    "axes.edgecolor": MUTED,
    "axes.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.linewidth": 0.5,
    "xtick.color": INK_2,
    "ytick.color": INK_2,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "lines.linewidth": 1.5,
    "lines.markersize": 5,
    "legend.fontsize": 7.5,
    "legend.frameon": False,
    "text.color": INK,
    "axes.axisbelow": True,
})

# One colour and one marker per model group, in every figure: key -> (colour, marker, words).
GROUP = {
    'circuit': (HEALTHY, 'o', 'Through the circuit'),
    'direct': (BD, 's', 'Recovery, no circuit'),
    'spells': (AQUA, '^', 'Spells'),
    'cycle': (EXTRA, 'D', '49-day cycle'),
    'stat': (MUTED, 'v', 'Statistical rule'),
}
# Tracking rows say what a predictor sees, not which model it is, so they use other colours.
SEES = {
    'stat': (AMBER, 'v', 'Labels or ratings only'),
    'circuit': (RED, 'o', 'Scans only'),
    'direct': (NAVY, 's', 'Labels and scans'),
    'cycle': (INK, 'D', 'Hidden state, unattainable'),
}
D_COLOR, M_COLOR = NAVY, RED


def panel(ax, letter, title='', x=None):
    """Panel letter and title; x (axes fraction) moves it left over the row labels."""
    text = f'({letter}) {title}'.strip()
    if x is None:
        ax.set_title(text, loc='left', fontsize=9, fontweight='bold', color=INK)
    else:
        ax.annotate(text, (x, 1), xytext=(0, 5), xycoords='axes fraction', textcoords='offset points',
                    fontsize=9, fontweight='bold', color=INK, ha='left', va='bottom', annotation_clip=False)


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ('pdf', 'png'):
        fig.savefig(OUT / f'{name}.{ext}', bbox_inches='tight', dpi=300)
    plt.close(fig)
    print(f'figures/sim/{name}.pdf and .png')


def key_legend(fig, groups, y, ncol=5):
    fig.legend(handles=[Line2D([], [], color=c, marker=m, ls='', label=t) for c, m, t in groups],
               loc='upper center', bbox_to_anchor=(.5, y), ncol=ncol, handletextpad=.3, columnspacing=1.6)


def dot_rows(ax, rows, groups):
    """rows: (label, value, lo, hi, group), first at the top; lo and hi may be None."""
    for i, (_, v, lo, hi, g) in enumerate(rows):
        color, marker, _ = groups[g]
        if lo is not None:
            ax.plot([lo, hi], [i, i], color=color, lw=1.6, solid_capstyle='butt')
        ax.plot(v, i, marker, color=color, ms=4.8, mec='white', mew=.5, zorder=3)
    ax.set_yticks(range(len(rows)), [row[0] for row in rows])
    ax.set_ylim(len(rows)-.4, -.6)
    ax.tick_params(axis='y', length=0)
    ax.spines['left'].set_visible(False)


def circuit():
    c = R.circuit_data(R.load('circuit'))
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 2.35), layout='constrained',
                             gridspec_kw=dict(width_ratios=[1, 1, 1.35]))
    cmap = LinearSegmentedColormap.from_list('manic', ['#fbfaf8', '#efa9a5', RED, '#6d1420'])
    half = (c['grid'][1]-c['grid'][0])/2
    for ax, key, letter in zip(axes, ('original', 'revised'), 'ab'):
        im = ax.imshow(c['surfaces'][key]['M'], origin='lower', cmap=cmap, vmin=0, vmax=1,
                       extent=(-half, 1+half, -half, 1+half))
        ax.grid(False)
        ax.set(xticks=[0, .5, 1], yticks=[0, .5, 1], xlabel='Activation drive a')
        panel(ax, letter, f'{key.capitalize()} circuit')
    axes[0].set_ylabel('Depressive drive d')
    axes[1].set_yticklabels([])
    bar = fig.colorbar(im, ax=axes[1], shrink=.8, pad=.03, ticks=[0, .5, 1])
    bar.set_label('Manic output M')
    bar.outline.set_visible(False)
    ax = axes[2]
    levels = sorted(c['levels'], key=lambda q: q['b'])
    b = [q['b'] for q in levels]
    # The stored percentiles are of the signed readout; M itself is clipped to [0, 1].
    band = np.clip([q['band'] for q in levels], 0, 1)
    ax.fill_between(b, band[:, 0], band[:, 2], color=M_COLOR, alpha=.18, lw=0)
    ax.plot(b, band[:, 1], color=M_COLOR)
    ax.axhline(.5, color=INK_2, lw=.8, ls='--')
    chosen = min(levels, key=lambda q: abs(q['b']-c['brake']))
    ax.plot(chosen['b'], chosen['band'][1], 'o', color=INK, ms=5.5, zorder=4)
    ax.set_ylim(-.03, 1.03)
    ax.annotate(f"chosen {c['brake']:g}", (chosen['b'], chosen['band'][1]), xytext=(-9, 1), textcoords='offset points',
                ha='right', va='center', fontsize=7.5)
    ax.set(xlim=(1.02, -.02), xticks=[1, .75, .5, .25, 0], xlabel='Brake factor (1 = original)',
           ylabel='M with both drives at 1')
    panel(ax, 'c', 'Weakening the brakes')
    save(fig, 'circuit')


def forecasts():
    fc = R.forecast_data(R.load('forecasts'))
    n = len(fc['1']['rows'])
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, .6+.175*n), layout='constrained')
    for ax, h, letter, title in zip(axes, '13', 'ab', ('Next day', 'Three days ahead')):
        rows = sorted(fc[h]['rows'], key=lambda q: q['rmse'])
        dot_rows(ax, [(q['label'], q['rmse'], None, None, q['group']) for q in rows], GROUP)
        ax.tick_params(axis='y', labelsize=7)
        ax.margins(x=.08)
        for i, q in enumerate(rows):
            ax.annotate(f"{q['rmse']:.2f}", (q['rmse'], i), xytext=(5, 0), textcoords='offset points',
                        va='center', fontsize=6, color=INK_2)
        lo, hi = rows[0]['rmse'], rows[-1]['rmse']
        ax.set_xlim(lo-.07*(hi-lo), hi+.24*(hi-lo))
        ax.set_xlabel('Point error, % of scale range\n(axis does not start at zero)', fontsize=7.5)
        panel(ax, letter, title)
    key_legend(fig, GROUP.values(), 0)
    save(fig, 'forecasts')


def calibration():
    cal = R.calibration_data(R.load('calibration'))
    fig, axes = plt.subplots(2, 3, figsize=(WIDTH, 3.9), layout='constrained')
    groups = ['circuit', 'direct', 'cycle', 'cycle', 'cycle']
    for i, (ax, c) in enumerate(zip(axes.flat, cal['contrasts'].values())):
        mean, lo, hi = c['observed']
        ax.axvspan(lo, hi, color=BAND, lw=0, zorder=0)
        ax.axvline(0, color=MUTED, lw=.6, zorder=1)
        ax.axvline(mean, color=INK, lw=1.3, zorder=2)
        dot_rows(ax, [(t['label'], t['q'][2], t['q'][0], t['q'][4], g) for t, g in zip(c['truths'], groups)], GROUP)
        ax.grid(axis='y', visible=False)
        ax.locator_params(axis='x', nbins=4)
        if i % 3:
            ax.set_yticklabels([])
        panel(ax, 'abcde'[i], c['label'].replace(' minus ', ' minus\n', 1))
        ax.title.set_fontsize(8)
    fig.supxlabel('Difference in next-day log loss, nats per person-day', fontsize=8.5, color=INK_2)
    axes[1, 2].axis('off')
    axes[1, 2].legend(handles=[
        Line2D([], [], color=INK, lw=1.3, label='Diaries, mean'),
        Patch(color=BAND, label='Diaries, 95% interval'),
        Line2D([], [], color=MUTED, lw=.6, label='No difference'),
        Line2D([], [], color=INK_2, marker='o', lw=1.6, label='Simulated cohorts,\nmedian and middle 95%')],
        loc='center left', title='In every panel', alignment='left', title_fontsize=8)
    save(fig, 'calibration')


def alerts():
    a = R.alert_data(R.load('alerts'))[0]
    keys = ['recovery', 'matched', 'phase', 'duration', 'ordinal', 'logistic', 'historical']
    parts = [('Caught', INK_2, None), ('Missed', '#d3d1ca', '////'), ('False alarm', AMBER, None)]
    fig, axes = plt.subplots(2, 2, figsize=(WIDTH, 4.1), layout='constrained')
    for i, (ax, (target, scope)) in enumerate(zip(axes.flat, [('D', 'risk'), ('D', 'all'), ('M', 'risk'), ('M', 'all')])):
        T = a['targets'][target]
        rows = [(R.LABELS[k][0], T['models'][k][scope]['0.2']) for k in keys if T['models'][k][scope]]
        if scope == 'all':
            rows.append(("Carry today's status forward", T['carry']))
        top = max(sum(c[:3]) for _, c in rows)
        for y, (_, (tp, fp, fn, *_)) in enumerate(rows):
            left = 0
            for v, (_, color, hatch) in zip((tp, fn, fp), parts):
                ax.barh(y, v, left=left, height=.66, color=color, hatch=hatch, edgecolor='white', lw=.5)
                left += v
            ax.text(left+.02*top, y, f'{tp} / {fn} / {fp}', va='center', fontsize=6.5, color=INK_2)
        ax.set_yticks(range(len(rows)), [label for label, _ in rows], fontsize=7)
        ax.set_ylim(len(rows)-.5, -.5)
        ax.set_xlim(0, top*1.33)
        ax.grid(axis='y', visible=False)
        ax.tick_params(axis='y', length=0)
        ax.locator_params(axis='x', nbins=5, integer=True)
        panel(ax, 'abcd'[i], f"{dict(D='Depression', M='Mania')[target]}, {'new crossings' if scope == 'risk' else 'all days'}")
        if i > 1:
            ax.set_xlabel('Person-days')
    fig.legend(handles=[Patch(facecolor=c, hatch=h, edgecolor='white', label=t) for t, c, h in parts],
               loc='upper center', bbox_to_anchor=(.5, 0), ncol=3,
               title='Numbers beside each bar: caught / missed / false alarm', title_fontsize=7.5)
    save(fig, 'alerts')


def courses():
    data = R.course_data(R.load('courses'))['families']
    cut = R.alert_data(R.load('alerts'))[0]['cut'][0]
    style = {'phase': ('cycle', '-'), 'hybrid': ('cycle', (0, (4, 1.5))), 'recovery': ('circuit', '-'),
             'matched': ('direct', (0, (4, 1.5))), 'duration': ('spells', '-'), 'memoryless': ('spells', (0, (1.2, 1.2)))}
    fig = plt.figure(figsize=(WIDTH, 4.9), layout='constrained')
    grid = fig.add_gridspec(3, 2, height_ratios=[1.35, .2, 1])
    first = None
    for i, (margin, title) in enumerate((('pooled', 'One shared score distribution'),
                                         ('personal', 'Personal score distributions'))):
        ax = first = fig.add_subplot(grid[0, i], sharey=first)
        for key, (group, ls) in style.items():
            row = next(w for w in data[key][margin] if w['cut'][0] == cut and w['quiet'] == 8)
            s = row['s'][:53]
            if s:
                ax.step(range(len(s)), [1, *s[1:]], where='post', color=GROUP[group][0], ls=ls,
                        label=data[key]['label'])
        ax.plot([5, 13, 38], [.75, .5, .25], 'o', mfc='white', mec=INK, mew=1.2, ms=6, zorder=5, clip_on=False)
        ax.annotate('Solomon 2010', (38, .25), xytext=(0, 7), textcoords='offset points', ha='center', fontsize=7.5)
        ax.set(xlim=(0, 52), ylim=(0, 1.02), xticks=[0, 13, 26, 39, 52], yticks=[0, .25, .5, .75, 1],
               xlabel='Weeks since the spell began')
        ax.yaxis.set_major_formatter(lambda v, _: f'{100*v:.0f}%')
        panel(ax, 'ab'[i], title)
        if i == 0:
            ax.set_ylabel('Spells still going')
        else:
            ax.tick_params(labelleft=False)
    key = fig.add_subplot(grid[1, :])
    key.axis('off')
    key.legend(*first.get_legend_handles_labels(), loc='center', ncol=3, handlelength=2.6)
    ax = fig.add_subplot(grid[2, :])
    ex = data['recovery']
    rates, scores = np.array(ex['rates'], float), np.array(ex['measured'], float)/[42, 30]
    days = np.arange(len(rates))
    for j, (color, marker, ls, name) in enumerate(((D_COLOR, 'o', '-', 'Depressive D'), (M_COLOR, '^', (0, (4, 1)), 'Manic M'))):
        ax.plot(days, rates[:, j], color=color, ls=ls, lw=1.2, label=f'{name}, output')
        ax.plot(days, scores[:, j], marker, color=color, ms=2.4, alpha=.5, mew=0, label=f'{name}, score')
    ax.set(xlim=(0, len(rates)-1), ylim=(-.03, 1.03), yticks=[0, .5, 1], xticks=range(0, 181, 30), xlabel='Day',
           ylabel='Share of full range')
    panel(ax, 'c', 'Example course, recovery through the circuit')
    fig.legend(*ax.get_legend_handles_labels(), loc='outside lower center', ncol=4, handlelength=2, columnspacing=1.6)
    save(fig, 'courses')


def identifiability():
    d = R.load('discrimination')
    short = {'phase': '49-day\ncycle', 'hybrid': 'Cycle +\npressure', 'recovery': 'Recovery,\ncircuit',
             'matched': 'Recovery,\nno circuit', 'duration': 'Duration-\naware', 'memoryless': 'Memory-\nless'}
    names = d['names']
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.5), layout='constrained')
    cmap = LinearSegmentedColormap.from_list('count', ['#ffffff', '#c9c6bd'])
    for ax, days, letter in zip(axes, ('42', '365'), 'ab'):
        m = np.array([d['counts'][k][days] for k in names])
        ax.imshow(m/m.sum(1, keepdims=True), cmap=cmap, vmin=0, vmax=1)
        for i, row in enumerate(m):
            for j, v in enumerate(row):
                ax.text(j, i, v, ha='center', va='center', fontsize=8.5, color=INK if v else MUTED,
                        fontweight='bold' if i == j else 'normal')
            ax.add_patch(Rectangle((i-.47, i-.47), .94, .94, fill=False, ec=HEALTHY, lw=1.6))
        ax.grid(False)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, labelsize=6.5)
        ax.set_xticks(range(len(names)), [short[k] for k in names])
        ax.set_yticks(range(len(names)), [short[k] for k in names] if days == '42' else [])
        ax.set_xlabel('Selected model')
        panel(ax, letter, f'{days} days')
    axes[0].set_ylabel('Generating model')
    save(fig, 'identifiability')


def tracking():
    t = R.tracking_data(R.load('tracking'))
    specs = [('now', 'Current state', 'Correct, %'), ('ahead', 'State in three days', 'Correct, %'),
             ('onset', 'Onset within three days', 'Area under the curve (0.5 = chance)')]
    fig, axes = plt.subplots(3, 1, figsize=(WIDTH*.86, 5.9), layout='constrained',
                             gridspec_kw=dict(height_ratios=[len(t[k]['rows']) for k, *_ in specs]))
    for ax, (key, title, xlabel), letter in zip(axes, specs, 'abc'):
        block = t[key]
        dot_rows(ax, block['rows'], SEES)
        span = block['max']-block['min']
        ax.set_xlim(block['min'], block['max']+.1*span)
        ax.set_xticks(np.arange(block['min'], block['max']+span/100, span/(5 if key == 'onset' else 6)))
        for i, (_, v, lo, hi, _) in enumerate(block['rows']):
            ax.text(1, i, f"{v:.{2 if key == 'onset' else 0}f}", transform=ax.get_yaxis_transform(), va='center',
                    ha='right', fontsize=7, color=INK_2)
        ax.set_xlabel(xlabel)
        panel(ax, letter, title)
    key_legend(fig, SEES.values(), 0, 4)
    save(fig, 'tracking')


FIGURES = dict(circuit=circuit, forecasts=forecasts, calibration=calibration, alerts=alerts, courses=courses,
               identifiability=identifiability, tracking=tracking)

if __name__ == '__main__':
    for name in sys.argv[1:] or FIGURES:
        FIGURES[name]()
