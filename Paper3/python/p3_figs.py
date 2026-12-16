"""
p3_figs -- every Paper 3 figure from the saved data (data/*.npz, data/*_summary.json).

Style as kd3_style / kd3_fig / kd3_save in kick_drift_stage3.m: one panel per figure
(picture tiles excepted), 760 x 520 px figure (7.6 x 5.2 in), PNG at 200 dpi plus PDF,
font 11, bold left title stating the finding, grey subtitle, grid #e6e6e6, ticks out,
no box, line width 1.8, no legend frame; colours from kd3_palette (annealed #257de0,
quenched #f47230, cosine #1b9e77, extra #7a4fd6, ink #191919, ink2 #666666, reference
#9c9c9c); ordered series use kd3_steps. A CSV with plain-word headers is written next to
every figure (data/csv/<name>.csv).

  python3 p3_figs.py            all figures whose data exist, then figures/ALL_FIGURES.png
  python3 p3_figs.py 3a 4b      only these
"""
import csv, json, os, sys, textwrap
import numpy as np

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, LogNorm, to_rgb
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', 'data')
FIGS = os.path.join(HERE, '..', 'figures')
CSVS = os.path.join(DATA, 'csv')
sys.path.insert(0, HERE)

FIG_W, FIG_H, DPI = 760, 520, 200
BLUE, ORANGE, GREEN, PURPLE = '#257de0', '#f47230', '#1b9e77', '#7a4fd6'
INK, INK2, GRAY, GRID = '#191919', '#666666', '#9c9c9c', '#e6e6e6'
MODE = dict(annealed=BLUE, quenched=ORANGE, cosine=GREEN)
NAME = dict(annealed='fresh kick (annealed)', quenched='repeated kick (quenched)', cosine='sine kick (cosine)')
EB = '±2 SE'

plt.rcParams.update({
    'font.family': ['Liberation Sans', 'DejaVu Sans'], 'font.size': 11,
    'axes.linewidth': 0.8, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'axes.labelsize': 12.1,
    'xtick.color': INK2, 'ytick.color': INK2, 'xtick.labelcolor': INK2, 'ytick.labelcolor': INK2,
    'xtick.direction': 'out', 'ytick.direction': 'out',
    'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6, 'axes.axisbelow': True,
    'axes.spines.top': False, 'axes.spines.right': False,
    'lines.linewidth': 1.8, 'lines.markersize': 6,
    'legend.frameon': False, 'legend.fontsize': 10,
    'errorbar.capsize': 4, 'text.color': INK,
    'savefig.facecolor': 'white', 'figure.facecolor': 'white',
    'pdf.fonttype': 42,
})


# ------------------------------------------------------------------ helpers
def ramp(stops, n):
    P = np.array([to_rgb(s) for s in stops])
    if n == 1:
        return [tuple(P[-1])]
    t = np.linspace(0, 1, len(stops)); u = np.linspace(0, 1, n)
    return [tuple(np.interp(v, t, P[:, i]) for i in range(3)) for v in u]


def steps(n):
    return ramp(['#9ecae1', '#6baed6', '#4292c6', '#2171b5', '#08519c', '#08306b'], n)


def blues_cmap(trim=False):
    s = ['#f7fbff', '#deebf7', '#c6dbef', '#9ecae1', '#6baed6', '#4292c6', '#2171b5', '#08519c', '#08306b']
    if trim: s = s[2:]
    return LinearSegmentedColormap.from_list('kd3_blues', s)


THR = {1.5: '#9ecae1', 2.0: '#257de0', 3.0: '#08306b'}     # kd3_palette C.thr


def tint(col, k):
    c = np.array(to_rgb(col))
    return tuple(1 - k * (1 - c))


def load(tag):
    f = os.path.join(DATA, tag + '_summary.json')
    if not os.path.exists(f):
        return None, None
    s = json.load(open(f))
    z = os.path.join(DATA, tag + '.npz')
    return s, (np.load(z, allow_pickle=True) if os.path.exists(z) else None)


def wrap(s, n):
    return '\n'.join(textwrap.wrap(s, n)) if s else ''


def fig(title, sub=None, note=None, left=0.105, right=0.97, bottom=None, top_gap=0.045):
    """One panel. Title (bold, ink) and subtitle (ink2) left-aligned on the axes' left edge;
    bottom note (seeds, error bars, what is not drawn) in ink2."""
    f = plt.figure(figsize=(FIG_W / 100, FIG_H / 100))
    t = wrap(title, 78); s = wrap(sub, 100); n = wrap(note, 112)
    nt = t.count('\n') + 1; ns = (s.count('\n') + 1) if s else 0; nn = (n.count('\n') + 1) if n else 0
    y = 0.975
    f.text(left - 0.04, y, t, ha='left', va='top', fontsize=12.1, fontweight='bold', color=INK)
    y -= 0.047 * nt
    if s:
        f.text(left - 0.04, y, s, ha='left', va='top', fontsize=10, color=INK2)
        y -= 0.040 * ns
    if n:
        f.text(left - 0.04, 0.012, n, ha='left', va='bottom', fontsize=9, color=INK2)
    b = bottom if bottom is not None else 0.115 + 0.034 * nn
    ax = f.add_axes([left, b, right - left, y - top_gap - b])
    return f, ax


def save(f, name, header=None, rows=None):
    os.makedirs(FIGS, exist_ok=True)
    p = os.path.join(FIGS, name)
    f.savefig(p + '.png', dpi=DPI)
    f.savefig(p + '.pdf')
    plt.close(f)
    if header is not None:
        os.makedirs(CSVS, exist_ok=True)
        with open(os.path.join(CSVS, name + '.csv'), 'w', newline='') as fh:
            w = csv.writer(fh)
            w.writerow(header)
            for r in rows:
                w.writerow(['' if (isinstance(v, float) and not np.isfinite(v)) else
                            (('%.6g' % v) if isinstance(v, (float, np.floating)) else v) for v in r])
    print('  wrote', name)


def eb(ax, x, m, s, col, lab=None, ls='-', mk='o', mfc=None, log=False, zorder=3, ms=6, lw=1.8):
    """Mean +- 2 SE; on log axes, points within 2 SE of zero are not drawn."""
    x = np.asarray(x, float); m = np.asarray(m, float); s = np.asarray(s, float)
    ok = np.isfinite(m) & np.isfinite(s)
    if log:
        ok &= (m > 2 * s) & (m > 0)
    if not ok.any():
        return None
    lo = np.minimum(2 * s[ok], m[ok] * 0.999) if log else 2 * s[ok]
    h = ax.errorbar(x[ok], m[ok], yerr=[lo, 2 * s[ok]], color=col, ls=ls, marker=mk, ms=ms, lw=lw,
                    mfc=mfc if mfc is not None else col, mec=col, elinewidth=1.2, capsize=4, label=lab, zorder=zorder)
    return h


def plain_log(ax, axis='y'):
    """Plain numbers (0.01, 0.1, 1, 10) on a log axis instead of powers of ten."""
    from matplotlib.ticker import FuncFormatter, LogLocator
    fm = FuncFormatter(lambda v, p: ('%g' % v) if v >= 1e-4 else ('%.0e' % v))
    a = ax.yaxis if axis == 'y' else ax.xaxis
    a.set_major_locator(LogLocator(base=10, numticks=12)); a.set_major_formatter(fm)


def mns(v, fmt='%.2f'):
    """Number with a true minus sign."""
    return (fmt % v).replace('-', '−')


def pct(v, d=1):
    return ('%.' + str(d) + 'f%%') % (100 * v)


def mean_se(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return (float(v.mean()), float(v.std(ddof=1) / np.sqrt(v.size))) if v.size > 1 else (float(v.mean()) if v.size else np.nan, np.nan)


# ------------------------------------------------------------------ derived numbers (refits)
def fit_rate(Ms, means, ses, weighted=True):
    Ms = np.asarray(Ms, float); means = np.asarray(means); ses = np.asarray(ses)
    k = (means > 3 * ses) & (means > 0) & (Ms > 0)
    if k.sum() < 2:
        return np.nan, np.nan
    w = (means[k] / np.maximum(ses[k], 1e-30)) if weighted else None
    s = np.polyfit(Ms[k], np.log(means[k]), 1, w=w)
    return float(-s[0]), float(np.exp(s[1]))


def refit(sw, Ms, boot=2000, rs_seed=7):
    """The T4 / T7 fit both ways: weighted by mean/SE (p3_tests.fit_rate, the main result) and
    unweighted on ln(mean), with the same seed resampling."""
    S = np.array(sw['shares'], float); lam = np.array(sw['lam_seeds'], float)
    ip = [i for i, M in enumerate(Ms) if M > 0]; Mp = [Ms[i] for i in ip]
    out = {}
    for name, wt in (('weighted', True), ('unweighted', False)):
        m = np.nanmean(S, axis=1); s = np.nanstd(S, axis=1, ddof=1) / np.sqrt(np.isfinite(S).sum(axis=1))
        r, A = fit_rate(Mp, m[ip], s[ip], wt)
        rs = np.random.RandomState(rs_seed); rb = []; qb = []
        for _ in range(boot):
            J = rs.randint(0, S.shape[1], S.shape[1])
            Sb = S[:, J]; mb = np.nanmean(Sb, axis=1); sb = np.nanstd(Sb, axis=1, ddof=1) / np.sqrt(Sb.shape[1])
            rr, _ = fit_rate(Mp, mb[ip], sb[ip], wt); lm = np.nanmean(lam[J])
            rb.append(rr); qb.append(rr / lm)
        rb = np.array(rb); qb = np.array(qb)
        lamm = float(np.nanmean(lam))
        out[name] = dict(r=r, A=A, r_ci=np.nanpercentile(rb, [2.5, 97.5]).tolist(), ratio=r / lamm,
                         ratio_ci=np.nanpercentile(qb, [2.5, 97.5]).tolist(), lam=lamm)
    return out


def derived():
    """Numbers that the figures and REPORT use and that are not in the run summaries."""
    out = {}
    t4, _ = load('T4')
    if t4:
        out['T4'] = {g: refit(t4[g], t4['Ms']) for g in ('g1', 'g2')}
        S = np.array(t4['g1']['shares']); out['T4']['annealed_island_parcels_g1'] = (S[-1] * 230400).round().astype(int).tolist()
        S = np.array(t4['g2']['shares']); out['T4']['annealed_island_parcels_g2'] = (S[-1] * 230400).round().astype(int).tolist()
    t7, _ = load('T7')
    if t7:
        out['T7'] = [dict(kind=s['kind'], g=s['g'], lc=s['lc'], **refit(s, t7['Ms'])) for s in t7['sets']]
    json.dump(out, open(os.path.join(DATA, 'derived_summary.json'), 'w'), indent=1)
    return out


# ================================================================== T1
def f1a():
    s, z = load('T1')
    if s is None: return
    dp = z['dp0']; xs = z['xs0']; xu = z['xu0']
    f, ax = fig('Seed 0: the kick crosses zero going down at %d stable points, x* ≈ %s px'
                % (xs.size, ', '.join('%d' % round(v) for v in xs)),
                'repeated kick (quenched), seed 0, default strength; stable point: kick crosses zero going down '
                'with −4 < Tau × slope < 0',
                note='The same kick acts every cycle. Unstable point: kick crosses zero going up.')
    x = np.arange(dp.size)
    ax.axhline(0, color=GRAY, lw=1, ls='--', zorder=1)
    ax.plot(x, dp, color=ORANGE, lw=1.6, label='kick dp(x), ' + NAME['quenched'])
    ax.plot(xs, np.zeros_like(xs), 'o', color=PURPLE, ms=9, label='stable point (kick crosses zero going down)', zorder=4)
    ax.plot(xu, np.zeros_like(xu), 'o', mfc='white', mec=INK2, mew=1.5, ms=8, label='unstable point (kick crosses zero going up)', zorder=4)
    yl = np.abs(dp).max() * 1.35
    for v in xs:
        ax.annotate('%d' % round(v), (v, 0), xytext=(0, 12), textcoords='offset points', ha='center', color=PURPLE, fontsize=10, fontweight='bold')
    ax.set_xlim(0, 1920); ax.set_ylim(-yl, yl * 1.25)
    ax.set_xlabel('x (px)'); ax.set_ylabel('kick dp (px)')
    ax.legend(loc='upper left', ncol=1, fontsize=9.5)
    rows = [[int(v), float(dp[v]), ''] for v in x] + [[float(v), 0.0, 'stable point'] for v in xs] + [[float(v), 0.0, 'unstable point'] for v in xu]
    save(f, 'P3_1a_kick_and_zeros', ['x (px)', 'kick dp (px)', 'point'], rows)


def f1b():
    s, z = load('T1')
    if s is None: return
    m = z['mask0']; xs = z['xs0']; xu = z['xu0']
    share = float(m.mean())
    f, ax = fig('Seed 0: island material (%s of the frame) surrounds all %d predicted stable points' % (pct(share), xs.size),
                'repeated kick, seed 0, 2-px tracers drawn at their start position; island material = stretch grew '
                'less than 20× from cycle 200 to 400',
                note='Marks on the row y = 960 (straight ahead): stable and unstable points from the kick alone (figure P3_1a).',
                left=0.1, right=0.62)
    ax.set_anchor('W')
    ax.imshow(m, origin='lower', extent=[0, 1920, 0, 1920], cmap=ListedColormap(['white', ORANGE]), interpolation='nearest', aspect='equal')
    ax.axhline(960, color=GRAY, lw=0.8, ls='--')
    ax.plot(xs, np.full(xs.size, 960), '+', color=INK, ms=12, mew=2.2)
    ax.plot(xu, np.full(xu.size, 960), 'x', color=INK2, ms=8, mew=1.6)
    ax.set_xlim(0, 1920); ax.set_ylim(0, 1920); ax.grid(False)
    ax.set_xlabel('x (px)'); ax.set_ylabel('y (px)')
    ax.set_xticks([0, 480, 960, 1440, 1920]); ax.set_yticks([0, 480, 960, 1440, 1920])
    h = [Patch(color=ORANGE, label='island material (stretch stopped growing)'),
         Line2D([], [], marker='+', color=INK, ls='', ms=11, mew=2, label='stable point (kick crosses zero going down)'),
         Line2D([], [], marker='x', color=INK2, ls='', ms=8, mew=1.6, label='unstable point (kick crosses zero going up)')]
    ax.legend(handles=[Patch(color=ORANGE, label='island material\n(stretch stopped growing)'),
                       Line2D([], [], marker='+', color=INK, ls='', ms=11, mew=2, label='stable point\n(kick crosses zero going down)'),
                       Line2D([], [], marker='x', color=INK2, ls='', ms=8, mew=1.6, label='unstable point\n(kick crosses zero going up)')],
              loc='upper left', bbox_to_anchor=(1.04, 1.0), fontsize=9.5, labelspacing=1.1)
    ny, nx = m.shape
    yy, xx = np.nonzero(m)
    save(f, 'P3_1b_islands_vs_predicted', ['x (px)', 'y (px)', 'island material (1 = yes), start position, seed 0'],
         [[float(a * 2), float(b * 2), 1] for a, b in zip(xx, yy)])


def f1c():
    s, z = load('T1')
    if s is None: return
    H = np.array(z['low_hist0'], float)              # cycles 0..60 x 480 bins of 4 px
    xs = z['xs0']; rg = z['ranges0']
    base = H[0].mean()
    A = H / base
    sh_in = s['band_share_in'][0]; cov = s['band_cover'][0]
    si = np.array(s['band_share_in']); sc = np.array(s['band_cover'])
    f, ax = fig('Seed 0: %s of the low-stretch band material sits in island x-ranges covering %s of x'
                % (pct(sh_in, 0), pct(cov, 0)),
                'repeated kick, seed 0; red, green and blue bands (a point every 0.5 px in x, 2 px in y); '
                'low-stretch (S ≤ 2) material projected onto x, 4-px bins; shares over cycles 40–60',
                note='All 20 seeds: %s–%s of it in the ranges (median %s) against %s–%s cover (median %s). '
                     'Orange dashed: predicted stable points x*; orange bars on top: island x-ranges on y = 960.'
                     % (pct(si.min(), 0), pct(si.max(), 0), pct(np.median(si), 0), pct(sc.min(), 0), pct(sc.max(), 0), pct(np.median(sc), 0)),
                right=0.88)
    Am = np.ma.masked_less_equal(A, 0)
    im = ax.imshow(Am, origin='lower', extent=[0, 1920, -0.5, H.shape[0] - 0.5], aspect='auto', cmap=blues_cmap(trim=True),
                   norm=LogNorm(vmin=0.01, vmax=max(1.0, float(A.max()))), interpolation='nearest')
    for v in xs:
        ax.axvline(v, color=ORANGE, ls='--', lw=1.4)
    top = H.shape[0] - 0.5
    for lo, hi in rg:
        if np.isfinite(lo):
            for a, b in ([(lo, hi)] if hi <= 1920 else [(lo, 1920), (0, hi - 1920)]):
                ax.plot([a, b], [top + 1.2, top + 1.2], color=ORANGE, lw=5, solid_capstyle='butt', clip_on=False)
    ax.set_ylim(-0.5, top + 2.2); ax.set_xlim(0, 1920); ax.grid(False)
    ax.set_xlabel('x (px)'); ax.set_ylabel('cycle')
    cax = f.add_axes([0.9, ax.get_position().y0, 0.018, ax.get_position().height])
    cb = f.colorbar(im, cax=cax); cb.set_label('amount of S ≤ 2 band material (1 = start)', fontsize=10, color=INK)
    cb.ax.tick_params(colors=INK2, labelsize=9); cb.outline.set_edgecolor(INK2)
    rows = [[N, i * 4 + 2, float(A[N, i])] for N in range(H.shape[0]) for i in range(H.shape[1]) if H[N, i] > 0]
    save(f, 'P3_1c_low_stretch_branches_with_predicted_x', ['cycle', 'x bin centre (px)', 'amount of S <= 2 band material (1 = start)'], rows)


def f1d():
    s, z = load('T1')
    if s is None or 'found_b_per_seed' not in s: return
    n = np.array(s['stable_per_seed']); fb = np.array(s['found_b_per_seed']); fc = np.array(s['found_c_per_seed'])
    seeds = np.array(s['seeds'])
    f, ax = fig('Island material within 30 px of every predicted stable point: %d of %d (20 seeds)' % (fb.sum(), n.sum()),
                'repeated kick, seeds 0–19; island test at cycle 400 (200→400), 2-px tracers; '
                'low-stretch test at cycle 60',
                note='Grey: stable points predicted from the kick alone. %d of %d also have S ≤ 2 material within 60 px at cycle 60.'
                     % (fc.sum(), n.sum()))
    ax.bar(seeds, n, width=0.8, color=tint(GRAY, 0.55), label='predicted stable points', zorder=2)
    ax.bar(seeds, fb, width=0.45, color=ORANGE, label='with island material within 30 px (cycle 400)', zorder=3)
    ax.plot(seeds, fc, 'o', color=PURPLE, ms=6, label='with S ≤ 2 material within 60 px (cycle 60)', zorder=4)
    ax.set_xticks(seeds); ax.set_ylim(0, n.max() + 2.2)
    ax.set_xlabel('seed'); ax.set_ylabel('stable points in the frame')
    ax.legend(loc='upper left', ncol=1)
    save(f, 'P3_1d_found_per_seed', ['seed', 'predicted stable points', 'with island material within 30 px at cycle 400',
                                     'with S <= 2 material within 60 px at cycle 60'],
         [[int(a), int(b), int(c), int(d)] for a, b, c, d in zip(seeds, n, fb, fc)])


def f1e():
    s, z = load('T1')
    if s is None or 'area_island_current' not in s: return
    U = s['unpredicted']
    tot = s['area_island_current']; ua = s['area_unpredicted']; pa = s['area_predicted']
    a = np.array([u['area'] for u in U]); d = np.array([u['dist_stable'] for u in U]); du = np.array([u['dist_unstable'] for u in U])
    big = a >= 400
    f, ax = fig('%d island regions cross y = 960 away from any predicted point; they hold %s of the island area'
                % (len(U), pct(ua / tot)),
                'repeated kick, seeds 0–19, island material at cycle 400 placed where it is now (2-px grid, 8-connected); '
                'regions touching y = 960 that neither hold nor surround a predicted stable point',
                note='%d of them are 400 px² or larger. Regions that hold a predicted point: %s of the island area. '
                     'Area = island parcels × 4 px² (the map keeps area).' % (big.sum(), pct(pa / tot)))
    ax.set_yscale('log')
    sc = ax.scatter(d, a, s=26, color=ORANGE, alpha=0.75, edgecolors='none', label='island region with no predicted point')
    ax.axhline(np.median(np.concatenate([np.array(v, float) for v in s['area_stable']])), color=INK, ls='--', lw=1.2)
    ax.text(445, np.median(np.concatenate([np.array(v, float) for v in s['area_stable']])) * 1.15,
            'median island at a predicted point', ha='right', va='bottom', fontsize=9.5, color=INK)
    ax.set_xlim(0, 450)
    ax.set_xlabel('distance along x to the nearest predicted stable point (px)'); ax.set_ylabel('area of a region with no predicted point (px²)')
    save(f, 'P3_1e_unpredicted_islands', ['seed', 'region area (px2)', 'x where it crosses y = 960 (px)',
                                          'distance to nearest stable point (px)', 'distance to nearest unstable point (px)',
                                          'lowest y (px)', 'highest y (px)'],
         [[u['seed'], u['area'], u['x'], u['dist_stable'], u['dist_unstable'], u['y_range'][0], u['y_range'][1]] for u in U])


# ================================================================== T2
def f2a():
    s, z = load('T2')
    if s is None: return
    R = s['by_g']
    g = np.array([r['g'] for r in R]); m = np.array([r['measured'] for r in R]); se = np.array([r['se'] for r in R])
    p = np.array([r['predicted'] for r in R]); zz = np.array([r['z'] for r in R])
    gg = np.geomspace(0.2, 14, 200)
    pp = s['rice'] * (1 - np.exp(-8 / (gg * s['sig_a']) ** 2))
    f, ax = fig('Stable points per frame follow the prediction from the kick alone at all %d strengths (largest gap %.1f SE)'
                % (g.size, np.abs(zz).max()),
                'kick only (no tracking), %d seeds per strength, lc = 0.05; stable point: kick crosses zero going down '
                'with −4 < Tau × slope < 0' % s['nseed'],
                note='Error bars %s. At default strength: %.3f ± %.3f measured, %.2f predicted (%.2f for a continuous '
                     'correlation without the removed mean).' % (EB, m[g == 1][0], se[g == 1][0], s['rice'] * (1 - np.exp(-8 / s['sig_a'] ** 2)),
                                                                   s['rice_gauss_continuum'] * (1 - np.exp(-8 / s['sig_a'] ** 2))))
    ax.set_xscale('log')
    ax.axhline(s['downhill'], color=GRAY, ls=':', lw=1.6, label='all downhill crossings (measured, %.2f)' % s['downhill'])
    ax.plot(gg, pp, color=INK, ls='--', lw=1.5, label='prediction from the kick alone')
    eb(ax, g, m, se, ORANGE, 'stable points (measured)')
    ax.set_ylim(0, 5.6); ax.set_xlim(0.2, 14)
    ax.set_xticks([0.25, 0.5, 1, 2, 4, 8, 12]); ax.set_xticklabels(['0.25', '0.5', '1', '2', '4', '8', '12'])
    ax.set_xlabel('kick strength (× default)'); ax.set_ylabel('stable points per frame')
    ax.legend(loc='lower left')
    save(f, 'P3_2a_channels_vs_kick_strength', ['kick strength (x default)', 'stable points per frame (mean)', 'standard error',
                                                'prediction from the kick alone', 'difference in SE'],
         [[a, b, c, d, e] for a, b, c, d, e in zip(g, m, se, p, zz)])


def f2b():
    s, z = load('T2')
    if s is None: return
    A = s['area']
    g = np.array([r['g'] for r in A])
    m1 = np.array([r['share_100'] for r in A]); s1 = np.array([r['se_100'] for r in A])
    m2 = np.array([r['share_strict'] for r in A]); s2 = np.array([r['se_strict'] for r in A])
    v = lambda gg, arr: arr[g == gg][0]
    f, ax = fig('Island area falls with kick strength: %s → %s → %s of the frame at strength 0.5, 1, 8 (100→200 test)'
                % (pct(v(0.5, m1)), pct(v(1, m1)), pct(v(8, m1))),
                'repeated kick (quenched), 10 seeds, 4-px tracers, 400 cycles; island material = stretch grew less than 20× over the window',
                note='Error bars %s; points within 2 SE of zero are not drawn on the log axis.' % EB)
    ax.set_yscale('log')
    eb(ax, g, 100 * m1, 100 * s1, ORANGE, 'island material, test 100→200', ls='--', mfc='white', log=True)
    eb(ax, g, 100 * m2, 100 * s2, ORANGE, 'island material, test 200→400 (strict)', log=True)
    ax.set_xlim(0, 8.5); plain_log(ax)
    ax.set_xlabel('kick strength (× default)'); ax.set_ylabel('island material (% of frame)')
    ax.legend(loc='upper right')
    save(f, 'P3_2b_island_area_vs_kick_strength', ['kick strength (x default)', 'island share 100->200 (%)', 'SE', 'island share 200->400 (%)', 'SE'],
         [[a, 100 * b, 100 * c, 100 * d, 100 * e] for a, b, c, d, e in zip(g, m1, s1, m2, s2)])


def f2c():
    s, z = load('T2')
    if s is None: return
    dg, _ = load('T2_diag')
    R = s['by_lc']
    lc = np.array([r['lc'] for r in R]); m = np.array([r['stable'] for r in R]); se = np.array([r['stable_se'] for r in R])
    p = np.array([r['predicted'] for r in R]); zz = np.array([r['z'] for r in R])
    i = int(np.argmax(np.abs(zz)))
    f, ax = fig('Stable points scale as 1/lc at lc = 0.025 and 0.05 but fall short at 0.1: %.2f vs %.2f predicted (%s SE)'
                % (m[i], p[i], mns(zz[i], '%.1f')),
                'kick only, a_rms held at 0.37 by scaling K; %d seeds (filled); check with 2000 seeds (open)' % s['nseed'],
                note='Error bars %s. Open purple: a kick with the same spectrum but Gaussian (random amplitudes); '
                     'the script\'s kick has fixed amplitudes and random phases.' % EB, bottom=0.2)
    ax.set_xscale('log'); ax.set_yscale('log')
    ll = np.geomspace(0.02, 0.125, 50)
    ax.plot(ll, p[lc == 0.05][0] * 0.05 / ll, color=GRAY, ls=':', lw=1.4, label='1/lc through the lc = 0.05 prediction')
    ax.plot(lc, p, color=INK, ls='--', lw=1.5, marker='_', ms=14, label='prediction from the kick alone')
    eb(ax, lc, m, se, ORANGE, 'measured, script kick, %d seeds' % s['nseed'], ls='none', ms=7)
    rows = [[a, b, c, d, 'script kick, %d seeds' % s['nseed']] for a, b, c, d in zip(lc, m, se, p)]
    if dg:
        D = dg['rows']
        l2 = np.array([r['lc'] for r in D])
        eb(ax, l2 * 1.06, [r['random_phase'][0] for r in D], [r['random_phase'][1] for r in D], ORANGE,
           'measured, script kick, %d seeds' % dg['nseed'], ls='none', mk='s', mfc='white', ms=7)
        eb(ax, l2 * 1.12, [r['gaussian'][0] for r in D], [r['gaussian'][1] for r in D], PURPLE,
           'same spectrum, Gaussian kick, %d seeds' % dg['nseed'], ls='none', mk='D', mfc='white', ms=6)
        rows += [[r['lc'], r['random_phase'][0], r['random_phase'][1], r['predicted'], 'script kick, %d seeds' % dg['nseed']] for r in D]
        rows += [[r['lc'], r['gaussian'][0], r['gaussian'][1], r['predicted'], 'Gaussian kick, same spectrum, %d seeds' % dg['nseed']] for r in D]
    ax.set_xlim(0.02, 0.13)
    ax.set_xticks([0.025, 0.05, 0.1]); ax.set_xticklabels(['0.025\n(48 px)', '0.05\n(96 px)', '0.1\n(192 px)'])
    ax.set_yticks([2, 3, 4, 6, 8, 10]); ax.set_yticklabels(['2', '3', '4', '6', '8', '10']); ax.minorticks_off()
    ax.set_ylim(1.8, 11)
    ax.set_xlabel('kick correlation length lc (× frame width)'); ax.set_ylabel('stable points per frame')
    ax.legend(loc='upper right', fontsize=9)
    save(f, 'P3_2c_channels_vs_correlation_length', ['correlation length lc (x frame)', 'stable points per frame (mean)', 'SE',
                                                     'prediction from the kick alone', 'kick'], rows)


# ================================================================== T3
def _ple(z, mode, cut=1):
    P = np.array(z['ple_' + mode])[:, cut]
    m = P.mean(axis=0); s = P.std(axis=0, ddof=1) / np.sqrt(P.shape[0])
    return np.arange(m.size), m, s


def _curve(ax, N, m, s, col, lab, log=True, n0=1):
    ok = (m > 2 * s) & (m > 0) & (N >= n0) if log else np.isfinite(m)
    Nm = np.where(ok, N, np.nan)
    ax.fill_between(N[ok], np.maximum(m - 2 * s, m * 1e-3)[ok], (m + 2 * s)[ok], color=col, alpha=0.18, lw=0)
    ax.plot(N, np.where(ok, m, np.nan), color=col, label=lab)


def f3a():
    s, z = load('T3')
    if s is None: return
    a = s['annealed']; q = s['quenched']
    f, ax = fig('Low-stretch share: the fresh kick falls as e^(−%.3f × cycle); the repeated kick still has %s at cycle 200'
                % (a['rate'], pct(q['P']['200'][0], 2)),
                'P(S ≤ 2) of the tracers; repeated and fresh kick 10 seeds each, sine kick 1 run on 10 shifted grids; '
                '4-px tracers (fresh kick 2 px)',
                note='Shading %s over seeds; values within 2 SE of zero are not drawn on the log axis. The fresh kick was run to cycle 100.' % EB)
    ax.set_yscale('log')
    for mode in ('cosine', 'quenched', 'annealed'):
        N, m, se = _ple(z, mode)
        k = N <= 200
        _curve(ax, N[k], m[k], se[k], MODE[mode], NAME[mode])
    NN = np.arange(15, 101)
    N, m, se = _ple(z, 'annealed')
    k = (N >= 20) & (N <= 60)
    c = np.polyfit(N[k], np.log(m[k]), 1)
    ax.plot(NN, np.exp(np.polyval(c, NN)), color=INK, ls='--', lw=1.3, label='fit, cycles 20–60: ∝ e^(−%.3f × cycle)' % a['rate'])
    ax.set_xlim(0, 200); ax.set_ylim(1e-7, 1.2)
    ax.set_xlabel('cycle'); ax.set_ylabel('share of tracers with S ≤ 2')
    ax.legend(loc='lower right')
    rows = []
    for mode in ('quenched', 'cosine', 'annealed'):
        N, m, se = _ple(z, mode)
        rows += [[NAME[mode], int(n), mm, ss] for n, mm, ss in zip(N, m, se)]
    save(f, 'P3_3a_low_stretch_share_vs_cycle', ['kick', 'cycle', 'share with S <= 2 (mean)', 'SE'], rows)


def f3b():
    s, z = load('T3')
    if s is None: return
    q = s['quenched']; c = s['cosine']
    f, ax = fig('Repeated kick: the low-stretch share falls as cycle^(%s) from cycle 100 to 1000 (%s at 1000)'
                % (mns(q['exponent']), pct(q['P']['1000'][0], 3)),
                'P(S ≤ 2) on log–log axes; repeated and fresh kick 10 seeds each, sine kick 1 run on 10 shifted grids',
                note='Shading %s; values within 2 SE of zero are not drawn. Exponent: %s ± %.2f (SE over seeds); sine kick %s.'
                     % (EB, mns(q['exponent']), q['exponent_se'], mns(c['exponent'])))
    ax.set_xscale('log'); ax.set_yscale('log')
    for mode in ('cosine', 'quenched', 'annealed'):
        N, m, se = _ple(z, mode)
        _curve(ax, N, m, se, MODE[mode], NAME[mode])
    N, m, se = _ple(z, 'quenched')
    NN = np.geomspace(100, 1000, 20)
    A = np.exp(np.mean(np.log(m[NN.round().astype(int)]) - q['exponent'] * np.log(NN.round())))
    ax.plot(NN, A * NN ** q['exponent'], color=INK, ls='--', lw=1.4, label='fit, cycles 100–1000: ∝ cycle^(%s)' % mns(q['exponent']))
    ax.set_xlim(1, 1100); ax.set_ylim(1e-7, 1.2)
    ax.set_xlabel('cycle'); ax.set_ylabel('share of tracers with S ≤ 2')
    ax.legend(loc='lower left', fontsize=9)
    rows = []
    for mode in ('quenched', 'cosine', 'annealed'):
        N, m, se = _ple(z, mode)
        rows += [[NAME[mode], int(n), mm, ss] for n, mm, ss in zip(N, m, se)]
    save(f, 'P3_3b_low_stretch_share_log_log', ['kick', 'cycle', 'share with S <= 2 (mean)', 'SE'], rows)


def f3c():
    s, z = load('T3')
    if s is None: return
    t4, _ = load('T4')
    q = s['quenched']; c = s['cosine']
    groups = [('100→200', 'island', '100-200'), ('250→500', 'island', '250-500'), ('500→1000', 'island', '500-1000'),
              ('200→400\ncut 5×', 'island_cut', '5'), ('200→400\ncut 20×', 'island_cut', '20'), ('200→400\ncut 100×', 'island_cut', '100')]
    f, ax = fig('Island material stays as the window moves later: %s, %s, %s of the frame (repeated kick)'
                % tuple(pct(q['island'][k][0]) for k in ('100-200', '250-500', '500-1000')),
                'island material = stretch grew less than the cut (20× unless stated) over the window; 10 seeds; '
                '4-px tracers, 1000 cycles',
                note='Error bars %s. Fresh kick (annealed, T4, 20 seeds, 200→400 cut 20×): %s parcels of %.1f million.'
                     % (EB, (sum(int(round(v * 230400)) for v in np.array(t4['g1']['shares'])[-1]) if t4 else 'n/a'), 20 * 0.2304),
                bottom=0.2)
    x = np.arange(len(groups)); w = 0.36
    rows = []
    for j, (mode, sm) in enumerate((('quenched', q), ('cosine', c))):
        m = np.array([sm[key][k][0] for _, key, k in groups]); se = np.array([sm[key][k][1] for _, key, k in groups])
        b = ax.bar(x + (j - 0.5) * w, 100 * m, w * 0.92, yerr=200 * se, color=MODE[mode], label=NAME[mode],
                   error_kw=dict(ecolor=INK2, lw=1.2, capsize=3))
        for xi, v in zip(x + (j - 0.5) * w, m):
            ax.text(xi, 100 * v + 2.2, '%.1f' % (100 * v), ha='center', va='bottom', fontsize=9, color=INK)
        rows += [[NAME[mode], g.replace('\n', ' '), 100 * a, 100 * b_] for (g, _, _), a, b_ in zip(groups, m, se)]
    ax.set_xticks(x); ax.set_xticklabels([g[0] for g in groups], fontsize=10)
    ax.set_ylim(0, 112); ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_xlabel('window (cycles) and cut'); ax.set_ylabel('island material (% of frame)')
    ax.legend(loc='upper center', ncol=2, bbox_to_anchor=(0.5, 1.02))
    save(f, 'P3_3c_island_share_by_window', ['kick', 'window and cut', 'island material (% of frame)', 'SE (%)'], rows)


def f3d():
    s, z = load('T3')
    if s is None: return
    q = s['quenched']; c = s['cosine']
    has_prec = 'prec' in q
    Ns = sorted(int(k) for k in q['sees']['2.0'])
    f, ax = fig('One S ≤ 2 snapshot sees a shrinking part of the islands: %s of island material at cycle 20, %s at 400 (repeated kick)'
                % (pct(q['sees']['2.0']['20'][0], 0), pct(q['sees']['2.0']['400'][0], 1)),
                'island material from the strict test (200→400); 10 seeds, 4-px tracers' +
                ('; dashed: of the S ≤ 2 tracers, the share that is island material' if has_prec else ''),
                note='Error bars %s; values within 2 SE of zero are not drawn. Fresh kick: no island material, so nothing to see.' % EB)
    ax.set_xscale('log'); ax.set_yscale('log')
    rows = []
    for mode, sm in (('quenched', q), ('cosine', c)):
        m = np.array([sm['sees']['2.0'][str(N)][0] for N in Ns]); se = np.array([sm['sees']['2.0'][str(N)][1] for N in Ns])
        eb(ax, Ns, 100 * m, 100 * se, MODE[mode], NAME[mode] + ': island material with S ≤ 2', log=True)
        rows += [[NAME[mode], 'share of island material with S <= 2', N, 100 * a, 100 * b] for N, a, b in zip(Ns, m, se)]
        if has_prec:
            m2 = np.array([sm['prec']['2.0'][str(N)][0] for N in Ns]); s2 = np.array([sm['prec']['2.0'][str(N)][1] for N in Ns])
            eb(ax, Ns, 100 * m2, 100 * s2, MODE[mode], NAME[mode] + ': S ≤ 2 tracers that are island material', ls='--', mfc='white', log=True)
            rows += [[NAME[mode], 'share of S <= 2 tracers that are island material', N, 100 * a, 100 * b] for N, a, b in zip(Ns, m2, s2)]
    ax.set_xticks(Ns); ax.set_xticklabels([str(N) for N in Ns]); ax.minorticks_off()
    ax.set_yticks([0.1, 0.3, 1, 3, 10, 30, 100]); ax.set_yticklabels(['0.1', '0.3', '1', '3', '10', '30', '100'])
    ax.set_ylim(0.08, 150)
    ax.set_xlabel('cycle of the snapshot'); ax.set_ylabel('share (%)')
    ax.legend(loc='lower left', fontsize=9)
    save(f, 'P3_3d_what_S_le_2_sees', ['kick', 'quantity', 'cycle', 'share (%)', 'SE (%)'], rows)


def f3e():
    s, z = load('T3')
    if s is None: return
    Ns = [5, 10, 20, 30, 40]
    rows = []; allm = []
    f, ax = fig('', None)
    for mode in ('annealed', 'quenched', 'cosine'):
        mm = s[mode]['miss']['2.0']
        m = 1 - np.array([mm[str(N)][0] for N in Ns]); se = np.array([mm[str(N)][1] for N in Ns])
        allm.append(m)
        eb(ax, Ns, 100 * m, 100 * se, MODE[mode], NAME[mode])
        rows += [[NAME[mode], N, 100 * a, 100 * b, s[mode]['miss_n']['2.0'][str(N)]] for N, a, b in zip(Ns, m, se)]
    plt.close(f)
    allm = np.concatenate(allm)
    f, ax = fig('A one-cycle snapshot misses %s–%s of the tracers that are S ≤ 2 within two cycles of it'
                % (pct(allm.min(), 0), pct(allm.max(), 0)),
                'tracers with S ≤ 2 at any of cycles N−2 … N+2; share of them with S > 2 at cycle N itself; '
                '10 seeds (sine kick: 10 shifted grids)',
                note='Error bars %s. S crosses 2 back and forth, so a single snapshot misses these tracers.' % EB)
    for mode in ('annealed', 'quenched', 'cosine'):
        mm = s[mode]['miss']['2.0']
        m = 1 - np.array([mm[str(N)][0] for N in Ns]); se = np.array([mm[str(N)][1] for N in Ns])
        eb(ax, Ns, 100 * m, 100 * se, MODE[mode], NAME[mode])
    ax.set_ylim(0, 100); ax.set_xlim(0, 45); ax.set_xticks(Ns)
    ax.set_xlabel('cycle of the snapshot, N'); ax.set_ylabel('missed by the snapshot (%)')
    ax.legend(loc='upper right')
    save(f, 'P3_3e_snapshot_miss', ['kick', 'cycle N', 'missed by the snapshot (%)', 'SE (%)', 'tracers with S <= 2 within N-2..N+2'], rows)


def f3f():
    s, z = load('T3')
    if s is None: return
    A = [1, 3, 5, 10]; N0 = '20'
    v = {m: s[m]['pers']['2.0'][N0] for m in ('annealed', 'quenched', 'cosine')}
    f, ax = fig('S ≤ 2 rarely lasts: of the tracers with S ≤ 2 at cycle 20, %s (repeated) and %s (fresh) stay ≤ 2 for 10 cycles'
                % (pct(v['quenched']['10'][0], 1), pct(v['annealed']['10'][0], 2)),
                'share still S ≤ 2 at every one of the next 1, 3, 5, 10 cycles; 10 seeds (sine kick: 10 shifted grids); '
                'cycles 5, 10, 30, 40 in the CSV',
                note='Error bars %s; values within 2 SE of zero are not drawn on the log axis.' % EB)
    ax.set_yscale('log')
    rows = []
    for mode in ('annealed', 'quenched', 'cosine'):
        m = np.array([v[mode][str(a)][0] for a in A]); se = np.array([v[mode][str(a)][1] for a in A])
        eb(ax, A, 100 * m, 100 * se, MODE[mode], NAME[mode], log=True)
        for N in (5, 10, 20, 30, 40):
            pp = s[mode]['pers']['2.0'][str(N)]
            rows += [[NAME[mode], N, int(a), 100 * pp[str(a)][0], 100 * pp[str(a)][1]] for a in A if str(a) in pp]
    ax.set_xticks(A); ax.set_xlim(0, 11)
    ax.set_yticks([0.01, 0.1, 1, 10, 100]); ax.set_yticklabels(['0.01', '0.1', '1', '10', '100'])
    ax.set_xlabel('cycles ahead'); ax.set_ylabel('still S ≤ 2 every cycle (%)')
    ax.legend(loc='lower left')
    save(f, 'P3_3f_persistence', ['kick', 'start cycle', 'cycles ahead', 'still S <= 2 every cycle (%)', 'SE (%)'], rows)


def f3g():
    s, z = load('T3')
    if s is None: return
    q = s['quenched']
    cuts = ['1.5', '2.0', '3.0']
    G = [('island material\nseen at cycle 400', lambda c: q['sees'][c]['400']),
         ('island material\nseen at cycle 60', lambda c: q['sees'][c]['60']),
         ('missed by a snapshot\nat cycle 20', lambda c: [1 - q['miss'][c]['20'][0], q['miss'][c]['20'][1]]),
         ('still low 5 cycles\nafter cycle 20', lambda c: q['pers'][c]['20']['5'])]
    vals = {c: [g[1](c) for g in G] for c in cuts}
    f, ax = fig('The cutoff moves the levels, not the picture: S ≤ 1.5 / 2 / 3 see %s / %s / %s of island material at cycle 400'
                % tuple(pct(vals[c][0][0], 1) for c in cuts),
                'repeated kick (quenched), 10 seeds, 4-px tracers; the diagnostics of P3_3d–3f at three cutoffs',
                note='Error bars %s. Sine and fresh kicks in the CSV of P3_3d–3f (cutoff 2) and in data/T3_summary.json (all cutoffs).' % EB)
    x = np.arange(len(G)); w = 0.26
    rows = []
    for j, c in enumerate(cuts):
        m = np.array([v[0] for v in vals[c]]); se = np.array([v[1] for v in vals[c]])
        ax.bar(x + (j - 1) * w, 100 * m, w * 0.92, yerr=200 * se, color=THR[float(c)], label='low-stretch cutoff S ≤ %s' % c.rstrip('0').rstrip('.'),
               error_kw=dict(ecolor=INK2, lw=1.2, capsize=3))
        rows += [['S <= ' + c, g[0].replace('\n', ' '), 100 * a, 100 * b] for g, a, b in zip(G, m, se)]
    ax.set_xticks(x); ax.set_xticklabels([g[0] for g in G], fontsize=10)
    ax.set_ylim(0, 100)
    ax.set_ylabel('share (%)')
    ax.legend(loc='upper left')
    save(f, 'P3_3g_by_cutoff', ['cutoff', 'quantity', 'share (%)', 'SE (%)'], rows)


# ================================================================== T4
def f4a():
    s, z = load('T4')
    if s is None: return
    D = derived().get('T4', {})
    Ms = s['Ms']
    f, ax = fig('Island area falls about e^(−0.6 M): %s of the frame at M = 1, %s at M = 12 (kick strength 1)'
                % (pct(s['g1']['rows'][0]['share'][0], 2), pct(s['g1']['rows'][Ms.index(12)]['share'][0], 4)),
                'kick repeats every M cycles; strict test (200→400), 4-px tracers, 400 cycles; 20 seeds at strength 1, 10 at strength 2',
                note='Error bars %s; points within 2 SE of zero are not drawn (fresh kick, M = ∞: %s parcels of island material in 20 seeds). '
                     'Fits use M with mean > 3 SE.' % (EB, sum(D.get('annealed_island_parcels_g1', [0]))))
    ax.set_yscale('log')
    rows = []
    for g, col, lab in (('g1', INK, 'kick strength 1 (default)'), ('g2', PURPLE, 'kick strength 2')):
        R = [r for r in s[g]['rows'] if r['M'] > 0]
        M = np.array([r['M'] for r in R]); m = np.array([r['share'][0] for r in R]); se = np.array([r['share'][1] for r in R])
        eb(ax, M, 100 * m, 100 * se, col, lab, ls='none', log=True)
        MM = np.linspace(1, 16, 100)
        for name, ls in (('weighted', '-'), ('unweighted', ':')):
            fr = D[g][name]
            ax.plot(MM, 100 * fr['A'] * np.exp(-fr['r'] * MM), color=col, ls=ls, lw=1.2,
                    label='fit%s: %.1f%% × e^(−%.2f M)' % (' (weights 1/SE²)' if name == 'weighted' else ' (equal weights)', 100 * fr['A'], fr['r']))
        rows += [[lab, int(a), 100 * b, 100 * c] for a, b, c in zip(M, m, se)]
    ax.set_xlim(0, 17); ax.set_ylim(3e-4, 30); ax.set_xticks([1, 2, 3, 4, 5, 6, 8, 10, 12, 16]); plain_log(ax)
    ax.set_xlabel('kick repeats every M cycles'); ax.set_ylabel('island material (% of frame)')
    ax.legend(loc='upper right', fontsize=9, ncol=1)
    save(f, 'P3_4a_island_area_vs_M', ['kick strength', 'M (cycles)', 'island material (% of frame)', 'SE (%)'], rows)


def f4b():
    s, z = load('T4')
    if s is None: return
    from p3_core import label_periodic_x
    Ms = [1, 2, 4, 8]
    sh = [float(z['map_M%d' % M].mean()) for M in Ms]
    st = []
    for M in Ms:
        lab, n = label_periodic_x(z['map_M%d' % M])
        ar = np.bincount(lab.ravel(), minlength=n + 1)[1:] * 4.0
        st.append((int((ar >= 64).sum()), float(ar.max()) if n else 0.0))
    f = plt.figure(figsize=(FIG_W / 100, FIG_H / 100))
    f.text(0.03, 0.975, wrap('Island maps thin out as the kick repeats less often: %s of the frame at M = 1, 2, 4, 8 (seed 0)'
                             % ', '.join(('%.2g%%' % (100 * v)) for v in sh), 78),
           ha='left', va='top', fontsize=12.1, fontweight='bold', color=INK)
    f.text(0.03, 0.88, wrap('kick strength 1, 2-px tracers drawn at their start position; orange: island material '
                            '(stretch grew less than 20× from cycle 200 to 400)', 110), ha='left', va='top', fontsize=10, color=INK2)
    cm = ListedColormap(['white', ORANGE])
    W = 0.2; G = 0.03; L = 0.085; Hh = W * FIG_W / FIG_H; B = 0.36
    for i, M in enumerate(Ms):
        ax = f.add_axes([L + i * (W + G), B, W, Hh])
        ax.imshow(z['map_M%d' % M], origin='lower', extent=[0, 1920, 0, 1920], cmap=cm, interpolation='nearest')
        ax.set_title('M = %d: %.2g%%' % (M, 100 * sh[i]), fontsize=11, color=INK, loc='left', fontweight='bold')
        ax.set_xticks([0, 960, 1920]); ax.set_yticks([0, 960, 1920]); ax.grid(False)
        ax.tick_params(labelsize=9)
        for sp in ('top', 'right'): ax.spines[sp].set_visible(True)
        ax.set_xlabel('x (px)', fontsize=10)
        if i == 0: ax.set_ylabel('y (px)', fontsize=10)
        else: ax.set_yticklabels([])
        ax.text(0, -0.36, '%d regions ≥ 64 px²\nlargest %s px²' % (st[i][0], format(int(st[i][1]), ',')),
                transform=ax.transAxes, ha='left', va='top', fontsize=9.5, color=INK2)
    f.text(0.03, 0.06, 'One frame each; the kick repeats every M cycles. Counts and sizes over 20 seeds in P3_4c.', fontsize=9, color=INK2)
    rows = []
    for M in Ms:
        yy, xx = np.nonzero(z['map_M%d' % M])
        rows += [[M, int(a * 2), int(b * 2)] for a, b in zip(xx, yy)]
    save(f, 'P3_4b_island_maps_M1_2_4_8', ['M (cycles)', 'x (px), start position', 'y (px), start position'], rows)


def f4c():
    s, z = load('T4')
    if s is None: return
    R = [r for r in s['g1']['rows'] if r['M'] > 0]
    M = np.array([r['M'] for r in R])
    cnt = np.array([r['nreg4'][0] for r in R]); cse = np.array([r['nreg4'][1] for r in R])
    siz = np.array([r['mean_area4'][0] for r in R]); sse = np.array([r['mean_area4'][1] for r in R])
    tot = np.array([r['share'][0] for r in R]); tse = np.array([r['share'][1] for r in R])
    i8 = list(M).index(8)
    f, ax = fig('Fewer islands, and smaller: from M = 1 to 8 the count falls %.0f× and the mean size %.0f× (strength 1)'
                % (cnt[0] / cnt[i8], siz[0] / siz[i8]),
                'island regions of at least 4 cells (64 px²) on the 4-px start grid, 8-connected; each relative to M = 1; 20 seeds',
                note='Error bars %s; points within 2 SE of zero are not drawn. At M = 1: %.0f regions per frame, mean %.0f px². '
                     'Smaller regions and strength 2 in the CSV.' % (EB, cnt[0], siz[0]))
    ax.set_yscale('log')
    eb(ax, M, cnt / cnt[0], cse / cnt[0], PURPLE, 'number of island regions per frame', log=True)
    eb(ax, M, siz / siz[0], sse / siz[0], INK, 'mean area of a region', log=True, mk='s')
    eb(ax, M, tot / tot[0], tse / tot[0], GRAY, 'total island material', log=True, ls='--', mk='^', mfc='white')
    ax.set_xlim(0, 17); ax.set_xticks([1, 2, 3, 4, 5, 6, 8, 10, 12, 16])
    ax.set_xlabel('kick repeats every M cycles'); ax.set_ylabel('relative to M = 1')
    ax.legend(loc='lower left')
    rows = []
    for g in ('g1', 'g2'):
        for r in s[g]['rows']:
            rows.append([g.replace('g', 'strength '), 'fresh kick' if r['M'] == 0 else r['M'], r['nreg'][0], r['nreg'][1], r['mean_area'][0],
                         r['nreg4'][0], r['nreg4'][1], r['mean_area4'][0], r['mean_area4'][1], 100 * r['share'][0]])
    save(f, 'P3_4c_island_count_and_size_vs_M', ['kick strength', 'M (cycles)', 'regions per frame (all)', 'SE', 'mean area all (px2)',
                                                 'regions per frame (>= 4 cells)', 'SE', 'mean area >= 4 cells (px2)', 'SE',
                                                 'island material (% of frame)'], rows)


def f4d():
    s, z = load('T4')
    if s is None: return
    p1 = np.array(s['product']['g1']); p2 = np.array(s['product']['g2']); M = np.arange(1, p1.size + 1)
    f, ax = fig('A product of M random steps is stable %s of the time at M = 5 and %s at M = 16 (strength 1)'
                % (pct(p1[4], 0), pct(p1[15], 0)),
                'stable: |trace| < 2 for the product of M step matrices (kick, then drift); slopes drawn from 200 fresh kicks; '
                '2 × 10⁶ products per M',
                note='The binomial error of each point is below 0.04% (not drawn).')
    ax.plot(M, p1, 'o-', color=INK, label='kick strength 1 (default)')
    ax.plot(M, p2, 's-', color=PURPLE, label='kick strength 2')
    ax.set_ylim(0, 1); ax.set_xlim(0, 17); ax.set_xticks([1, 2, 4, 6, 8, 10, 12, 14, 16])
    ax.set_xlabel('M (steps in the product)'); ax.set_ylabel('chance the product is stable')
    ax.legend(loc='upper right')
    save(f, 'P3_4d_stable_product_chance_vs_M', ['M', 'chance stable, strength 1', 'chance stable, strength 2'],
         [[int(a), b, c] for a, b, c in zip(M, p1, p2)])


# ================================================================== T5
def _spearman_ci(r, n):
    if not np.isfinite(r) or n < 5: return np.nan, np.nan
    zz = np.arctanh(np.clip(r, -0.999, 0.999)); se = 1.03 / np.sqrt(n - 3)
    return np.tanh(zz - 2 * se), np.tanh(zz + 2 * se)


def f5a():
    s, z = load('T5')
    if s is None: return
    labels = ['%d–%d' % tuple(w['window']) for w in s['quenched']['within']]
    x = np.arange(len(labels))
    f, ax = fig('Within each birth window, more-stretched branches die sooner in the repeated kick: pooled correlation %s'
                % mns(s['quenched']['within_pooled']),
                'Spearman correlation of lifetime with stretch at birth (amount-weighted mean ln S), by birth cycle; '
                '%d seeds × 3 bands, %d cycles' % (s['seeds'], s['cycles']),
                note='Error bars: ±2 SE from the Fisher transform (SE = 1.03/√(n−3)); windows with fewer than 5 branches not drawn. '
                     'Branches still alive at cycle %d left out.' % s['cycles'])
    rows = []
    for j, mode in enumerate(('annealed', 'quenched')):
        W = s[mode]['within']
        r = np.array([w['rho'] for w in W], float); n = np.array([w['n'] for w in W])
        ci = np.array([_spearman_ci(a, b) for a, b in zip(r, n)])
        ok = n >= 5
        xx = x + (j - 0.5) * 0.12
        ax.errorbar(xx[ok], r[ok], yerr=[(r - ci[:, 0])[ok], (ci[:, 1] - r)[ok]], color=MODE[mode], marker='o', ls='-',
                    label=NAME[mode], elinewidth=1.2, capsize=4)
        ax.axhline(s[mode]['within_pooled'], color=MODE[mode], ls='--', lw=1.1,
                   label='%s, pooled %s' % (NAME[mode].split(' (')[0], mns(s[mode]['within_pooled'])))
        rows += [[NAME[mode], l, int(b), a] for l, a, b in zip(labels, r, n)] + [[NAME[mode], 'pooled', int(n.sum()), s[mode]['within_pooled']]]
    ax.axhline(0, color=GRAY, lw=1)
    ax.set_xticks(x); ax.set_xticklabels(labels)
    ax.set_ylim(-1, 1)
    ax.set_xlabel('birth window (cycle)'); ax.set_ylabel('correlation of lifetime with stretch at birth')
    ax.legend(loc='upper left')
    save(f, 'P3_5a_life_vs_birth_stretch_by_window', ['kick', 'birth window (cycle)', 'branches', 'Spearman correlation'], rows)


def f5b():
    s, z = load('T5')
    if s is None: return
    q = s['quenched']['regression']; a = s['annealed']['regression']
    f, ax = fig('Repeated kick: stretch at birth, not birth time, sets lifetime (%s vs %s per standard deviation)' % (mns(q['lnS']), mns(q['t0'])),
                'ln(lifetime) ~ birth cycle + ln S at birth, both standardised; %d seeds × 3 bands, %d cycles' % (s['seeds'], s['cycles']),
                note='Error bars: 95%% range from 2000 resamples of the seeds. Fresh kick: birth cycle and stretch at birth correlate %+.2f, '
                     'so its two numbers cannot be separated.' % s['annealed']['rho']['t0_lnS'])
    x = np.array([0, 1])
    rows = []
    for j, (mode, R) in enumerate((('annealed', a), ('quenched', q))):
        v = np.array([R['t0'], R['lnS']]); ci = np.array([R['t0_ci'], R['lnS_ci']])
        xx = x + (j - 0.5) * 0.22
        ax.errorbar(xx, v, yerr=[v - ci[:, 0], ci[:, 1] - v], color=MODE[mode], marker='o', ms=8, ls='none', label=NAME[mode],
                    elinewidth=1.6, capsize=5)
        for xi, vi in zip(xx, v):
            ax.text(xi + 0.05, vi, mns(vi, '%+.2f'), color=MODE[mode], va='center', fontsize=10)
        rows += [[NAME[mode], 'birth cycle', R['t0'], R['t0_ci'][0], R['t0_ci'][1]], [NAME[mode], 'ln S at birth', R['lnS'], R['lnS_ci'][0], R['lnS_ci'][1]]]
    ax.axhline(0, color=GRAY, lw=1)
    ax.set_xticks(x); ax.set_xticklabels(['birth cycle', 'stretch at birth (ln S)'])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylabel('change in ln(lifetime) per standard deviation')
    ax.legend(loc='lower left')
    save(f, 'P3_5b_regression', ['kick', 'predictor', 'coefficient', '2.5% resample', '97.5% resample'], rows)


def f5c():
    s, z = load('T5')
    if s is None: return
    lab = ['1–1.5', '1.5–2', '2–3', '3–5', '5–10', '10+']
    x = np.arange(len(lab))
    mq = s['quenched']['median_by_S']['after5']
    f, ax = fig('No step at S = 2: median branch lifetime falls smoothly with stretch at birth (repeated kick, born after cycle 5)',
                'median lifetime of branches that ended inside the run, by S at birth (amount-weighted); %d seeds × 3 bands, %d cycles'
                % (s['seeds'], s['cycles']),
                note='Bins with fewer than 5 branches not drawn. Branch counts per bin in the CSV.')
    rows = []
    for mode in ('quenched', 'annealed'):
        for when, ls, mfc in (('after5', '-', None), ('before5', '--', 'white')):
            B = s[mode]['median_by_S'][when]
            md = np.array([b['median'] for b in B], float); n = np.array([b['n'] for b in B])
            ok = n >= 5
            ax.plot(x[ok], md[ok], color=MODE[mode], ls=ls, marker='o', mfc=mfc if mfc else MODE[mode], mec=MODE[mode],
                    label='%s, born %s cycle 5' % (NAME[mode], 'after' if when == 'after5' else 'before'))
            rows += [[NAME[mode], 'after cycle 5' if when == 'after5' else 'before cycle 5', l, int(b['n']), b['median'], b['km'], b['n_censored']]
                     for l, b in zip(lab, B)]
    ax.plot([1.5, 1.5], [0, 5.5], color=GRAY, ls=':', lw=1.4)
    ax.text(1.55, 0.15, 'S = 2', color=INK2, fontsize=10, va='bottom')
    ax.set_xticks(x); ax.set_xticklabels(lab)
    ax.set_ylim(0, None)
    ax.set_xlabel('stretch at birth S'); ax.set_ylabel('median lifetime (cycles)')
    ax.set_ylim(0, 6.6)
    ax.legend(loc='upper center', fontsize=9, ncol=2)
    save(f, 'P3_5c_median_life_by_birth_stretch', ['kick', 'born', 'S at birth', 'branches', 'median lifetime (ended branches, cycles)',
                                                   'median lifetime counting branches alive at the end (cycles)', 'branches alive at the end'], rows)


def f5d():
    s, z = load('T5')
    if s is None or 'long_at_islands' not in s['quenched']: return
    L = s['quenched']['long_at_islands']
    f, ax = fig('%s of long-lived branches (≥ 10 cycles) sit in island x-ranges that cover %s of x (repeated kick)'
                % (pct(L['share_in'], 0), pct(L['frame_cover'], 0)),
                'mean x of each branch against the island x-ranges on y = 960 from T1; %d seeds × 3 bands, %d cycles'
                % (s['seeds'], s['cycles']),
                note='%d long-lived branches. The ranges are where the island crosses the straight-ahead row y = 960.' % L['n_long'])
    v = [L['share_in'], L['share_all_in'], L['frame_cover']]
    lab = ['long-lived branches\n(≥ 10 cycles)', 'all branches', 'share of x covered\nby the ranges']
    col = [ORANGE, tint(ORANGE, 0.5), GRAY]
    ax.bar(np.arange(3), 100 * np.array(v), 0.6, color=col)
    for i, vi in enumerate(v):
        ax.text(i, 100 * vi + 1.5, pct(vi, 0), ha='center', va='bottom', fontsize=11, color=INK)
    ax.set_xticks(np.arange(3)); ax.set_xticklabels(lab)
    ax.set_ylim(0, 100); ax.set_ylabel('inside island x-ranges (%)')
    save(f, 'P3_5d_long_branches_at_channels', ['group', 'share inside island x-ranges (%)', 'branches'],
         [['long-lived branches (>= 10 cycles)', 100 * v[0], L['n_long']], ['all branches', 100 * v[1], s['quenched']['n']],
          ['share of x covered by the ranges', 100 * v[2], '']])


# ================================================================== T6
H6 = 20


def _wave_img(mode):
    s, z = load('T6')
    if s is None: return
    key = 'img_%s_h%d' % ('q' if mode == 'quenched' else 'a', H6)
    I = np.array(z[key], float) * 480            # probability per 4-px bin x 480 = density / uniform
    xs = s['x_tick']['xs0']; rg = s['x_tick']['ranges0']
    pl = [r for r in s['plane'] if r['seed'] == 0 and r['hbar'] == H6][0]
    allp = [r for r in s['plane'] if r['hbar'] == H6]
    sh = pl[mode]; cov = pl['cover']
    other = 'annealed' if mode == 'quenched' else 'quenched'
    ttl = ('Wave in the %s: %s of |ψ|² inside island x-ranges that cover %s of x (seed 0, ħ = %d)'
           % ('repeated kick' if mode == 'quenched' else 'fresh kick', pct(sh, 0), pct(cov, 0), H6))
    f, ax = fig(ttl, 'plane wave started straight ahead (p = 0); |ψ|² against x and cycle, 4-px bins; shares over cycles 50–%d; '
                '%s' % (s['cycles'], NAME[mode]),
                note='Seeds 0–4 at ħ = %d: %s (repeated) and %s (fresh) inside, against %s cover. Same colour scale in P3_6a and P3_6b. '
                     'Dashed: predicted stable points; orange bars: island x-ranges on y = 960.' % (H6, pct(np.mean([r['quenched'] for r in allp]), 0),
                                                         pct(np.mean([r['annealed'] for r in allp]), 0), pct(np.mean([r['cover'] for r in allp]), 0)),
                right=0.88)
    im = ax.imshow(np.maximum(I, 1e-3), origin='lower', extent=[0, 1920, 0.5, I.shape[0] + 0.5], aspect='auto',
                   cmap=blues_cmap(), norm=LogNorm(vmin=0.1, vmax=30), interpolation='nearest')
    for v in xs:
        ax.axvline(v, color=ORANGE, ls='--', lw=1.3)
    top = I.shape[0] + 0.5
    for lo, hi in rg:
        if np.isfinite(lo):
            for a, b in ([(lo, hi)] if hi <= 1920 else [(lo, 1920), (0, hi - 1920)]):
                ax.plot([a, b], [top + 3, top + 3], color=ORANGE, lw=5, solid_capstyle='butt', clip_on=False)
    ax.set_ylim(0.5, top + 5); ax.set_xlim(0, 1920); ax.grid(False)
    ax.set_xlabel('x (px)'); ax.set_ylabel('cycle')
    cax = f.add_axes([0.9, ax.get_position().y0, 0.018, ax.get_position().height])
    cb = f.colorbar(im, cax=cax, extend='both'); cb.set_label('wave |ψ|² (1 = uniform)', fontsize=10)
    cb.ax.tick_params(colors=INK2, labelsize=9); cb.outline.set_edgecolor(INK2)
    rows = [[N + 1, i * 4 + 2, float(I[N, i])] for N in range(I.shape[0]) for i in range(I.shape[1])]
    save(f, 'P3_6%s_wave_branched_flow_%s' % ('a' if mode == 'quenched' else 'b', mode),
         ['cycle', 'x bin centre (px)', 'wave |psi|^2 (1 = uniform), hbar = %d, seed 0' % H6], rows)


def f6a(): _wave_img('quenched')
def f6b(): _wave_img('annealed')


def f6c():
    s, z = load('T6')
    if s is None: return
    P = [p for p in s['packets'] if p['kind'] == 'stable' and p['area_over_planck'] is not None and np.isfinite(p['area_over_planck'])]
    U = [p for p in s['packets'] if p['kind'] == 'unstable']
    a = np.array([p['area_over_planck'] for p in P]); w = np.array([p['wave_end'] for p in P]); r = np.array([p['rays_end'] for p in P])
    hb = np.array([p['hbar'] for p in P])
    low = a < 10
    f, ax = fig('Wave packets stay in their islands as rays do (largest gap %.0f points): median kept %s (wave), %s (rays), '
                '%d packets, down to island area / 2πħ = %.1f' % (100 * np.abs(w - r).max(), pct(np.median(w), 0), pct(np.median(r), 0), len(P), a.min()),
                'Gaussian packet (σx = 20 px, p = 0) on each stable point of seeds %s; share of |ψ|² in the island\'s x-range, '
                'cycles %d–%d; rays drawn from the same Gaussian in x and p' % ('0–4' if len(set(p.get('seed', 0) for p in P)) > 1 else '0',
                                                                             s['cycles'] - 19, s['cycles']),
                note=('Island area from T1 (2-px grid). The %d packets below 10 sit on one island (seed %d, x = %d px); rays lose as much there. '
                      'Packet on an unstable point (seed 0, x = %d px, ±30 px window): wave %s, rays %s kept at ħ = %d.'
                      % (low.sum(), P[int(np.argmin(a))].get('seed', 0), round(P[int(np.argmin(a))]['x0']),
                         round(U[0]['x0']), pct(U[0]['wave_end'], 0), pct(U[0]['rays_end'], 0), U[0]['hbar'])) if U else None)
    ax.set_xscale('log')
    cols = dict(zip(sorted(set(hb)), steps(len(set(hb)) + 1)[1:]))
    for h in sorted(set(hb)):
        k = hb == h
        ax.plot(a[k], 100 * w[k], 'o', color=cols[h], ms=7, label='wave, ħ = %d' % h)
    ax.plot(a, 100 * r, 'x', color=INK2, ms=6, mew=1.3, label='rays (same start)')
    ax.axvline(1, color=GRAY, ls=':', lw=1.4)
    ax.set_ylim(0, 105)
    ax.set_xlabel('island area / 2πħ'); ax.set_ylabel('kept in the island x-range (%)')
    ax.legend(loc='lower right', fontsize=9)
    save(f, 'P3_6c_wave_kept_in_island', ['seed', 'stable point x (px)', 'hbar', 'island area (px2)', 'island area / 2 pi hbar',
                                          'wave kept (%)', 'rays kept (%)', 'lowest wave share over the run (%)'],
         [[p.get('seed', 0), p['x0'], p['hbar'], p['area'], p['area_over_planck'], 100 * p['wave_end'], 100 * p['rays_end'], 100 * p['wave_min']]
          for p in s['packets']])


def f6d():
    s, z = load('T6')
    if s is None: return
    hb = s['hbars']; C = s['cycles']
    N = np.arange(1, C + 1)
    rq = np.array(z['share_q_rays'])
    cov = [r for r in s['plane'] if r['seed'] == 0][0]['cover']
    wq = {h: np.array(z['share_q_h%d' % h]) for h in hb if 'share_q_h%d' % h in z.files}
    k = slice(49, C)
    lo_, hi_ = pct(min(v[k].mean() for v in wq.values()), 0), pct(max(v[k].mean() for v in wq.values()), 0)
    f, ax = fig('The plane wave keeps the rays\' share in the islands: rays %s, wave %s at every ħ from %d to %d (repeated kick, seed 0)'
                % (pct(rq[k].mean(), 0), lo_ if lo_ == hi_ else lo_ + '–' + hi_, min(hb), max(hb)),
                'share of |ψ|² (wave) or of rays inside the island x-ranges on y = 960, every cycle; plane wave / rays started straight ahead',
                note='Grey dotted: share of x the ranges cover (%s). Numbers in the title: mean over cycles 50–%d.' % (pct(cov, 0), C))
    cs = steps(len(hb) + 1)[1:]
    for c, h in zip(cs, hb):
        if h in wq: ax.plot(N, 100 * wq[h], color=c, lw=1.5, label='wave, ħ = %d' % h)
    ax.plot(N, 100 * rq, color=ORANGE, lw=1.8, ls='--', label='rays, ' + NAME['quenched'])
    ax.axhline(100 * cov, color=GRAY, ls=':', lw=1.6, label='share of x covered by the ranges')
    ax.set_ylim(0, 100); ax.set_xlim(0, C)
    ax.set_xlabel('cycle'); ax.set_ylabel('inside island x-ranges (%)')
    ax.legend(loc='lower right', fontsize=9, ncol=2)
    rows = [[int(n), 100 * rq[i]] + [100 * wq[h][i] if h in wq else '' for h in hb] for i, n in enumerate(N)]
    save(f, 'P3_6d_wave_vs_rays', ['cycle', 'rays inside (%)'] + ['wave inside, hbar = %d (%%)' % h for h in hb], rows)


def f6e():
    s, z = load('T6')
    if s is None: return
    B = s['by_M']; hb = s['hbars']
    Ms = [1, 2, 4, 8, 0]; xl = ['1', '2', '4', '8', 'fresh\nkick']
    x = np.arange(len(Ms))
    cov = mean_se([r['cover'] for r in B if r['M'] == 1 and r['hbar'] == hb[0]])
    vals = {h: [mean_se([r['share'] for r in B if r['M'] == M and r['hbar'] == h]) for M in Ms] for h in hb}
    h0 = H6 if H6 in hb else hb[0]
    f, ax = fig('Wave channels fade as the kick repeats less often: %s inside at M = 1, %s at M = 8, cover %s (ħ = %d)'
                % (pct(vals[h0][0][0], 0), pct(vals[h0][3][0], 0), pct(cov[0], 0), h0),
                'plane wave, share of |ψ|² inside the M = 1 island x-ranges, mean over cycles 50–%d; seeds %s'
                % (s['cycles'], '0–4' if len(s['seeds']) > 1 else '0'),
                note='Error bars %s over seeds.' % EB if len(s['seeds']) > 1 else 'One seed: no error bars.', bottom=0.2)
    cs = steps(len(hb) + 1)[1:]
    rows = []
    for j, (c, h) in enumerate(zip(cs, hb)):
        m = np.array([v[0] for v in vals[h]]); se = np.array([v[1] for v in vals[h]])
        eb(ax, x + (j - 1.5) * 0.06, 100 * m, 100 * np.nan_to_num(se), c, 'wave, ħ = %d' % h)
        rows += [[h, l.replace('\n', ' '), 100 * a, 100 * b] for l, a, b in zip(xl, m, se)]
    ax.axhline(100 * cov[0], color=GRAY, ls=':', lw=1.6, label='share of x covered by the ranges')
    ax.set_xticks(x); ax.set_xticklabels(xl)
    ax.set_ylim(0, 100)
    ax.set_xlabel('kick repeats every M cycles'); ax.set_ylabel('wave inside island x-ranges (%)')
    ax.legend(loc='lower left', fontsize=9, ncol=2)
    save(f, 'P3_6e_wave_vs_M', ['hbar', 'M (cycles)', 'wave inside (%)', 'SE (%)'], rows)


# ================================================================== T7
def _t7():
    s, z = load('T7')
    if s is None: return None, None
    D = derived().get('T7')
    return s, D


def f7a():
    s, D = _t7()
    if s is None: return
    S = s['sets']
    gs = [x for x in S if x['kind'] == 'g']
    lam = np.array([x['lam'] for x in S]); r = np.array([x['r'] for x in S])
    ok = np.isfinite(r) & np.isfinite(lam)
    k = float(np.sum(r[ok] * lam[ok]) / np.sum(lam[ok] ** 2))
    f, ax = fig('The fall rate r grows with the stretching rate λ: r ≈ %.1f λ over kick strengths 0.5–3 and lc = 0.025–0.1' % k,
                'r from share = A e^(−r M) (strict test, M = 1–10, weights 1/SE²); λ = median ln S / 400 in the fresh kick; '
                '10 seeds per run',
                note='Error bars: 95% range from 2000 resamples of the seeds. Line: r = k λ through zero, least squares.')
    cs = steps(len(gs) + 1)[1:]
    rows = []
    for c, x in zip(cs, gs):
        ax.errorbar([x['lam']], [x['r']], xerr=[[x['lam'] - x['lam_ci'][0]], [x['lam_ci'][1] - x['lam']]],
                    yerr=[[x['r'] - x['r_ci'][0]], [x['r_ci'][1] - x['r']]], color=c, marker='o', ms=8, ls='none',
                    label='kick strength %g' % x['g'], elinewidth=1.2, capsize=3)
    for x, mk in zip([x for x in S if x['kind'] == 'lc'], ('s', 'D')):
        ax.errorbar([x['lam']], [x['r']], xerr=[[x['lam'] - x['lam_ci'][0]], [x['lam_ci'][1] - x['lam']]],
                    yerr=[[x['r'] - x['r_ci'][0]], [x['r_ci'][1] - x['r']]], color=PURPLE, marker=mk, mfc='white', ms=8, ls='none',
                    label='lc = %g (a_rms 0.37)' % x['lc'], elinewidth=1.2, capsize=3)
    for x in S:
        rows.append([x['kind'], x['g'], x['lc'], x['lam'], x['lam_ci'][0], x['lam_ci'][1], x['r'], x['r_ci'][0], x['r_ci'][1]])
    ll = np.linspace(0, lam[ok].max() * 1.15, 50)
    ax.plot(ll, k * ll, color=INK, ls='--', lw=1.3, label='fit: r = %.1f λ' % k)
    ax.set_xlim(0, None); ax.set_ylim(0, None)
    ax.set_xlabel('stretching rate λ (per cycle)'); ax.set_ylabel('fall rate r (per cycle of M)')
    ax.legend(loc='upper left', fontsize=9, ncol=2)
    save(f, 'P3_7a_rate_vs_stretching_rate', ['run', 'kick strength', 'lc', 'lambda (per cycle)', 'lambda 2.5%', 'lambda 97.5%',
                                              'r (per cycle of M)', 'r 2.5%', 'r 97.5%'], rows)


def f7b():
    s, D = _t7()
    if s is None: return
    S = s['sets']
    q = np.array([x['r_over_lam'] for x in S]); ok = np.isfinite(q)
    gq = np.array([x['r_over_lam'] for x in S if x['kind'] == 'g'])
    mu = float(np.nanmean(gq))
    inside = bool(np.all(np.abs(gq[np.isfinite(gq)] / mu - 1) <= 0.15))
    f, ax = fig('r/λ runs from %.1f to %.1f across kick strengths: %s within ±15%% of its mean %.1f'
                % (np.nanmin(gq), np.nanmax(gq), 'constant' if inside else 'not constant', mu),
                'r from share = A e^(−r M) (strict test, M = 1–10, weights 1/SE²), λ from the fresh kick; 10 seeds per run; '
                'purple: other correlation lengths at the same a_rms',
                note='Error bars: 95% range from 2000 resamples of the seeds. Grey band: ±15% of the mean over kick strengths. '
                     'Equal-weight fits in the CSV.')
    ax.axhspan(0.85 * mu, 1.15 * mu, color=GRAY, alpha=0.2, lw=0, label='±15% of the mean')
    ax.axhline(mu, color=GRAY, lw=1)
    cs = steps(len([x for x in S if x['kind'] == 'g']) + 1)[1:]
    rows = []
    gi = 0
    for x in S:
        ar = x['g'] * 0.3704
        if x['kind'] == 'g':
            c = cs[gi]; gi += 1; mk = 'o'; mfc = None; lab = 'kick strength %g' % x['g']
        else:
            c = PURPLE; mk = 's' if x['lc'] < 0.05 else 'D'; mfc = 'white'; lab = 'lc = %g' % x['lc']
            ar *= (1.04 if x['lc'] < 0.05 else 0.96)
        ax.errorbar([ar], [x['r_over_lam']], yerr=[[x['r_over_lam'] - x['ratio_ci'][0]], [x['ratio_ci'][1] - x['r_over_lam']]],
                    color=c, marker=mk, mfc=mfc if mfc else c, mec=c, ms=8, ls='none', label=lab, elinewidth=1.2, capsize=3)
        u = [d for d in (D or []) if d['g'] == x['g'] and d['lc'] == x['lc']]
        uw = u[0]['unweighted'] if u else {}
        rows.append([x['kind'], x['g'], x['lc'], x['g'] * 0.3704, x['r'], x['lam'], x['r_over_lam'], x['ratio_ci'][0], x['ratio_ci'][1],
                     uw.get('r', ''), uw.get('ratio', ''), (uw.get('ratio_ci') or ['', ''])[0], (uw.get('ratio_ci') or ['', ''])[1]])
    ax.set_xscale('log')
    ax.set_xticks([0.185, 0.278, 0.37, 0.556, 0.741, 1.111]); ax.set_xticklabels(['0.19', '0.28', '0.37', '0.56', '0.74', '1.11'])
    ax.minorticks_off()
    ax.set_ylim(0, None)
    ax.set_xlabel('a_rms = rms of Tau × kick slope'); ax.set_ylabel('r / λ')
    ax.legend(loc='upper left', fontsize=9, ncol=3)
    save(f, 'P3_7b_rate_over_lambda', ['run', 'kick strength', 'lc', 'a_rms', 'r (weights 1/SE2)', 'lambda', 'r/lambda', '2.5%', '97.5%',
                                       'r (equal weights)', 'r/lambda (equal weights)', '2.5%', '97.5%'], rows)


# ================================================================== contact sheet
ORDER = ['1a', '1b', '1c', '1d', '1e', '2a', '2b', '2c', '3a', '3b', '3c', '3d', '3e', '3f', '3g',
         '4a', '4b', '4c', '4d', '5a', '5b', '5c', '5d', '6a', '6b', '6c', '6d', '6e', '7a', '7b']


def contact_sheet():
    from PIL import Image
    files = sorted(f for f in os.listdir(FIGS) if f.startswith('P3_') and f.endswith('.png'))
    if not files: return
    ims = [Image.open(os.path.join(FIGS, f)).convert('RGB') for f in files]
    w, h = 760, 520
    ncol = 5; nrow = int(np.ceil(len(ims) / ncol))
    sheet = Image.new('RGB', (ncol * w, nrow * h), 'white')
    for i, im in enumerate(ims):
        im = im.resize((w, h), Image.LANCZOS)
        sheet.paste(im, ((i % ncol) * w, (i // ncol) * h))
    sheet.save(os.path.join(FIGS, 'ALL_FIGURES.png'))
    print('  wrote ALL_FIGURES.png (%d figures)' % len(ims))


if __name__ == '__main__':
    want = sys.argv[1:] or ORDER
    for k in want:
        fn = globals().get('f' + k)
        if fn is None:
            print('no figure', k); continue
        try:
            fn()
        except Exception as e:
            import traceback; traceback.print_exc()
            print('FAILED', k, e)
    if not sys.argv[1:]:
        derived()
        contact_sheet()
