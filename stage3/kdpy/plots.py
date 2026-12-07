"""
plots -- one function per figure. Each takes the summary of its analysis and the Config,
writes figures/<name>.png at cfg.dpi and returns the paths. Every error bar / shaded band is
the spread (sd) over seeds, or over band x seed where the unit is a band of a seed; never over
rays or caustics. On log axes zeros are not drawn: the line breaks there.

P1-P8 are the reviewer's draft figures (drafts/p*.py), ported:
  Analysis 4: P1 weak_stretch_vs_lognormal, P3 folds_after_focusing_kicks, P4 caustics_vs_kaplan
  Analysis 6B: P2 comeback_nearness_and_lean
  Analysis 3: P5 branch_births_by_cycle, P6 weak_stretch_over_time, P7 cutoff_S_star
  Analysis 2: P8 band_blurs_folds
Differences from the drafts: shaded bands are the sd (drafts: min-max range); P3 panel C uses
every seed and band; P6, P7 have the extra variants the fix prompt asks for.
"""
import os
import warnings
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from . import bands as B

BLUE, ORNG, INK, INK2, GRAY, GRID = '#257de0', '#f47230', '#191919', '#666666', '#9c9c9c', '#e6e6e6'
GREEN, PURPLE, GRN = '#2a9d5c', '#8a4fd1', '#1b9e77'
MODE_COL = {'annealed': BLUE, 'quenched': ORNG, 'cosine': GREEN}
MODE_MK = {'annealed': 'o', 'quenched': 's', 'cosine': '^'}
THR_COL = {1.5: '#9ecae1', 2.0: BLUE, 3.0: '#08306b'}
W_COL = {2: ORNG, 4: GRN, 8: '#7a4fd6'}
QCOL = ['#c6dbef', '#6baed6', '#2171b5', '#08306b']          # least -> most stretched
ROWS_COL = ['#fdd0a2', '#fd8d3c', '#d94801', '#7f2704']
plt.rcParams.update({'font.size': 11, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.titlesize': 12, 'axes.titleweight': 'bold',
                     'axes.titlelocation': 'left', 'axes.spines.top': False, 'axes.spines.right': False,
                     'legend.frameon': False, 'legend.fontsize': 9.5})


def _ax_style(axs):
    for a in np.atleast_1d(axs).flat:
        a.grid(True, color=GRID, lw=0.8)
        a.set_axisbelow(True)


def _save(f, cfg, name):
    p = cfg.path(cfg.figures_dir, name)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    f.savefig(p, dpi=cfg.dpi)
    plt.close(f)
    return p


def _pos(y):
    """y with values <= 0 (or not finite) set to NaN: on a log axis the line breaks there"""
    y = np.asarray(y, float).copy()
    y[~(y > 0)] = np.nan
    return y


def _band(a, x, Y, col, ls='-', lab=None, lw=2, log=False, ms=4):
    """mean over the first axis, shaded +- sd over it (seeds, or band x seed)"""
    Y = np.atleast_2d(np.asarray(Y, float))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        mu = np.nanmean(Y, 0)
        sd = np.nanstd(Y, 0, ddof=1) if Y.shape[0] > 1 else None
    lo = hi = None
    if sd is not None:
        lo, hi = mu - sd, mu + sd
    if log:
        mu = _pos(mu)
        if sd is not None:
            lo, hi = _pos(lo), _pos(hi)
    if sd is not None:
        a.fill_between(x, lo, hi, color=col, alpha=0.15, lw=0)
    a.plot(x, mu, ls, color=col, lw=lw, label=lab, ms=ms)
    return mu


def _ms(v):
    v = np.asarray(v, float).ravel()
    v = v[np.isfinite(v)]
    if v.size == 0:
        return np.nan, np.nan
    return v.mean(), (v.std(ddof=1) if v.size > 1 else 0.0)


def _pick(summ):
    """the annealed summary if there is one, else the first mode's: (mode, sm)"""
    if 'annealed' in summ['modes']:
        return 'annealed', summ['modes']['annealed']
    m = next(iter(summ['modes']))
    return m, summ['modes'][m]


def _head(f, title, sub, x=0.06, y=0.94):
    f.text(x, y, title, fontsize=13, weight='bold', color=INK)
    f.text(x, y - 0.04, sub, fontsize=9.5, color=INK2)


def _src_col(name):
    if name == 'line':
        return BLUE
    if name == 'band':
        return ORNG
    return GRAY


def _src_label(name):
    if name == 'line':
        return 'single launched line'
    if name == 'band':
        return 'thick band'
    return '%s-row band' % name[4:]


# ------------------------------------------------------------------ Analysis 1
def a1_brightness_vs_stretch(summ, cfg):
    mode, sm = _pick(summ)
    w = sm['width']
    cen = 0.5 * (sm['bins'][1:] + sm['bins'][:-1])
    f, ax = plt.subplots(1, 3, figsize=(20, 6.0), gridspec_kw=dict(width_ratios=[1, 1, 1.1]))
    plt.subplots_adjust(wspace=0.25, top=0.8, bottom=0.17, left=0.05, right=0.99)
    _ax_style(ax)
    srcs = sm['sources']
    for a, pred, xl in ((ax[0], 'lnS', 'ln S at the caustic'), (ax[1], 'r', 'r at the caustic (stretching along the line)')):
        if pred in sm['points']:
            x, y = sm['points'][pred]
            a.plot(x, y, '.', color=BLUE, ms=1.5, alpha=0.2)
        for name in srcs:
            Y = sm['binned'].get((name, pred))
            if Y is None:
                continue
            col = _src_col(name) if not name.startswith('rows') else ROWS_COL[min(srcs.index(name) - 1, 3) % 4]
            mu = _band(a, cen, Y, col, '-o', '%s, bin means' % _src_label(name), lw=1.8 if name == 'line' else 1.3)
            if name == 'line':
                per = sm['fits'][(name, pred, 'main')]
                s, ss = _ms([p['slope'] for p in per])
                c0, _ = _ms([p['icpt'] for p in per])
                ok = np.isfinite(mu)
                if np.isfinite(s) and ok.any():
                    xx = np.linspace(cen[ok].min(), cen[ok].max(), 50)
                    a.plot(xx, c0 + s * xx, '-', color=INK, lw=2, label='single line fit: slope %.2f ± %.2f' % (s, ss))
                    xm, ym = cen[ok].mean(), np.nanmean(mu[ok])
                    a.plot(xx, ym - (xx - xm), ':', color=INK2, lw=1.4, label='Kaplan: slope -1')
        a.set_xlabel(xl)
        a.set_ylabel('ln(amount next to the caustic), b = %d px' % w)
        a.legend(loc='upper right', fontsize=8.3)
    ax[0].set_title('A  Brightness against S at the caustic')
    ax[1].set_title('B  Brightness against e^r at the caustic')
    a = ax[2]
    labs = []
    for i, name in enumerate(srcs):
        for j, (pred, kind, mk, fill, nm) in enumerate((('lnS', 'main', 'o', True, 'ln(amount) vs ln S'),
                                                         ('r', 'main', 's', True, 'ln(amount) vs r'),
                                                         ('lnS', 'excess', 'o', False, 'ln(amount - 1) vs ln S (secondary)'),
                                                         ('r', 'excess', 's', False, 'ln(amount - 1) vs r (secondary)'))):
            for mi, (md, smm) in enumerate(summ['modes'].items()):
                per = smm['fits'].get((name, pred, kind))
                if per is None:
                    continue
                m, s = _ms([p['slope'] for p in per])
                col = MODE_COL.get(md, INK)
                a.errorbar(i + 0.15 * j - 0.22 + 0.04 * mi, m, yerr=s, fmt=mk, color=col, capsize=2, ms=6,
                           mfc=col if fill else 'white',
                           label=('%s: %s' % (md, nm)) if i == 0 else None)
        labs.append(_src_label(name).replace(' ', '\n', 1))
    a.axhline(-1, color=INK, lw=1.5, ls='--', label='Kaplan: -1')
    a.axhline(0, color=INK2, lw=0.8)
    a.set_xticks(range(len(srcs)))
    a.set_xticklabels(labs, fontsize=9)
    a.set_ylabel('slope (per seed; mean ± spread over seeds)')
    a.set_title('C  Slope by brightness source')
    a.legend(loc='lower left', fontsize=7.8)
    cn = sm['counts']
    drop = '; '.join('%s: %d of %d dropped for amount <= 1' % (_src_label(n), cn[n]['excess_dropped'], cn[n]['total'])
                     for n in srcs)
    _head(f, 'Does a fold\'s brightness follow 1/s? Every caustic of the three exact centre lines (%s).' % mode,
          'Brightness = amount in the caustic\'s strip or a neighbour at its moment. Main: ln(amount), nothing dropped. '
          'Secondary (open markers) ln(amount - 1): %s.' % drop, x=0.05)
    return [_save(f, cfg, 'a1_brightness_vs_stretch.png')]


# ------------------------------------------------------------------ Analysis 2
def a2_stripwidth(summ, cfg):
    from .a2_stripwidth import PAIRS, WINDOWS
    f, ax = plt.subplots(1, 2, figsize=(15, 5.8))
    plt.subplots_adjust(wspace=0.22, top=0.8, bottom=0.14, left=0.06, right=0.99)
    _ax_style(ax)
    a = ax[0]
    _, sm0 = _pick(summ)
    srcs = sm0['sources']
    for j, (w1, w2) in enumerate(PAIRS):
        a.plot([j - 0.38, j + 0.38], [(w1 / w2) ** -0.5] * 2, '-', color=INK, lw=2.2,
               label='Kaplan b^(-1/2)' if j == 0 else None)
    for mi, (mode, sm) in enumerate(summ['modes'].items()):
        for si, name in enumerate(srcs):
            col = _src_col(name) if not name.startswith('rows') else ROWS_COL[(si - 2) % 4]
            for j, (w1, w2) in enumerate(PAIRS):
                v = sm['exr'].get((name, w1, w2))
                if v is None:
                    continue
                m, s = _ms(v)
                a.errorbar(j - 0.3 + 0.6 * si / max(len(srcs) - 1, 1) + 0.03 * mi, m, yerr=s,
                           fmt=MODE_MK.get(mode, 'o'), color=col, capsize=3, ms=6,
                           label='%s, %s' % (mode, _src_label(name)) if j == 0 else None)
    a.axhline(1, color=GRAY, lw=0.8)
    a.set_xticks(range(len(PAIRS)))
    a.set_xticklabels(['E(%d) / E(%d)' % p for p in PAIRS])
    a.set_ylabel('median ratio of excess brightness E = amount - 1\n(same caustic, per seed)')
    a.set_title('A  Same caustic, three strip widths')
    a.legend(loc='upper right', fontsize=8)
    a = ax[1]
    for mi, (mode, sm) in enumerate(summ['modes'].items()):
        for si, name in enumerate(srcs):
            col = _src_col(name) if not name.startswith('rows') else ROWS_COL[(si - 2) % 4]
            mu, sd = [], []
            for wa, wb in WINDOWS:
                m, s = _ms(sm['exr_win'].get((name, 2, 8, wa, wb), [np.nan]))
                mu.append(m)
                sd.append(s)
            a.errorbar(np.arange(len(WINDOWS)) + 0.05 * si + 0.02 * mi, mu, yerr=sd, fmt='-' + MODE_MK.get(mode, 'o'),
                       color=col, capsize=3, lw=1.6, alpha=1 if mi == 0 else 0.6,
                       label='%s, %s' % (mode, _src_label(name)))
    a.axhline(2, color=INK, lw=2, ls='--', label='Kaplan: 2')
    a.axhline(1, color=GRAY, lw=0.8)
    a.set_xticks(range(len(WINDOWS)))
    a.set_xticklabels(['cycles %d-%d' % w for w in WINDOWS])
    a.set_ylabel('median E(2) / E(8)')
    a.set_title('B  2-px against 8-px strips, by time')
    a.legend(loc='upper right', fontsize=8)
    _head(f, 'Does brightness scale as b^(-1/2)? Single launched lines against the band.',
          'Caustics with both excesses > 0 (the CSV gives how many were left out). Error bars: spread over seeds.',
          x=0.06)
    return [_save(f, cfg, 'a2_stripwidth.png')]


def p8_band_blurs_folds(summ, cfg):
    sm = summ['modes'].get('annealed')
    if sm is None or 'p8' not in sm:
        return []
    d = sm['p8']
    widths = [int(w) for w in d['widths']]
    xs = float(d['x_star'])
    lo, hi = xs - 60, xs + 60
    f, ax = plt.subplots(1, 3, figsize=(16.5, 5.4), gridspec_kw=dict(width_ratios=[1, 1, 0.8]))
    plt.subplots_adjust(left=0.05, right=0.99, top=0.8, bottom=0.13, wspace=0.27)
    _ax_style(ax)
    nrow = len(d['p0'])
    for a, src, ttl in ((ax[0], 'line', 'A  One launched line (one angle)'),
                        (ax[1], 'band', 'B  The %d-row band (%d angles)' % (nrow, nrow))):
        for w, pk in zip(widths, d['peaks_' + src]):
            a.step(d['%s_w%d_x' % (src, w)], d['%s_w%d_a' % (src, w)], where='post', color=W_COL.get(w, INK), lw=1.8,
                   label='%d-px strips: peak %.1f' % (w, pk))
        a.axvline(xs, color=INK2, lw=0.8, ls=':')
        a.set_xlim(lo, hi)
        a.set_xlabel('x (px)')
        a.set_ylabel('brightness (1 = even spread)')
        a.set_title(ttl)
        a.legend(loc='upper right')
    ymax = max(ax[0].get_ylim()[1], ax[1].get_ylim()[1])
    ax[0].set_ylim(0, ymax)
    ax[1].set_ylim(0, ymax)
    a = ax[2]
    a.plot(d['pos'], d['p0'], 'o', color=BLUE, ms=4)
    a.axvline(xs, color=INK2, lw=0.8, ls=':')
    a.set_xlim(lo, hi)
    a.set_xlabel('x where this row\'s fold edge sits (px)')
    a.set_ylabel('launch momentum p0 of the row (px)')
    a.set_title('C  Each row folds at a different place')
    a.text(0.03, 0.96, 'spread of the edge: %.0f px (5th-95th percentile)' % d['spread'], transform=a.transAxes,
           fontsize=10, color=INK, va='top')
    _head(f, 'Why the band hides the strip-width effect: its rows fold at slightly different places',
          'Annealed, seed %d, red band, end of cycle %d. Same fold seen three ways; one seed, so no spread. '
          'Dotted: the fold edge of the line launched at y = %.1f.' % (int(cfg.p8_seed), int(d['cycle']), d['line_y']),
          x=0.05)
    return [_save(f, cfg, 'P8_band_blurs_folds.png')]


# ------------------------------------------------------------------ Analysis 3
def p5_branch_births_by_cycle(summ, cfg):
    mode, sm = _pick(summ)
    C = sm['cycles']
    cyc = np.arange(C) + 0.5
    thrs = [float(t) for t in cfg.thresholds]
    f, ax = plt.subplots(1, 2, figsize=(14, 5.4))
    plt.subplots_adjust(left=0.07, right=0.98, top=0.8, bottom=0.13, wspace=0.25)
    _ax_style(ax)
    a = ax[0]
    wd = 0.84 / max(len(thrs), 1)
    for i, thr in enumerate(thrs):
        key = 'band_%s_w4' % B.tkey(thr)
        if key not in sm['births']:
            continue
        U_ = sm['births_units'][key]
        sd = U_.std(0, ddof=1) if U_.shape[0] > 1 else None
        a.bar(cyc + (i - (len(thrs) - 1) / 2) * wd, sm['births'][key], width=wd, color=THR_COL.get(thr, INK),
              yerr=sd, capsize=1.5, error_kw=dict(lw=0.8, ecolor=INK2), label='brightness ≥ %g' % thr)
    a.set_xlabel('cycle the branch was born')
    a.set_ylabel('new branches per cycle (per band)')
    a.set_xlim(0, C)
    a.set_title('A  New branches per cycle')
    a.legend(loc='upper right')
    a.text(0.98, 0.62, 'last cycle is low only because a branch\nmust last 1 cycle to count', transform=a.transAxes,
           ha='right', fontsize=9, color=INK2)
    a = ax[1]
    for thr in thrs:
        key = 'band_%s_w4' % B.tkey(thr)
        if key in sm['share_units']:
            _band(a, cyc, 100 * sm['share_units'][key], THR_COL.get(thr, INK), '-o',
                  'thick band, brightness ≥ %g' % thr, lw=2 if thr == 2 else 1.3)
    key = 'line_thr20_w4'
    if key in sm['share_units']:
        _band(a, cyc, 100 * sm['share_units'][key], ORNG, '--', 'single line, brightness ≥ 2', lw=1.6)
    a.set_xlabel('cycle')
    a.set_ylabel('% of caustics inside a branch (4-px strips)')
    a.set_xlim(0, C)
    a.set_ylim(0, 100)
    a.set_title('B  Caustics keep multiplying, but fewer sit in a branch')
    a.legend(loc='upper right', fontsize=9)
    n = len(sm['seeds'])
    _head(f, 'Branches keep being born; what collapses is the chance that a fold becomes one',
          '%s, %d seed(s) x 3 bands, 4-px strips; branch = connected region at or above the brightness lasting ≥ 1 '
          'cycle. Error bars and bands: spread over band x seed.' % (mode, n), x=0.07, y=0.93)
    return [_save(f, cfg, 'P5_branch_births_by_cycle.png')]


def p6_weak_stretch_over_time(summ, cfg):
    mode, sm = _pick(summ)
    if not sm['p6']:
        return []
    xc = np.array([0.5 * (a + b) for a, b in sm['windows6']])
    C = sm['cycles']
    f, ax = plt.subplots(2, 2, figsize=(14, 10))
    plt.subplots_adjust(left=0.07, right=0.98, top=0.87, bottom=0.07, wspace=0.25, hspace=0.35)
    _ax_style(ax)
    names = ['least-stretched quarter', '2nd quarter', '3rd quarter', 'most-stretched quarter']
    band, line = 'band_thr20_w4', 'line_thr20_w4'
    a = ax[0, 0]
    d = sm['p6'].get((band, 'lnS'))
    if d is not None:
        for q in range(4):
            _band(a, xc, 100 * d['Q'][:, :, q], QCOL[q], '-o', names[q], lw=2.2)
    a.set_xlabel('cycle (%d-cycle windows)' % int(cfg.p6_width))
    a.set_ylabel('% of caustics inside a branch')
    a.set_ylim(0, 100)
    a.set_xlim(0, C)
    a.set_title('A  Ranked by ln S within each window (thick band, ≥ 2)')
    a.legend(loc='upper right')
    for a, pred, ttl in ((ax[0, 1], 'lnS', 'B  Least minus most stretched, ranked by ln S'),
                         (ax[1, 0], 'r', 'C  Same, ranked by r (stretching along the line)')):
        a.axhline(0, color=INK2, lw=0.8)
        d = sm['p6'].get((band, pred))
        if d is not None:
            for row in d['diff']:
                a.plot(xc, row, color=BLUE, alpha=0.25, lw=1)
            a.plot(xc, d['diff_mean'], '-o', color=BLUE, lw=2.4, ms=5,
                   label='thick band: mean of %d (seed x band); thin: each' % d['diff'].shape[0])
        d = sm['p6'].get((line, pred))
        if d is not None:
            _band(a, xc, d['diff'], ORNG, '--s', 'single line (b = 4), mean ± spread over band x seed', lw=1.8)
        a.set_xlabel('cycle (%d-cycle windows)' % int(cfg.p6_width))
        a.set_ylabel('least-stretched minus most-stretched (points)')
        a.set_xlim(0, C)
        a.set_title(ttl)
        a.legend(loc='upper right', fontsize=8.8)
    a = ax[1, 1]
    a.axhline(1, color=INK2, lw=0.8)
    for key, col, nm in ((band, BLUE, 'thick band'), (line, ORNG, 'single line')):
        for pred, ls in (('lnS', '-o'), ('r', '--s')):
            d = sm['p6'].get((key, pred))
            if d is not None:
                _band(a, xc, d['ratio'], col, ls, '%s, ranked by %s' % (nm, 'ln S' if pred == 'lnS' else 'r'),
                      lw=2 if pred == 'lnS' else 1.4, log=True)
    a.set_yscale('log')
    a.set_xlabel('cycle (%d-cycle windows)' % int(cfg.p6_width))
    a.set_ylabel('least-stretched / most-stretched')
    a.set_xlim(0, C)
    a.set_title('D  As a ratio instead of a difference')
    a.legend(loc='upper left', fontsize=8.8)
    _head(f, 'Weak stretching helps a fold be part of a branch from the start, not only after cycle 10',
          '%s, %d seed(s) x 3 bands. Every caustic of the exact centre lines (folds > %g px, every 0.25 cycle); '
          '"inside a branch": brightness ≥ 2, 4-px strips. Windows with < 40 caustics skipped.' % (
              mode, len(sm['seeds']), cfg.minpx), x=0.07, y=0.95)
    return [_save(f, cfg, 'P6_weak_stretch_over_time.png')]


def p7_cutoff_S_star(summ, cfg):
    from .a3_cusp_to_branch import P7_CEN
    mode, sm = _pick(summ)
    wins = sm['windows7']
    wm = wins[0]
    S = np.exp(P7_CEN)
    f, ax = plt.subplots(2, 3, figsize=(18, 10.5))
    plt.subplots_adjust(left=0.05, right=0.99, top=0.87, bottom=0.07, wspace=0.28, hspace=0.38)
    _ax_style(ax)

    def curve(a, key, col, lab, ls='-o', lw=2):
        p = sm['p7'].get((key, wm))
        if p is None:
            return
        hs = sm['halfway'][(key, wm)][0]
        a.plot(S, 100 * p, ls, color=col, lw=lw, ms=3.5, label='%s: halfway at S ≈ %.0f' % (lab, hs))

    def fin(a, ttl, yl='% inside a branch'):
        a.set_xscale('log')
        a.set_xlim(1, 2e4)
        a.set_ylim(0, 100)
        a.set_xlabel('S at the caustic')
        a.set_ylabel('%s (cycles %d-%d)' % (yl, wm[0], wm[1]))
        a.set_title(ttl)
        a.legend(loc='upper right', fontsize=8.5)
    thrs = [float(t) for t in cfg.thresholds]
    ws = [int(w) for w in cfg.strip_widths]
    for thr in thrs:
        curve(ax[0, 0], 'band_%s_w4' % B.tkey(thr), THR_COL.get(thr, INK), 'brightness ≥ %g' % thr)
    fin(ax[0, 0], 'A  Thick band, 4-px strips: a gradual fall, then a floor')
    for w in ws:
        curve(ax[0, 1], 'line_thr20_w%d' % w, W_COL.get(w, INK), '%d-px strips' % w)
    fin(ax[0, 1], 'B  Single line, brightness ≥ 2', '% inside a single-line branch')
    # C: table
    a = ax[0, 2]
    rows = [('band_%s_w4' % B.tkey(t), 'band, ≥ %g' % t) for t in thrs] + \
           [('line_thr20_w%d' % w, 'line, %d px' % w) for w in ws]
    rows = [r for r in rows if (r[0], wm) in sm['halfway']]
    tab = np.array([[sm['halfway'][(k, w)][0] for w in wins] for k, _ in rows]) if rows else np.zeros((0, len(wins)))
    with np.errstate(divide='ignore', invalid='ignore'):
        a.imshow(np.log10(tab), cmap='Blues', aspect='auto', vmin=0, vmax=2)
    for i in range(tab.shape[0]):
        for j in range(tab.shape[1]):
            a.text(j, i, '%.0f' % tab[i, j] if np.isfinite(tab[i, j]) else '-', ha='center', va='center',
                   color='white' if np.isfinite(tab[i, j]) and tab[i, j] > 30 else INK, fontsize=11)
    a.set_xticks(range(len(wins)))
    a.set_xticklabels(['cycles %d-%d' % w for w in wins], fontsize=9)
    a.set_yticks(range(len(rows)))
    a.set_yticklabels([r[1] for r in rows])
    a.set_title('C  Halfway S by threshold, strip width, time')
    a.grid(False)
    # D: band thickness
    a = ax[1, 0]
    curve(a, 'line_thr20_w4', BLUE, '1 row (single line)')
    ns = [n for n in B.rows_series(cfg) if n != 1]
    for i, n in enumerate(ns):
        curve(a, 'rows%d_thr20_w4' % n, ROWS_COL[i % 4], '%d rows, 1 px apart' % n)
    curve(a, 'band_thr20_w4', INK, 'thick band (rows every %g px)' % cfg.dy, ls='--', lw=1.6)
    fin(a, 'D  Band thickness (BAND_ROWS), ≥ 2, 4-px strips')
    # E: peak definition
    a = ax[1, 1]
    for w in ws:
        curve(a, 'peakline_thr20_w%d' % w, W_COL.get(w, INK), 'single line, %d px' % w)
    for thr in thrs:
        curve(a, 'peakband_%s_w4' % B.tkey(thr), THR_COL.get(thr, INK), 'band ≥ %g, 4 px' % thr, ls='--', lw=1.4)
    fin(a, 'E  Branch = the fold\'s own peak brightness ≥ threshold', '% with peak ≥ threshold')
    # F: halfway S against b, per seed spread
    a = ax[1, 2]
    for key_f, col, mk, nm in (('line_thr20_w%d', BLUE, 'o', 'single line, region'),
                               ('peakline_thr20_w%d', BLUE, 's', 'single line, peak'),
                               ('band_thr20_w%d', ORNG, 'o', 'thick band, region'),
                               ('peakband_thr20_w%d', ORNG, 's', 'thick band, peak')):
        mu, sd, hs = [], [], []
        for w in ws:
            k = (key_f % w, wm)
            hs.append(sm['halfway'][k][0] if k in sm['halfway'] else np.nan)
            m, s = _ms(sm['halfway_seed'].get(k, [np.nan]))
            mu.append(m)
            sd.append(s)
        a.errorbar(np.array(ws) * (1.04 if 'peak' in key_f else 1.0), hs, yerr=sd, fmt='-' + mk, color=col,
                   mfc=col if 'peak' not in key_f else 'white', capsize=3, lw=1.6, label=nm)
    hs4 = sm['halfway'].get(('peakline_thr20_w4', wm), (np.nan,))[0]
    if np.isfinite(hs4):
        bb = np.array(ws, float)
        a.plot(bb, hs4 * (bb / 4.0) ** -0.5, ':', color=INK, lw=1.4, label='Kaplan: S* ~ b^(-1/2)')
    a.set_xscale('log')
    a.set_yscale('log')
    a.set_xticks(ws)
    a.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    a.set_xlabel('strip width b (px)')
    a.set_ylabel('halfway S (pooled; bars: spread of per-seed values)')
    a.set_title('F  Halfway S against strip width, brightness ≥ 2')
    cl = sm.get('cells', {})
    a.text(0.02, 0.03, '\n'.join('%s: S ~ thr^-%.2f b^-%.2f' % ((k,) + tuple(cl[k])) for k in cl) +
           '\nKaplan: thr^-1 b^-0.5', transform=a.transAxes, fontsize=8.5, color=INK2, va='bottom')
    a.legend(loc='upper right', fontsize=8.3)
    _head(f, 'Is there a cutoff in S, set by the brightness definition?',
          '%s, %d seed(s) x 3 bands, curves pooled (bins with ≥ 100 caustics). Halfway S = S where the chance has fallen '
          'halfway from its value at S < e to its floor (S between e^6 and e^9). No logistic fit.' % (
              mode, len(sm['seeds'])), x=0.05, y=0.95)
    return [_save(f, cfg, 'P7_cutoff_S_star.png')]


# ------------------------------------------------------------------ Analysis 4
def p1_weak_stretch_vs_lognormal(summ, cfg):
    mode, sm = _pick(summ)
    p1 = sm.get('p1')
    if p1 is None or 2.0 not in p1['cuts']:
        return []
    j = p1['cuts'].index(2.0)
    N = p1['N']
    C = N[-1]
    a0, b0 = p1['window']
    f, ax = plt.subplots(1, 2, figsize=(14, 5.6), gridspec_kw=dict(width_ratios=[1.5, 1]))
    plt.subplots_adjust(left=0.07, right=0.98, top=0.8, bottom=0.12, wspace=0.25)
    _ax_style(ax)
    a = ax[0]
    m, s = p1['meas']
    _band(a, N, p1['share'][:, j], BLUE, '-', 'our map (mean of %d seeds): decays %.3f ± %.3f per cycle' % (
        len(p1['seeds']), m, s), lw=2.2, log=True)
    a.plot(N, _pos(p1['logn'][2.0]), '--', color=INK, lw=1.8,
           label='log-normal curve (Kaplan Eq. 4), same λ and D: %.3f' % p1['logn_rate'][2.0])
    rm_m, rm_s = p1['rm_rate']
    _band(a, N[:p1['rm'].shape[2]], p1['rm'][:, j], ORNG, ':', 'independent random matrices, same slopes: %.3f' % rm_m,
          lw=2.2, log=True)
    a.set_yscale('log')
    a.set_xlim(0, C)
    a.set_ylim(1e-4, 1.2)
    a.set_xlabel('cycle N')
    a.set_ylabel('share of rays with S ≤ 2')
    a.set_title('A  Weakly stretched rays disappear faster than log-normal theory says')
    a.legend(loc='lower left', fontsize=9)
    a.text(0.98, 0.97, 'λ = %.3f, D = %.3f per cycle (measured, cycles %d-%d)\nlog-normal long-time rate λ²/2D = %.3f\n'
           'measured = %.1f× the log-normal curve over cycles %d-%d\nmeasured = %.1f× its long-time rate' % (
               p1['lam'], p1['D'], a0, b0, p1['longtime'], p1['x_curve'], a0, b0, p1['x_long']),
           transform=a.transAxes, ha='right', va='top', fontsize=9.5, color=INK2)
    a = ax[1]
    cuts = p1['cuts']
    x = np.arange(len(cuts))
    rr = p1['rates']
    mu = np.nanmean(rr, 0)
    sd = np.nanstd(rr, 0, ddof=1) if rr.shape[0] > 1 else 0 * mu
    a.errorbar(x, mu, yerr=sd, fmt='o', color=BLUE, ms=7, capsize=3, label='our map, spread over seeds')
    a.plot(x, [p1['logn_rate'][c] for c in cuts], '_', color=INK, ms=16, mew=2, label='log-normal curve, same cut')
    a.plot(x, np.nanmean(p1['rm_rates'], 0), 'x', color=ORNG, ms=8, mew=2, label='random matrices, same cut')
    a.axhline(p1['longtime'], ls='--', color=INK2, lw=1.2, label='log-normal long-time λ²/2D')
    a.set_xticks(x)
    a.set_xticklabels(['S ≤ %g' % c for c in cuts], fontsize=9)
    a.set_ylim(0, max(0.13, np.nanmax(mu + sd) * 1.15 if np.isfinite(mu).any() else 0.13))
    a.set_ylabel('decay per cycle (cycles %d-%d)' % (a0, b0))
    a.set_title('B  Every cutoff gives about the same rate')
    a.legend(loc='lower right', fontsize=8.8)
    _head(f, 'Weak stretch: faster than log-normal, as a product of independent random matrices',
          '%s, rays every %d px, %d seeds, %d cycles. Band and error bars: spread over seeds.' % (
              mode, cfg.tracer_step, len(p1['seeds']), C), x=0.07, y=0.93)
    return [_save(f, cfg, 'P1_weak_stretch_vs_lognormal.png')]


def p3_folds_after_focusing_kicks(summ, cfg):
    mode, sm = _pick(summ)
    p3 = sm.get('p3')
    if p3 is None or p3['example']['F'].shape[0] == 0 or p3['example']['lag_t'].size == 0:
        return []
    ex = p3['example']
    F = np.asarray(ex['F'], float)
    nk = F.shape[0]
    lt, lf = ex['lag_t'], ex['lag_fold']
    R = B.R
    x4 = np.arange(F.shape[1]) / float(cfg.line_dens)
    x2 = np.arange(lf.shape[1]) / float(cfg.lag_dens)
    zw = 480
    sel = (lt > 2) & (lt <= 6)
    fa = lf[sel].sum(0) if sel.any() else lf.sum(0)
    win = int(zw * cfg.lag_dens)
    cs = np.convolve(np.r_[fa, fa[:win]], np.ones(win), 'valid')[:fa.size]
    z0 = min(int(np.argmax(cs)) / float(cfg.lag_dens), R - zw)
    z1 = z0 + zw
    f, ax = plt.subplots(2, 2, figsize=(15, 9.4), gridspec_kw=dict(width_ratios=[1.6, 1], height_ratios=[1, 1]))
    plt.subplots_adjust(left=0.06, right=0.98, top=0.88, bottom=0.08, hspace=0.42, wspace=0.34)
    nrm = TwoSlopeNorm(vcenter=0, vmin=-1.2, vmax=1.2)

    def panel(a, x_lo, x_hi, title):
        i4 = (x4 >= x_lo) & (x4 < x_hi)
        i2 = (x2 >= x_lo) & (x2 < x_hi)
        im = a.imshow(np.repeat(F[:, i4], 4, axis=0), origin='lower', aspect='auto', cmap='RdBu_r', norm=nrm,
                      extent=[x_lo, x_hi, 0, nk], interpolation='nearest')
        if i2.sum() > 1 and lt.size > 1:
            T, X = np.meshgrid(lt, x2[i2], indexing='ij')
            Z = lf[:, i2].astype(float)
            if Z.max() > 0:
                a.contourf(X, T, Z, levels=[0.5, 1.5], colors='none', hatches=['////'])
                a.contour(X, T, Z, levels=[0.5], colors=INK, linewidths=0.9)
        a.set_xlabel('launch position x0 along the red band\'s centre line (px)')
        a.set_ylabel('cycle')
        a.set_title(title)
        return im
    im = panel(ax[0, 0], 0, R, 'A  Kick slope met by each point (colour) and folded parts of the line (hatched)')
    cb = plt.colorbar(im, ax=ax[0, 0], fraction=0.03, pad=0.01)
    cb.set_label('kick slope f = -V″  (blue: focusing)')
    ax[0, 0].axvspan(z0, z1, color='none', ec=INK, lw=1.2, ls='--')
    ax[0, 0].set_xlim(0, R)
    panel(ax[1, 0], z0, z1, 'B  Zoom (dashed box): folds open inside blue, focusing stretches')
    a = ax[0, 1]
    _ax_style(a)
    cyc = np.arange(1, p3['new_last'].shape[1] + 1)
    nu = p3['new_last'].shape[0]
    _band(a, cyc, p3['new_last'], BLUE, '-o', 'points that fold during this cycle: last kick')
    _band(a, cyc, p3['new_last2'], BLUE, '-s', 'same points: mean of last 2 kicks', lw=1.3)
    _band(a, cyc, p3['all'], GRAY, '--', 'all points on the line', lw=1.6)
    nf, na = p3['seed_band'].get((ex['seed'], 0), (None, None))
    if nf is not None:
        a.plot(cyc, nf, '-', color=INK, lw=1, alpha=0.7, label='seed %d, red band alone (panels A, B)' % ex['seed'])
    a.axhline(0, color=INK2, lw=0.8)
    a.set_xlabel('cycle')
    a.set_ylabel('mean kick slope f (negative = focusing)')
    a.set_title('C  Kick slope just before folding, %d lines' % nu)
    a.legend(loc='lower right', fontsize=8.5)
    ax[1, 1].axis('off')
    ax[1, 1].text(0, 0.95, 'How to read this figure', fontsize=12, weight='bold', va='top')
    ax[1, 1].text(0, 0.84, '• Each row is one kick. Colour = the slope of the kick\n   where that point of the line was hit.\n'
                  '   Blue = a valley of the potential = a lens (focusing).\n\n'
                  '• Hatched = the line has tipped over there (a < 0):\n   it is inside a fold. Fold edges are caustics;\n'
                  '   a fold opening is a cusp.\n\n'
                  '• Folds open in and just after blue stretches.\n\n'
                  '• Panel C: mean over %d centre lines (seeds x bands),\n   band = spread over them. Clear for the first '
                  'folds;\n   later folds have mixed histories on one line.\n\n'
                  '• Panels A, B: %s, seed %d, red band, cycles 1-%d.' % (nu, mode, ex['seed'], nk),
                  fontsize=10.2, va='top', color=INK)
    f.text(0.06, 0.95, 'Folds form right after focusing kicks', fontsize=14, weight='bold', color=INK)
    return [_save(f, cfg, 'P3_folds_after_focusing_kicks.png')]


def p4_caustics_vs_kaplan(summ, cfg):
    mode, sm = _pick(summ)
    p4 = sm.get('p4')
    if p4 is None:
        return []
    raw, cln = p4['raw'], p4['cln']
    C = raw.shape[1] - 1
    N = np.arange(C + 1)
    lam, D, kap = p4['lam'], p4['D'], p4['kaplan']
    f, ax = plt.subplots(1, 2, figsize=(14.5, 5.6), gridspec_kw=dict(width_ratios=[1.4, 1]))
    plt.subplots_adjust(left=0.07, right=0.98, top=0.8, bottom=0.13, wspace=0.25)
    _ax_style(ax)
    a = ax[0]
    gs = {}
    for nm in ('short', 'long'):
        gs[nm] = (_ms(p4['g_raw_' + nm]), _ms(p4['g_cln_' + nm]), p4['win_' + nm])
    (rm, rs), (cm, cs), ws = gs['short']
    (rm2, rs2), (cm2, cs2), wl = gs['long']
    ext = lambda m, s, w: ('; cycles %d-%d: %.3f ± %.3f' % (w[0], w[1], m, s)) if np.isfinite(m) else ''
    a.plot(N, _pos(p4['geo_raw']), color=GRAY, lw=1.8,
           label='all caustics, exact count: grows %.3f ± %.3f per cycle (%d-%d)%s' % (rm, rs, ws[0], ws[1], ext(rm2, rs2, wl)))
    a.plot(N, _pos(p4['geo_cln']), color=BLUE, lw=2.4,
           label='folds wider than %g px only: %.3f ± %.3f%s' % (cfg.minpx, cm, cs, ext(cm2, cs2, wl)))
    i0 = ws[0]
    if C >= i0 and np.isfinite(p4['geo_cln'][i0]):
        if np.isfinite(kap):
            a.plot(N[6:], (p4['geo_cln'][i0] * np.exp(kap * (N - i0)))[6:], '--', color=INK, lw=1.8,
                   label='Kaplan (Eq. 6): λ + D/2 = %.3f' % kap)
        if np.isfinite(lam):
            a.plot(N[6:], (p4['geo_cln'][i0] * np.exp(lam * (N - i0)))[6:], ':', color=ORNG, lw=2,
                   label='typical stretching only: λ = %.3f' % lam)
    a.set_yscale('log')
    a.set_xlim(0, C)
    a.set_xlabel('cycle N')
    a.set_ylabel('caustics on one launched line (geometric mean)')
    a.set_title('A  Caustics multiply at about Kaplan\'s rate, far above λ')
    a.legend(loc='upper left', fontsize=8.6)
    if not np.isfinite(kap):
        a.text(0.98, 0.04, 'λ, D not available: they need tracers to cycle %d' % cfg.lamD_fit[1], transform=a.transAxes,
               ha='right', fontsize=9, color=INK2)
    a = ax[1]
    labs = []
    for x, key, col in ((0, 'g_raw_short', GRAY), (1, 'g_cln_short', BLUE), (2, 'g_raw_long', GRAY), (3, 'g_cln_long', BLUE)):
        v = np.asarray(p4[key], float)
        w = p4['win_' + key.split('_')[-1]]
        labs.append('%s\n%d-%d' % ('all' if 'raw' in key else '> %g px' % cfg.minpx, w[0], w[1]))
        ok = np.isfinite(v)
        if not ok.any():
            continue
        a.scatter(np.full(ok.sum(), x) + np.linspace(-0.12, 0.12, ok.sum()), v[ok], color=col, s=20, zorder=3)
        m, s = _ms(v)
        a.errorbar(x + 0.25, m, yerr=s, fmt='o', color=INK, capsize=3)
    if np.isfinite(kap):
        a.axhline(kap, ls='--', color=INK, lw=1.6, label='Kaplan λ + D/2')
    if np.isfinite(lam):
        a.axhline(lam, ls=':', color=ORNG, lw=2, label='λ alone')
    a.set_xticks(range(4))
    a.set_xticklabels(labs, fontsize=9)
    a.set_xlim(-0.5, 3.6)
    a.set_ylabel('growth per cycle')
    a.set_title('B  Each band and seed (dots); mean ± spread')
    a.legend(loc='lower right')
    _head(f, 'The number of caustics grows with the MEAN stretching (Kaplan), not the typical one',
          '%s, %d seed(s) x 3 bands (centre lines), exact piecewise count; the long window only where every cycle is '
          'within the piece budget (%.3g pieces). λ, D: tracers, cycles %d-%d.' % (
              mode, len(p4['seeds']), cfg.max_pieces, cfg.lamD_fit[0], cfg.lamD_fit[1]), x=0.07, y=0.93)
    return [_save(f, cfg, 'P4_caustics_vs_kaplan.png')]


def a4_cusp_isolation_sensitivity(summ, cfg):
    mode, sm = _pick(summ)
    cn = sm.get('cusps')
    if cn is None:
        return []
    isos = cn['isos']
    Cc = cn['cycles']
    icol = ['#08306b', '#2171b5', '#6baed6', '#c6dbef', '#dddddd']
    f, ax = plt.subplots(2, 2, figsize=(14, 10))
    plt.subplots_adjust(left=0.07, right=0.98, top=0.87, bottom=0.07, wspace=0.25, hspace=0.33)
    _ax_style(ax)
    a = ax[0, 0]
    Nc = np.arange(1, Cc + 1)
    for ii, iso in enumerate(isos):
        Y = cn['births'][:, ii, :, 1:].sum(1)                       # seed, cycle
        _band(a, Nc, Y, icol[ii % 5], '-o', 'isolation %g px' % iso, log=True)
    if 'legacy_births' in sm:
        L = sm['legacy_births'][:, :, 1:Cc + 1].sum(1)
        _band(a, np.arange(1, L.shape[1] + 1), L, ORNG, '--', 'old sampled finder (%d points per px)' % cfg.line_dens,
              lw=1.5, log=True)
    a.set_yscale('log')
    a.set_xlabel('cycle')
    a.set_ylabel('cusp births per cycle (3 bands)')
    a.set_title('A  Births per cycle: no plateau in the isolation')
    a.legend(loc='upper left', fontsize=9)
    a = ax[0, 1]
    for ii, iso in enumerate(isos):
        _band(a, Nc[:cn['per_iso'][iso]['rate'].shape[1]], cn['per_iso'][iso]['rate'], icol[ii % 5], '-o',
              'isolation %g px' % iso, log=True)
    a.set_yscale('log')
    a.set_xlabel('cycle')
    a.set_ylabel('births per cycle per 1000 px of current line')
    a.set_title('B  Birth rate per unit of line length')
    a.legend(loc='upper left', fontsize=9)
    a = ax[1, 0]
    ft = [np.nanmean(cn['per_iso'][iso]['first_t'], 1) for iso in isos]
    for ii, iso in enumerate(isos):
        m, s = _ms(ft[ii])
        a.errorbar(ii, m, yerr=s, fmt='o', color=icol[ii % 5], ms=8, capsize=3, mec=INK)
    n0m, n0s = _ms(sm['n0'])
    a.axhspan(n0m - n0s, n0m + n0s, color=GRAY, alpha=0.2, lw=0)
    a.axhline(n0m, color=INK, ls='--', lw=1.4, label='n0 = kappa^(-2/3) = %.2f (kappa %.3f)' % (n0m, _ms(sm['kappa'])[0]))
    a.set_xticks(range(len(isos)))
    a.set_xticklabels(['%g px' % i for i in isos])
    a.set_xlabel('isolation required')
    a.set_ylabel('first birth (cycles), mean over bands')
    a.set_title('C  First birth')
    txt = ['isolation %g px: single lens Pearson %.2f ± %.2f, median t/n_lens %.2f ± %.2f' % (
        (iso,) + _ms(cn['per_iso'][iso]['pearson']) + _ms(cn['per_iso'][iso]['median_ratio'])) for iso in isos]
    a.text(0.02, 0.03, '\n'.join(txt), transform=a.transAxes, fontsize=8.3, color=INK2, va='bottom')
    a.legend(loc='upper right', fontsize=9)
    a = ax[1, 1]
    wd = 0.8 / (len(isos) + 1)
    for ii, iso in enumerate(isos):
        for m in (1, 2, 3):
            mu, s = _ms(cn['per_iso'][iso]['slope_last'][m])
            a.bar(m + (ii - len(isos) / 2) * wd, mu, width=wd, yerr=s, capsize=2, color=icol[ii % 5],
                  label='births, isolation %g px' % iso if m == 1 else None, edgecolor=INK, lw=0.4)
    for m in (1, 2, 3):
        mu, s = _ms(sm['slopes_all'][m])
        a.bar(m + (len(isos) / 2) * wd, mu, width=wd, yerr=s, capsize=2, color='white', hatch='//', edgecolor=INK2,
              label='all centre-line points' if m == 1 else None)
    a.axhline(0, color=INK2, lw=0.8)
    a.set_xticks([1, 2, 3])
    a.set_xticklabels(['last kick', 'last 2', 'last 3'])
    a.set_ylabel('mean kick slope f before the birth')
    a.set_title('D  Kick slope met before the birth')
    a.legend(loc='lower right', fontsize=8.5)
    _head(f, 'Cusp births are a secondary output: every number moves with the isolation required',
          '%s, %d seed(s) x 3 bands, exact lines cleaned at %g px. No claim rests on one isolation value; caustics '
          '(P4) are the robust count. Bands and error bars: spread over seeds.' % (
              mode, len(sm['seeds']), cfg.minpx), x=0.07, y=0.95)
    return [_save(f, cfg, 'a4_cusp_isolation_sensitivity.png')]


# ------------------------------------------------------------------ Analysis 5
def a5_branch_decay(summ, cfg):
    sm = summ['modes'].get('annealed')
    if sm is None:
        return []
    f, ax = plt.subplots(2, 3, figsize=(20, 11))
    plt.subplots_adjust(wspace=0.27, hspace=0.36, top=0.88, bottom=0.08, left=0.05, right=0.99)
    _ax_style(ax)
    C = sm['cycles']
    NS = sm['nsub']
    w0 = tuple(cfg.a5_windows[0])
    tt = np.arange(sm['low'].shape[1]) / NS

    def fitline(a, what, thr, x, Y):
        v = sm['main'].get((what, thr) + w0)
        if v is None or not np.isfinite(v[0]):
            return
        mu = np.nanmean(Y, 0)
        sel = (x >= w0[0]) & (x < w0[1]) & (mu > 0)
        if sel.sum() >= 3:
            c0 = np.polyfit(x[sel], np.log(mu[sel]), 1)
            xx = x[(x >= w0[0]) & (x < w0[1])]
            a.plot(xx, np.exp(np.polyval(c0, xx)), ':', color=INK, lw=1.4)
    a = ax[0, 0]
    for thr, Y in sm['alive'].items():
        x = np.arange(C) + 0.5
        _band(a, x, Y, THR_COL.get(thr, INK), '-', 'brightness ≥ %g' % thr, log=True)
        v = sm['main'].get(('branches', thr) + w0)
        if v is not None and np.isfinite(v[0]):
            N = np.arange(*w0)
            mu = Y.mean(0)[w0[0]:w0[1]]
            ok = mu > 0
            if ok.sum() >= 3:
                c0 = np.polyfit(N[ok], np.log(mu[ok]), 1)
                a.plot(N + 0.5, np.exp(np.polyval(c0, N)), ':', color=INK, lw=1.4)
    a.set_yscale('log')
    a.set_xlabel('cycle')
    a.set_ylabel('branch regions alive at mid-cycle (all bands)')
    a.set_title('A  Count of branch regions (b = 4); dotted: fit %d-%d' % w0)
    a.legend(loc='upper right')
    for a, what, key, yl, ttl in ((ax[0, 1], 'material share', 'matshare', 'share of band material inside branches',
                                   'B  Material inside branches'),
                                  (ax[0, 2], 'excess', 'excess', 'excess brightness above the threshold,\n'
                                   'summed inside branches, per strip', 'C  Excess brightness inside branches')):
        for thr, Y in sm[key].items():
            _band(a, tt, Y, THR_COL.get(thr, INK), '-', 'brightness ≥ %g' % thr, log=True)
            fitline(a, what, thr, tt, Y)
        a.set_yscale('log')
        a.set_xlabel('cycle')
        a.set_ylabel(yl)
        a.set_title(ttl + '; dotted: fit %d-%d' % w0)
        a.legend(loc='upper right')
    a = ax[1, 0]
    for ci, c in enumerate(B.LOW_C):
        _band(a, tt, sm['low'][:, :, ci], THR_COL.get(c, INK), '-', 'band share with S ≤ %g' % c, log=True)
    _band(a, np.arange(sm['lattice_S2'].shape[1]), sm['lattice_S2'], INK, '--', 'whole lattice, S ≤ 2', lw=1.5, log=True)
    a.set_yscale('log')
    a.set_xlabel('cycle')
    a.set_ylabel('share of material')
    a.set_title('D  Weakly stretched share')
    a.legend(loc='lower left')
    a = ax[1, 1]
    whats = ('branches', 'material share', 'excess')
    thrs = sorted(sm['alive'])
    labs = []
    i = 0
    for what in whats:
        for thr in thrs:
            v = sm['main'].get((what, thr) + w0)
            if v is not None:
                m, lo, hi = v
                if np.isfinite(m):
                    a.errorbar(i, m, yerr=[[max(m - lo, 0)], [max(hi - m, 0)]] if np.isfinite(lo) else None, fmt='o',
                               color=THR_COL.get(thr, INK), capsize=3, mfc=THR_COL.get(thr, INK) if what == 'branches'
                               else 'white', ms=7)
            labs.append('%s\n≥ %g' % ({'branches': 'count', 'material share': 'material', 'excess': 'excess'}[what], thr))
            i += 1
    for v, nm, ls in ((sm['lognormal'], 'log-normal λ²/(2D)', ':'), (sm['lattice'], 'lattice S ≤ 2 share', '-.')):
        m, s = _ms(v)
        if np.isfinite(m):
            a.axhspan(m - s, m + s, color=GRAY, alpha=0.2, lw=0)
            a.axhline(m, color=INK, lw=1.2, ls=ls)
            a.text(i - 0.4, m, ' %s %.3f' % (nm, m), fontsize=8, va='bottom', ha='right', color=INK)
    lc = [k for k in sm['main'] if k[0] == 'low share' and tuple(k[2:]) == w0]
    for k in lc:
        a.axhline(sm['main'][k][0], color=THR_COL.get(k[1], INK), lw=1, ls='--')
    a.set_xticks(range(len(labs)))
    a.set_xticklabels(labs, fontsize=8)
    a.set_ylabel('decay per cycle, cycles %d-%d' % w0)
    a.set_title('E  Rates, 95%% bootstrap intervals over seeds\n(dashed: band S ≤ c share, same window)')
    a = ax[1, 2]
    wins = [tuple(w) for w in cfg.a5_windows]
    mk = {'branches': 'o', 'material share': 's', 'excess': '^'}
    for what in whats:
        for thr in thrs:
            mu, lo, hi = [], [], []
            for w in wins:
                v = sm['main'].get((what, thr) + w, (np.nan, np.nan, np.nan))
                mu.append(v[0]); lo.append(v[1]); hi.append(v[2])
            mu, lo, hi = (np.array(z, float) for z in (mu, lo, hi))
            if not np.isfinite(mu).any():
                continue
            off = 0.08 * whats.index(what) + 0.025 * thrs.index(thr) - 0.1
            a.errorbar(np.arange(len(wins)) + off, mu, yerr=[np.maximum(mu - lo, 0), np.maximum(hi - mu, 0)],
                       fmt='-' + mk[what], color=THR_COL.get(thr, INK), capsize=2, lw=1.2,
                       mfc=THR_COL.get(thr, INK) if what == 'branches' else 'white',
                       label='%s, ≥ %g' % (what, thr))
    a.set_xticks(range(len(wins)))
    a.set_xticklabels(['%d-%d' % w for w in wins])
    a.set_xlabel('fit window (cycles)')
    a.set_ylabel('decay per cycle')
    a.set_title('F  Every window (95% bootstrap intervals)')
    a.legend(loc='upper left', fontsize=7.5, ncol=3)
    gm, gs = _ms(sm['caustic_growth'])
    _head(f, 'How fast visible branches die out, measured three ways.',
          'Annealed, %d seeds, %d cycles, b = 4. Bands: spread over seeds; intervals: bootstrap over seeds (%d '
          'resamples). Zeros are not drawn on log axes. Caustic count growth (exact, cycles %d-%d): %.3f ± %.3f.' % (
              len(sm['seeds']), C, cfg.n_boot, cfg.caustic_fit[0], cfg.caustic_fit[1], gm, gs), x=0.05, y=0.95)
    return [_save(f, cfg, 'a5_branch_decay.png')]


# ------------------------------------------------------------------ Analysis 6A
def a6_dependence(summ, cfg):
    A = summ['modes'].get('annealed') or next(iter(summ['modes'].values()))
    f, ax = plt.subplots(2, 2, figsize=(13, 9.6))
    plt.subplots_adjust(hspace=0.55, wspace=0.25, top=0.88, bottom=0.08, left=0.07, right=0.98)
    _ax_style(ax)
    C = A['cycles']
    N = np.arange(C + 1)
    a = ax[0, 0]
    _band(a, N, A['med_real'], BLUE, '-', 'real: its own past', log=True)
    _band(a, N, A['med_shuf'], INK, '--', 'its own kick, another parcel\'s past', lw=1.6, log=True)
    _band(a, N, A['med_reset'], GRAY, '-', 'past thrown away (one cycle only)', log=True)
    a.set_yscale('log'); a.set_xlim(0, C); a.set_xlabel('cycle N'); a.set_ylabel('median S over all parcels')
    a.set_title('A  Build-up: real and "someone else\'s past"'); a.legend(loc='upper left')
    if C >= 30:
        a.text(C - 1, 2.2, 'At cycle 30: real %.0f, another parcel\'s past %.0f.' % (
            A['med_real'][:, 30].mean(), A['med_shuf'][:, 30].mean()), ha='right', va='bottom', fontsize=9.5, color=INK2)
    a = ax[0, 1]
    x = np.arange(1, C)
    _band(a, x, A['lag_real'], BLUE, '-', 'real parcels')
    _band(a, x, A['lag_copy'], INK, '--', 'copy with independent steps', lw=1.6)
    a.set_xlim(0, C); a.set_ylim(0.5, 1.0); a.set_xlabel('cycle N'); a.set_ylabel('Pearson of ln S(N) with ln S(N+1)')
    a.set_title('B  Today-tomorrow correlation'); a.legend(loc='lower right')
    t = []
    for n_ in (10, 20):
        if n_ < C:
            t.append('cycle %d: real %.3f, independent steps %.3f' % (n_, A['lag_real'][:, n_ - 1].mean(),
                                                                   A['lag_copy'][:, n_ - 1].mean()))
    a.text(C * 0.3, 0.62, '\n'.join(t), fontsize=9.5, color=INK2)
    a = ax[1, 0]
    for mode, D in summ['modes'].items():
        if 'binx_real' not in D:
            continue
        col = MODE_COL.get(mode, INK)
        a.plot(D['binx_real'].mean(0), D['biny_real'].mean(0), '-o', color=col, lw=2, ms=4,
               label='%s, real  (Pearson %+.3f ± %.3f)' % ((mode,) + _ms(D['r_real'])))
    if 'binx_real' in A:
        a.plot(A['binx_real'].mean(0), A['biny_copy'].mean(0), '--', color=INK, lw=1.6,
               label='independent steps  (Pearson %.3f)' % abs(np.nanmean(A['r_copy'])))
    a.axhline(0, color=INK2, lw=0.8)
    a.set_xlabel('change of ln S during this cycle'); a.set_ylabel('average change of ln S\nduring the NEXT cycle')
    a.set_title('C  Is the next step tied to this one?'); a.legend(loc='lower right', fontsize=9.5)
    a.text(0.02, 0.97, 'Cycles 10-%d pooled, %d seeds.' % (C, len(A['seeds'])), transform=a.transAxes, ha='left',
           va='top', fontsize=9.5, color=INK2)
    a = ax[1, 1]
    for mode, D in summ['modes'].items():
        col = MODE_COL.get(mode, INK)
        rr, rc = D['rate_real'], D['rate_copy']
        _band(a, np.arange(D['cycles'] + 1), D['frac_real'], col, '-',
              '%s, real: decays %.3f ± %.3f per cycle' % ((mode,) + _ms(rr)), log=True)
        _band(a, np.arange(D['cycles'] + 1), D['frac_copy'], col, '--',
              '%s, independent steps: %.3f ± %.3f' % ((mode,) + _ms(rc)), lw=1.6, log=True)
    a.set_yscale('log'); a.set_xlim(0, C); a.set_ylim(5e-4, 1.2); a.set_xlabel('cycle N')
    a.set_ylabel('share of parcels with S <= 2')
    a.set_title('D  What the link does: weakly stretched parcels last longer'); a.legend(loc='lower left', fontsize=9.2)
    f.text(0.07, 0.955, 'Top row: what a build-up plot shows. Bottom row: what does show dependence.',
           fontsize=12.5, weight='bold', color=INK)
    f.text(0.07, 0.925, 'Parcels every %d px; bands = spread over seeds. "Independent steps": each cycle every parcel gets '
           'the step of a random other parcel. Decay fitted over cycles 20-40.' % cfg.tracer_step, fontsize=9.5,
           color=INK2)
    return [_save(f, cfg, 'a6_dependence.png')]


# ------------------------------------------------------------------ Analysis 6B
def a6_reentry(summ, cfg):
    from .a6_reentry import CONTROLS, GROUPS
    d = summ['modes'].get('annealed') or next(iter(summ['modes'].values()))
    RB, TB = d['RB'], d['TB']
    REC, LNG = ORNG, BLUE
    f, ax = plt.subplots(1, 4, figsize=(22, 5.8))
    plt.subplots_adjust(wspace=0.3, top=0.8, bottom=0.2, left=0.04, right=0.99)
    _ax_style(ax)
    a = ax[0]
    mid = np.sqrt(RB[:-1] * RB[1:])
    for g, col, lab in ((0, REC, 'left the S <= 2 set 1 cycle ago'), (1, LNG, 'out of the set for >= 3 cycles')):
        _band(a, mid, d['P'][:, g], col, '-o', lab)
    a.set_xscale('log'); a.set_xticks([2, 2.5, 3, 4, 5]); a.set_xticklabels(['2', '2.5', '3', '4', '5']); a.set_xlim(2, 5)
    a.set_xlabel('S now'); a.set_ylabel('chance of S <= 2 next cycle'); a.legend(loc='upper right')
    a.set_title('A  Comeback chance at the same S')
    a.text(0.97, 0.7, '%.0f%% of just-left parcels sit at S <= 2.5\n(vs %.0f%% of the others).' % (
        100 * np.nanmean(d['near_rec']), 100 * np.nanmean(d['near_lng'])), transform=a.transAxes, ha='right',
        va='top', fontsize=9.5, color=INK2)
    a = ax[1]
    ct, kt = d['ct'], d['kt']
    c = 0.5 * (TB[:-1] + TB[1:])
    a.bar(c - 3.2, 100 * ct[0] / max(ct[0].sum(), 1), width=6, color=REC, label='just left')
    a.bar(c + 3.2, 100 * ct[1] / max(ct[1].sum(), 1), width=6, color=LNG, label='out >= 3 cycles')
    a.set_xticks(TB); a.set_xlim(-92, 92); a.set_xlabel('lean of the stretch axis (degrees from the x axis)')
    a.set_ylabel('% of parcels (S between 2 and 2.5)'); a.set_title('B  Lean by group'); a.legend(loc='upper left')
    a.text(0.03, 0.76, '%.0f%% of just-left parcels lean\n+15 to +60 deg' % (100 * d['lean_share']),
           transform=a.transAxes, ha='left', va='top', fontsize=9.5, color=INK2)
    a = ax[2]
    for g, col, lab in ((0, REC, 'just left'), (1, LNG, 'out >= 3 cycles')):
        yv = np.where(ct[g] > 200, 100 * kt[g] / np.maximum(ct[g], 1), np.nan)
        a.plot(c, yv, '-o', color=col, lw=2, ms=4, label=lab)
    a.set_xticks(TB); a.set_xlim(-92, 92); a.set_xlabel('lean of the stretch axis (degrees)')
    a.set_ylabel('% back at S <= 2 next cycle (S 2-2.5)'); a.set_title('C  Comeback against lean (pooled seeds)')
    a.legend(loc='upper right')
    a = ax[3]
    x = np.arange(len(CONTROLS))
    for mode, D in summ['modes'].items():
        for gi, (gn, mk) in enumerate(zip(GROUPS, 'os^')):
            mu = np.nanmean(D['ratio'][:, gi], 0)
            sd = np.nanstd(D['ratio'][:, gi], 0, ddof=1) if D['ratio'].shape[0] > 1 else 0 * mu
            a.errorbar(x + 0.1 * gi - 0.1 + (0.04 if mode != 'annealed' else 0), _pos(mu), yerr=sd, fmt='-' + mk,
                       color=MODE_COL.get(mode, INK), alpha=1 if mode == 'annealed' else 0.6, capsize=3,
                       label='%s %s' % (mode, gn.split(' ')[0]))
    a.axhline(1, color=INK2, lw=1)
    a.set_yscale('log'); a.set_xticks(x); a.set_xticklabels(['none', 'S', 'S + lean', 'S + lean\n+ place'])
    a.set_xlabel('compared within groups with the same ...'); a.set_ylabel('comeback ratio, history group / the rest')
    a.set_title('D  History effect after matching (S <= 2)'); a.legend(fontsize=7.8, loc='upper right')
    f.text(0.04, 0.93, 'Does a low-stretch past make a parcel come back? Ratios within groups that look the same now.',
           fontsize=13, weight='bold', color=INK)
    f.text(0.04, 0.875, '(i) just left vs out >= 3 cycles; (ii) many cycles at S <= 2 so far vs few; (iii) came back '
           'before vs never. Cycles %d-%d, %d seeds. Bands and error bars: spread over seeds.' % (
               d['first'], d['last'], len(d['seeds'])), fontsize=9.5, color=INK2)
    return [_save(f, cfg, 'a6_reentry.png')]


def a6_reentry_low_cuts(summ, cfg):
    """part D for every low set S <= c (--low-cuts): the three history ratios per cut"""
    from .a6_reentry import CONTROLS, GROUPS
    mode, d = _pick(summ)
    cuts = d.get('low_cuts')
    if not cuts:
        return []
    rc = d['ratio_cuts']                                             # seed, cut, group, control
    ccol = {1.5: '#9ecae1', 2.0: BLUE, 3.0: '#08306b'}
    f, ax = plt.subplots(1, 3, figsize=(18, 5.6), sharey=True)
    plt.subplots_adjust(wspace=0.12, top=0.78, bottom=0.2, left=0.05, right=0.99)
    _ax_style(ax)
    x = np.arange(len(CONTROLS))
    for gi, gn in enumerate(GROUPS):
        a = ax[gi]
        for ci, c in enumerate(cuts):
            Y = rc[:, ci, gi]
            mu = np.nanmean(Y, 0)
            sd = np.nanstd(Y, 0, ddof=1) if Y.shape[0] > 1 else 0 * mu
            a.errorbar(x + 0.08 * (ci - (len(cuts) - 1) / 2), _pos(mu), yerr=sd, fmt='-o', capsize=3, lw=1.8,
                       color=ccol.get(c, GRAY), label='low set S ≤ %g' % c)
        a.axhline(1, color=INK2, lw=1)
        a.set_yscale('log')
        a.set_xticks(x)
        a.set_xticklabels(['none', 'S', 'S + lean', 'S + lean\n+ place'])
        a.set_xlabel('compared within groups with the same ...')
        a.set_title('%s  %s' % ('ABC'[gi], gn))
        if gi == 0:
            a.set_ylabel('comeback ratio, history group / the rest')
            a.legend(loc='upper right')
    _head(f, 'Does the history effect depend on where the low set is cut?',
          '%s, cycles %d-%d, %d seeds. History and outcome both use S ≤ c; the "same S" strata are scaled by c/2. '
          'Error bars: spread over seeds.' % (mode, d['first'], d['last'], len(d['seeds'])), x=0.05, y=0.93)
    return [_save(f, cfg, 'a6_reentry_low_cuts.png')]


def p2_comeback_nearness_and_lean(summ, cfg):
    mode, d = _pick(summ)
    p2 = d.get('p2')
    if p2 is None:
        return []
    P, RB, TB = p2['P'], p2['RB'], p2['TB']
    f, ax = plt.subplots(1, 2, figsize=(14, 5.8), gridspec_kw=dict(width_ratios=[1.25, 1]))
    plt.subplots_adjust(left=0.07, right=0.97, top=0.8, bottom=0.13, wspace=0.3)
    a = ax[0]
    im = a.imshow(P, origin='lower', aspect='auto', cmap='Blues', vmin=0, vmax=60, extent=[-90, 90, 0, len(RB) - 1])
    a.set_yticks(np.arange(len(RB)))
    a.set_yticklabels(['%g' % r for r in RB])
    a.set_xticks(TB)
    for i in range(P.shape[0]):
        for j in range(P.shape[1]):
            if np.isfinite(P[i, j]):
                a.text(TB[j] + 7.5, i + 0.5, '%.0f' % P[i, j], ha='center', va='center', fontsize=8.5,
                       color='white' if P[i, j] > 35 else INK)
    cb = plt.colorbar(im, ax=a, fraction=0.04, pad=0.02)
    cb.set_label('% back at S ≤ 2 next cycle')
    a.set_xlabel('lean of the stretch axis θ (degrees from the x axis)')
    a.set_ylabel('S now (bin edges)')
    a.set_title('A  Chance of coming back: nearness (rows) and lean (columns)')
    a = ax[1]
    _ax_style(a)
    mid = np.sqrt(RB[:-1] * RB[1:])
    tl = list(TB[:-1])
    for lo, col, lab in ((-45, BLUE, 'lean -45° to -30°'), (30, ORNG, 'lean +30° to +45°'),
                         (75, GRAY, 'lean +75° to +90° (axis near p)')):
        if lo in tl:
            jj = tl.index(lo)
            a.plot(mid, P[:, jj], '-o', color=col, lw=2, ms=4, label=lab + ' (pooled)')
            Ps = p2['P_seed'][:, :, jj]
            if Ps.shape[0] > 1:
                sd = np.nanstd(Ps, 0, ddof=1)
                a.fill_between(mid, P[:, jj] - sd, P[:, jj] + sd, color=col, alpha=0.15, lw=0)
    a.plot(mid, p2['all'], '--', color=INK, lw=1.6, label='all leans together')
    a.set_xscale('log')
    a.set_xticks([2, 2.5, 3, 4, 5])
    a.set_xticklabels(['2', '2.5', '3', '4', '5'])
    a.set_xlim(2, 5)
    a.set_xlabel('S now')
    a.set_ylabel('% back at S ≤ 2 next cycle')
    a.legend(loc='upper right', fontsize=9)
    a.set_title('B  Same S, different lean')
    _head(f, 'What decides a comeback: how close the ray is to S = 2, and which way its stretch axis leans',
          '%s, rays every %d px, %d seeds pooled, cycles %d-%d, rays now at 2 < S ≤ 5. Cells with fewer than 200 rays '
          'left blank. Shading in B: spread of the per-seed values.' % (
              mode, cfg.tracer_step, len(d['seeds']), d['first'], d['last']), x=0.07, y=0.93)
    return [_save(f, cfg, 'P2_comeback_nearness_and_lean.png')]


FIGURES = {'1': [a1_brightness_vs_stretch],
           '2': [a2_stripwidth, p8_band_blurs_folds],
           '3': [p5_branch_births_by_cycle, p6_weak_stretch_over_time, p7_cutoff_S_star],
           '4': [p1_weak_stretch_vs_lognormal, p3_folds_after_focusing_kicks, p4_caustics_vs_kaplan,
                 a4_cusp_isolation_sensitivity],
           '5': [a5_branch_decay],
           '6a': [a6_dependence],
           '6b': [a6_reentry, a6_reentry_low_cuts, p2_comeback_nearness_and_lean]}
