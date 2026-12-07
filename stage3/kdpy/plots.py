"""
plots -- one function per figure. Every error bar / band is the spread (sd) over
seeds. Style as dependence_plot.py. Each function takes the summary of its analysis
and the Config, writes figures/<analysis>_*.png at cfg.dpi and returns the paths.
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BLUE, ORNG, INK, INK2, GRAY, GRID = '#257de0', '#f47230', '#191919', '#666666', '#9c9c9c', '#e6e6e6'
GREEN, PURPLE = '#2a9d5c', '#8a4fd1'
MODE_COL = {'annealed': BLUE, 'quenched': ORNG, 'cosine': GREEN}
THR_COL = {1.5: '#9ecae1', 2.0: BLUE, 3.0: '#08306b'}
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


def _band(a, x, Y, col, ls='-', lab=None, lw=2):
    Y = np.atleast_2d(np.asarray(Y, float))
    mu = np.nanmean(Y, 0)
    if Y.shape[0] > 1:
        sd = np.nanstd(Y, 0, ddof=1)
        a.fill_between(x, mu - sd, mu + sd, color=col, alpha=0.15, lw=0)
    a.plot(x, mu, ls, color=col, lw=lw, label=lab)


def _ms(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return np.nan, np.nan
    return v.mean(), (v.std(ddof=1) if v.size > 1 else 0.0)


def _note(f, text):
    f.text(0.01, 0.005, text, fontsize=8.5, color=INK2, ha='left', va='bottom')


# ------------------------------------------------------------------ Analysis 1
def a1_brightness_vs_stretch(summ, cfg):
    f, ax = plt.subplots(1, 2, figsize=(13, 5.6))
    plt.subplots_adjust(wspace=0.22, top=0.84, bottom=0.14, left=0.07, right=0.98)
    _ax_style(ax)
    for a, pred, xl in ((ax[0], 'lnS', 'ln S at the cusp'), (ax[1], 'r', 'r at the cusp (ln e^r)')):
        txt = []
        for mode, sm in summ['modes'].items():
            col = MODE_COL.get(mode, INK)
            if pred in sm['points']:
                x, E_ = sm['points'][pred]
                a.plot(x, np.log(E_), '.', color=col, ms=1.5, alpha=0.25)
            if pred in sm['binned']:
                cen, Y = sm['binned'][pred]
                mu, sd = np.nanmean(Y, 0), (np.nanstd(Y, 0, ddof=1) if Y.shape[0] > 1 else 0 * cen)
                a.errorbar(cen, mu, yerr=sd, fmt='o', color=col, ms=5, capsize=2, lw=1.4, label='%s, decile means' % mode)
            per = sm['fits'][(0, pred)]
            s, ss = _ms([p['slope'] for p in per])
            c0, _ = _ms([p['icpt'] for p in per])
            if np.isfinite(s) and pred in sm['points']:
                xx = np.linspace(np.nanmin(sm['points'][pred][0]), np.nanmax(sm['points'][pred][0]), 50)
                a.plot(xx, c0 + s * xx, '-', color=col, lw=2, label='%s fit: slope %.2f ± %.2f' % (mode, s, ss))
                ref = np.nanmean(sm['binned'][pred][1]) if pred in sm['binned'] else c0 + s * xx.mean()
                a.plot(xx, ref - (xx - xx.mean()), ':', color=INK2, lw=1.2)
            rho, rs = _ms([p['spearman'] for p in per])
            txt.append('%s: Spearman %.2f ± %.2f' % (mode, rho, rs))
        a.plot([], [], ':', color=INK2, label='Kaplan: slope -1')
        a.set_xlabel(xl)
        a.set_ylabel('ln E,  E = amount - 1  (%.1f cycle after the cusp, b = 4)' % cfg.deltas[0])
        a.legend(loc='upper right', fontsize=8.8)
        a.text(0.02, 0.03, '\n'.join(txt), transform=a.transAxes, fontsize=9, color=INK2, va='bottom')
    ax[0].set_title('A  Brightness against S at the cusp')
    ax[1].set_title('B  Brightness against e^r at the cusp')
    f.text(0.07, 0.93, 'Does a new fold\'s brightness follow 1/s? Every cusp, not only branches.',
           fontsize=13, weight='bold', color=INK)
    f.text(0.07, 0.885, 'Points: cusps with E > 0 (subsample). Error bars: spread over seeds. Fits per seed, '
           'mean ± spread over seeds. Branch-only fits (selection-biased) are in the CSV.', fontsize=9.5, color=INK2)
    return [_save(f, cfg, 'a1_brightness_vs_stretch.png')]


# ------------------------------------------------------------------ Analysis 2
def a2_stripwidth(summ, cfg):
    f, ax = plt.subplots(1, 2, figsize=(13, 5.4))
    plt.subplots_adjust(wspace=0.25, top=0.84, bottom=0.14, left=0.07, right=0.98)
    _ax_style(ax)
    a = ax[0]
    labels = []
    for mi, (mode, sm) in enumerate(summ['modes'].items()):
        col = MODE_COL.get(mode, INK)
        keys = sorted(sm['ratios'])
        for j, key in enumerate(k for k in keys if k[0] == 0):
            di, w1, w2 = key
            for dd, mk in ((0, 'o'), (1, 's')):
                v = sm['ratios'].get((dd, w1, w2))
                if v is None:
                    continue
                m, s = _ms(v)
                a.errorbar(j + 0.12 * mi + 0.05 * dd - 0.1, m, yerr=s, fmt=mk, color=col, capsize=3, ms=6,
                           label='%s, %.1f cycle after' % (mode, cfg.deltas[dd]) if j == 0 else None)
            if mi == 0:
                labels.append('E(%d) / E(%d)' % (w1, w2))
                a.plot([j - 0.3, j + 0.3], [(w1 / w2) ** -0.5] * 2, '-', color=INK, lw=2.2,
                       label='Kaplan b^(-1/2)' if j == 0 else None)
    a.set_xticks(range(len(labels)))
    a.set_xticklabels(labels)
    a.set_ylabel('median ratio of excess brightness, per seed')
    a.axhline(1, color=GRAY, lw=0.8)
    a.set_title('A  Same fold, three strip widths')
    a.legend(loc='upper right', fontsize=8.8)
    a = ax[1]
    for mode, sm in summ['modes'].items():
        col = MODE_COL.get(mode, INK)
        W = np.array(sm['widths'], float)
        for key, ls, nm in (('lnS', '-o', 'S'), ('r', '--s', 'e^r')):
            cc = sm['cutoff'][key]['cut']
            mu = np.nanmean(cc, 0)
            sd = np.nanstd(cc, 0, ddof=1) if cc.shape[0] > 1 else 0 * mu
            e, es = _ms(sm['cutoff'][key]['exponent'])
            a.errorbar(W, mu, yerr=sd, fmt=ls, color=col, capsize=3, lw=1.8,
                       label='%s, %s: exponent %.2f ± %.2f' % (mode, nm, e, es))
            if np.isfinite(mu).any():
                j = np.nanargmin(np.abs(W - 4))
                a.plot(W, mu[j] * (W / W[j]) ** -0.5, ':', color=INK2, lw=1.2)
    a.plot([], [], ':', color=INK2, label='Kaplan: exponent -0.5')
    a.set_xscale('log'); a.set_yscale('log')
    a.set_xticks(summ['modes'][next(iter(summ['modes']))]['widths'])
    a.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    a.set_xlabel('strip width b (px)')
    a.set_ylabel('stretch cut-off: 90th percentile\namong cusps that became a branch (thr 2)')
    a.set_title('B  Stretch cut-off against strip width')
    a.legend(loc='lower left', fontsize=8.8)
    f.text(0.07, 0.93, 'Does brightness scale as b^(-1/2)?', fontsize=13, weight='bold', color=INK)
    f.text(0.07, 0.885, 'Error bars: spread over seeds.', fontsize=9.5, color=INK2)
    return [_save(f, cfg, 'a2_stripwidth.png')]


# ------------------------------------------------------------------ Analysis 3
def a3_quartiles(summ, cfg):
    modes = list(summ['modes'])
    sm0 = summ['modes'][modes[0]]
    thrs = sm0['thresholds']
    from .a3_cusp_to_branch import WINDOWS
    f, ax = plt.subplots(2, len(thrs), figsize=(5 * len(thrs), 8.6), squeeze=False)
    plt.subplots_adjust(wspace=0.22, hspace=0.42, top=0.86, bottom=0.08, left=0.06, right=0.98)
    _ax_style(ax)
    qcol = ['#08306b', '#4292c6', '#fd8d3c', '#a63603']
    xc = np.array([0.5 * (a + b) for a, b in WINDOWS])
    for ci, thr in enumerate(thrs):
        for ri, pred in enumerate(('lnS', 'r')):
            a = ax[ri, ci]
            for mode, ls in zip(modes, ('-', '--', ':')):
                sm = summ['modes'][mode]
                for q in range(4):
                    Y = np.array([sm['quart'][(thr, pred, w)][:, q] for w in WINDOWS]).T
                    mu = np.nanmean(Y, 0)
                    sd = np.nanstd(Y, 0, ddof=1) if Y.shape[0] > 1 else 0 * mu
                    a.errorbar(xc + 0.25 * (q - 1.5), 100 * mu, yerr=100 * sd if mode == modes[0] else None,
                               fmt=ls + 'o', color=qcol[q], ms=4, lw=1.8 if mode == modes[0] else 1.2, capsize=2,
                               label=('quarter %d%s' % (q + 1, ' (least stretched)' if q == 0 else
                                                        ' (most stretched)' if q == 3 else ''))
                               if mode == modes[0] else None)
            a.set_ylim(0, 100)
            a.set_xticks(xc)
            a.set_xticklabels(['%d-%d' % w for w in WINDOWS], fontsize=9)
            a.set_xlabel('cycle of the cusp')
            a.set_ylabel('% of cusps that became a branch')
            a.set_title('%s  thr %g, quarters of %s' % ('ABCDEF'[ri * len(thrs) + ci], thr,
                                                        'ln S' if pred == 'lnS' else 'r'))
            if ri == 0 and ci == 0:
                a.legend(loc='upper right', fontsize=8.5)
    f.text(0.06, 0.94, 'Which cusps become branches? By birth window and stretch quarter (b = 4).',
           fontsize=13, weight='bold', color=INK)
    f.text(0.06, 0.905, 'Quarters ranked within each seed and window. Solid with error bars: %s (spread over seeds); '
           'dashed: %s.' % (modes[0], ', '.join(modes[1:]) or '-'), fontsize=9.5, color=INK2)
    return [_save(f, cfg, 'a3_quartiles.png')]


def a3_equation(summ, cfg):
    from .a3_cusp_to_branch import _pfun
    modes = list(summ['modes'])
    f, ax = plt.subplots(len(modes), 4, figsize=(21, 5.2 * len(modes)), squeeze=False)
    plt.subplots_adjust(wspace=0.28, hspace=0.45, top=0.88 if len(modes) > 1 else 0.8, bottom=0.08,
                        left=0.05, right=0.99)
    _ax_style(ax)
    for mi, mode in enumerate(modes):
        sm = summ['modes'][mode]
        thrs, widths = sm['thresholds'], sm['widths']
        a = ax[mi, 0]
        for thr in thrs:
            p = sm['pfit'][(thr, 4)] if (thr, 4) in sm['pfit'] else None
            if p is None:
                continue
            ok = p['cnt'] >= 20
            a.plot(p['cen'][ok], 100 * p['share'][ok], 'o', color=THR_COL.get(thr, INK), ms=4)
            if np.isfinite(p['Ss']):
                ss = np.exp(np.linspace(0, 12, 200))
                a.plot(ss, 100 * _pfun(ss, p['Pmax'], np.log(p['Ss']), p['k']), '-', color=THR_COL.get(thr, INK), lw=2,
                       label='thr %g: S* = %.3g, k = %.2f' % (thr, p['Ss'], p['k']))
        a.set_xscale('log'); a.set_ylim(0, 100)
        a.set_xlabel('S at the cusp'); a.set_ylabel('% became a branch (b = 4, cycles 5-25)')
        a.set_title('%s: A  P = Pmax / (1 + (S/S*)^k)' % mode); a.legend(loc='upper right', fontsize=8.5)
        a = ax[mi, 1]
        for w, mk in zip(widths, 'osd^'):
            sv = np.array([sm['pfit'][(t, w)]['Ss'] for t in thrs])
            sd = np.array([np.nanstd(sm['pfit'][(t, w)]['per'][:, 1], ddof=1) if sm['pfit'][(t, w)]['per'].shape[0] > 1
                           else 0 for t in thrs])
            a.errorbar(thrs, sv, yerr=sd, fmt='-' + mk, capsize=3, label='b = %d' % w)
        al, be, _ = sm['cells']['thr']
        a.text(0.03, 0.04, 'free fit: S* ~ thr^-%.2f b^-%.2f\nKaplan: thr^-1 b^-0.5' % (al, be), transform=a.transAxes,
               fontsize=9, color=INK2)
        a.set_xscale('log'); a.set_yscale('log'); a.set_xticks(thrs)
        a.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
        a.set_xlabel('threshold thr'); a.set_ylabel('S*'); a.set_title('B  S* against threshold and strip width')
        a.legend(loc='upper right', fontsize=8.5)
        a = ax[mi, 2]
        cells = [(t, w) for w in widths for t in thrs]
        x = np.arange(len(cells))
        for off, nm, fn in ((-0.18, 'S* thr sqrt(b)', lambda t, w: t * np.sqrt(w)),
                            (0.18, 'S* (thr-1) sqrt(b)', lambda t, w: (t - 1) * np.sqrt(w))):
            v = np.array([sm['pfit'][c]['Ss'] * fn(*c) for c in cells])
            e = np.array([np.nanstd(sm['pfit'][c]['per'][:, 1] * fn(*c), ddof=1) if sm['pfit'][c]['per'].shape[0] > 1
                          else 0 for c in cells])
            a.bar(x + off, v, width=0.34, yerr=e, capsize=2, label=nm, alpha=0.85)
        a.set_xticks(x); a.set_xticklabels(['%g/%d' % c for c in cells], fontsize=8, rotation=45)
        a.set_xlabel('thr / b'); a.set_ylabel('product (flat if Kaplan holds)')
        a.set_title('C  Kaplan products'); a.legend(loc='upper left', fontsize=8.5)
        a = ax[mi, 3]
        sc = sm['scatter']
        for lev, col, nm in ((0, GRAY, 'no branch'), (1.5, THR_COL[1.5], 'reached thr 1.5'),
                             (2.0, THR_COL[2.0], 'reached thr 2'), (3.0, THR_COL[3.0], 'reached thr 3')):
            m = sc['top'] == lev
            a.plot(sc['lnS'][m], np.log(sc['E'][m]), '.', ms=2, color=col, alpha=0.5, label=nm)
        for thr in thrs:
            a.axhline(np.log(thr - 1), color=THR_COL.get(thr, INK), lw=1.2, ls='--')
        a.set_xlabel('ln S at the cusp'); a.set_ylabel('ln E (%.1f cycle after, b = 4)' % sc['delta'])
        a.set_title('D  Brightness against stretch; lines E = thr - 1'); a.legend(loc='upper right', fontsize=8.5,
                                                                                markerscale=4)
    f.text(0.05, 0.95, 'Which cusps become branches: the chance against S and Kaplan\'s scaling.',
           fontsize=13, weight='bold', color=INK)
    return [_save(f, cfg, 'a3_equation.png')]


# ------------------------------------------------------------------ Analysis 4
def a4_cusp_theory(summ, cfg):
    f, ax = plt.subplots(2, 3, figsize=(18, 10))
    plt.subplots_adjust(wspace=0.27, hspace=0.42, top=0.9, bottom=0.07, left=0.05, right=0.98)
    _ax_style(ax)
    lines = []
    for mi, (mode, sm) in enumerate(summ['modes'].items()):
        col = MODE_COL.get(mode, INK)
        a = ax[0, 0]
        ft = sm['first_t'].ravel()
        ft = ft[np.isfinite(ft)]
        a.hist(ft, bins=np.arange(0, 6.01, 0.25), color=col, alpha=0.5, label='%s: first cusp per band and seed' % mode)
        a.axvline(np.nanmean(sm['n0']), color=col, lw=2, ls='--',
                  label='%s: n0 = kappa^(-2/3) = %.2f (kappa %.3f)' % (mode, np.nanmean(sm['n0']), np.nanmean(sm['kappa'])))
        a = ax[0, 1]
        for nl, tc in sm['lens']['points']:
            a.plot(nl, tc, '.', color=col, ms=3, alpha=0.5)
        p, ps = _ms(sm['lens']['pearson'])
        mr, mrs = _ms(sm['lens']['median_ratio'])
        a.plot([], [], '.', color=col, label='%s: Pearson %.2f ± %.2f, median t/n_lens %.2f ± %.2f' % (mode, p, ps, mr, mrs))
        a = ax[0, 2]
        for m in (1, 2, 3):
            cv, av = sm['slopes'][m]
            for off, v, hatch in ((-0.2, cv, None), (0.2, av, '//')):
                mu, sd = _ms(v)
                a.bar(m + off + 0.08 * mi - 0.04, mu, width=0.18, yerr=sd, color=col, alpha=0.8 if hatch is None else 0.35,
                      capsize=2, hatch=hatch, label=('%s: cusps' % mode if off < 0 else '%s: all points' % mode)
                      if m == 1 else None)
        a = ax[1, 0]
        g = sm['growth']
        N = np.arange(g['counts'].shape[1])
        _band(a, N, np.log(np.maximum(g['counts'], 1e-9)), col, '-', '%s: exact caustic count' % mode)
        gm, gs = _ms(g['g']); pm, psd = _ms(g['pred'])
        lines.append('%s: count growth %.3f ± %.3f per cycle;  lambda + D/2 = %.3f ± %.3f' % (mode, gm, gs, pm, psd))
        a0, b0 = cfg.caustic_fit
        if np.isfinite(gm) and g['counts'].shape[1] > a0:
            y0 = np.nanmean(np.log(np.maximum(g['counts'][:, a0], 1e-9)))
            xx = np.arange(a0, min(b0, N[-1]) + 1)
            a.plot(xx, y0 + gm * (xx - a0), ':', color=INK, lw=1.5)
            a.plot(xx, y0 + pm * (xx - a0), '--', color=col, lw=1.5)
        a = ax[1, 1]
        rate = sm['cusp_rate']
        _band(a, np.arange(1, rate.shape[1] + 1), rate, col, '-', mode)
        d = sm['detector']
        lines.append('%s: detector largest |a|/|c| = %.2e (limit Tau/NSUB = %.3f), largest |r - ln|c|| = %.1e%s' % (
            mode, d[0], d[2], d[1], ('; seed-0 red first cusp x = %.1f px, t = %.3f' % sm['red_first'])
            if 'red_first' in sm else ''))
        sc, sa = sm['share_neg']
        lines.append('%s: share with f < 0 at the last kick: cusps %.2f ± %.2f, all points %.2f ± %.2f' % (
            (mode,) + _ms(sc) + _ms(sa)))
    ax[0, 0].set_xlabel('time of the first cusp (cycles)'); ax[0, 0].set_ylabel('bands x seeds')
    ax[0, 0].set_title('A  First cusp against n0 ~ kappa^(-2/3)'); ax[0, 0].legend(fontsize=8.3)
    a = ax[0, 1]
    lim = [0, 4]
    a.plot(lim, lim, '-', color=INK2, lw=1, label='t = n_lens')
    a.set_xlim(0, 8); a.set_ylim(0, 4.05)
    a.set_xlabel('n_lens = 1 / (Tau |f1|)  (cycles)'); a.set_ylabel('time of the cusp (cycles)')
    a.set_title('B  Single lens: cusps of cycles 1-4 with f1 < 0'); a.legend(fontsize=8.3, loc='lower right')
    a = ax[0, 2]
    a.axhline(0, color=INK2, lw=0.8)
    a.set_xticks([1, 2, 3]); a.set_xticklabels(['last kick', 'last 2', 'last 3'])
    a.set_ylabel('mean kick slope f (px/px)'); a.set_title('C  Kick slope the point met before its cusp')
    a.legend(fontsize=8.3)
    ax[1, 0].set_xlabel('cycle N'); ax[1, 0].set_ylabel('ln (caustics on the centre line, mean over bands)')
    ax[1, 0].set_title('D  Caustic count growth (dotted: fit; dashed: lambda + D/2)'); ax[1, 0].legend(fontsize=8.3)
    ax[1, 1].set_xlabel('cycle N'); ax[1, 1].set_ylabel('cusps per cycle per 1000 px of line')
    ax[1, 1].set_title('E  Cusp rate per unit of current line length'); ax[1, 1].legend(fontsize=8.3)
    ax[1, 2].axis('off')
    ax[1, 2].text(0, 1, 'F  Numbers\n\n' + '\n\n'.join(lines), va='top', ha='left', fontsize=9, color=INK, wrap=True,
                  transform=ax[1, 2].transAxes)
    f.text(0.05, 0.955, 'Where and when cusps form.', fontsize=13, weight='bold', color=INK)
    f.text(0.05, 0.93, 'Bands and error bars: spread over seeds.', fontsize=9.5, color=INK2)
    return [_save(f, cfg, 'a4_cusp_theory.png')]


# ------------------------------------------------------------------ Analysis 5
def a5_branch_decay(summ, cfg):
    sm = summ['modes'].get('annealed')
    if sm is None:
        return []
    f, ax = plt.subplots(1, 3, figsize=(19, 5.8))
    plt.subplots_adjust(wspace=0.27, top=0.82, bottom=0.13, left=0.05, right=0.99)
    _ax_style(ax)
    C = sm['cycles']
    a = ax[0]
    w0 = cfg.a5_windows[0]
    for thr, Y in sm['alive'].items():
        col = THR_COL.get(thr, INK)
        _band(a, np.arange(C) + 0.5, np.maximum(Y, 1e-3), col, '-', 'thr %g' % thr)
        v = sm['main'].get(('branches', thr) + tuple(w0))
        if v is not None and np.isfinite(v[0]):
            mu = Y.mean(0)
            N = np.arange(*w0)
            ok = mu[w0[0]:w0[1]] > 0
            if ok.sum() >= 3:
                c0 = np.polyfit(N[ok], np.log(mu[w0[0]:w0[1]][ok]), 1)
                a.plot(N + 0.5, np.exp(np.polyval(c0, N)), ':', color=INK, lw=1.4)
    a.set_yscale('log'); a.set_xlabel('cycle'); a.set_ylabel('visible branches alive at mid-cycle (all bands)')
    a.set_title('A  Visible branches (b = 4), dotted: fit %d-%d' % w0); a.legend(loc='upper right')
    a = ax[1]
    tt = np.arange(sm['low'].shape[1]) / sm['nsub']
    for ci, c in enumerate((1.5, 2.0, 3.0)):
        _band(a, tt, sm['low'][:, :, ci], THR_COL.get(c, INK), '-', 'band share with S <= %g' % c)
    _band(a, np.arange(sm['lattice_S2'].shape[1]), sm['lattice_S2'], INK, '--', 'whole lattice, S <= 2', lw=1.5)
    a.set_yscale('log'); a.set_xlabel('cycle'); a.set_ylabel('share of material')
    a.set_title('B  Weakly stretched share'); a.legend(loc='lower left')
    a = ax[2]
    keys = [k for k in sm['main'] if k[0] == 'branches']
    labs = []
    for i, k in enumerate(keys):
        v, lo, hi = sm['main'][k]
        a.errorbar(i, v, yerr=[[v - lo], [hi - v]] if np.isfinite(lo) else None, fmt='o', color=THR_COL.get(k[1], INK),
                   capsize=3)
        labs.append('thr %g\n%d-%d' % (k[1], k[2], k[3]))
    lc = [k for k in sm['main'] if k[0] == 'low share' and tuple(k[2:]) == tuple(w0)]
    for k in lc:
        a.axhline(sm['main'][k][0], color=THR_COL.get(k[1], INK), lw=1, ls='--')
        a.text(len(keys) - 0.5, sm['main'][k][0], ' S <= %g share %d-%d' % ((k[1],) + tuple(w0)), fontsize=8,
               va='center', color=INK2)
    for v, nm, ls in ((sm['lognormal'], 'log-normal lambda^2/(2D)', ':'), (sm['lattice'], 'lattice S <= 2 share', '-.')):
        m, s = _ms(v)
        a.axhspan(m - s, m + s, color=GRAY, alpha=0.2, lw=0)
        a.axhline(m, color=INK, lw=1.2, ls=ls)
        a.text(-0.4, m, '%s %.3f' % (nm, m), fontsize=8, va='bottom', color=INK)
    a.set_xticks(range(len(labs))); a.set_xticklabels(labs, fontsize=8)
    a.set_xlim(-0.6, len(keys) + 1.5)
    a.set_ylabel('decay per cycle'); a.set_title('C  Rates with 95% bootstrap intervals over seeds')
    gm, gs = _ms(sm['caustic_growth'])
    f.text(0.05, 0.93, 'How fast visible branches die out, and what sets the rate.', fontsize=13, weight='bold', color=INK)
    f.text(0.05, 0.895, 'Annealed, %d seeds, %d cycles. Bands: spread over seeds; intervals: bootstrap over seeds '
           '(2000 resamples). Caustic count growth (exact, cycles %d-%d): %.3f ± %.3f per cycle.' % (
               len(sm['seeds']), C, cfg.caustic_fit[0], cfg.caustic_fit[1], gm, gs), fontsize=9.5, color=INK2)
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
    _band(a, N, A['med_real'], BLUE, '-', 'real: its own past')
    _band(a, N, A['med_shuf'], INK, '--', 'its own kick, another parcel\'s past', lw=1.6)
    _band(a, N, A['med_reset'], GRAY, '-', 'past thrown away (one cycle only)')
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
              '%s, real: decays %.3f ± %.3f per cycle' % ((mode,) + _ms(rr)))
        _band(a, np.arange(D['cycles'] + 1), D['frac_copy'], col, '--',
              '%s, independent steps: %.3f ± %.3f' % ((mode,) + _ms(rc)), lw=1.6)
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
    a.set_ylabel('% back at S <= 2 next cycle (S 2-2.5)'); a.set_title('C  Comeback against lean')
    a.legend(loc='upper right')
    a = ax[3]
    x = np.arange(len(CONTROLS))
    for mode, D in summ['modes'].items():
        for gi, (gn, mk) in enumerate(zip(GROUPS, 'os^')):
            mu = np.nanmean(D['ratio'][:, gi], 0)
            sd = np.nanstd(D['ratio'][:, gi], 0, ddof=1) if D['ratio'].shape[0] > 1 else 0 * mu
            a.errorbar(x + 0.1 * gi - 0.1 + (0.04 if mode != 'annealed' else 0), mu, yerr=sd, fmt='-' + mk,
                       color=MODE_COL.get(mode, INK), alpha=1 if mode == 'annealed' else 0.6, capsize=3,
                       label='%s %s' % (mode, gn.split(' ')[0]))
    a.axhline(1, color=INK2, lw=1)
    a.set_yscale('log'); a.set_xticks(x); a.set_xticklabels(['none', 'S', 'S + lean', 'S + lean\n+ place'])
    a.set_xlabel('compared within groups with the same ...'); a.set_ylabel('comeback ratio, history group / the rest')
    a.set_title('D  History effect after matching'); a.legend(fontsize=7.8, loc='upper right')
    f.text(0.04, 0.93, 'Does a low-stretch past make a parcel come back? Ratios within groups that look the same now.',
           fontsize=13, weight='bold', color=INK)
    f.text(0.04, 0.875, '(i) just left vs out >= 3 cycles; (ii) many cycles at S <= 2 so far vs few; (iii) came back '
           'before vs never. Cycles %d-%d, %d seeds. Bands and error bars: spread over seeds.' % (
               d['first'], d['last'], len(d['seeds'])), fontsize=9.5, color=INK2)
    return [_save(f, cfg, 'a6_reentry.png')]


FIGURES = {'1': [a1_brightness_vs_stretch], '2': [a2_stripwidth], '3': [a3_quartiles, a3_equation],
           '4': [a4_cusp_theory], '5': [a5_branch_decay], '6a': [a6_dependence], '6b': [a6_reentry]}
