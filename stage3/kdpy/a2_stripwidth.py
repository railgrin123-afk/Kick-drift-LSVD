"""
Analysis 2: does brightness scale with strip width as b^(-1/2)?

Same caustics and brightness sources as Analysis 1 (single line = main, thick band = second
series, BAND_ROWS thin bands), amounts read at b = 2, 4, 8 px. Kaplan: the excess
E = amount - 1 ~ b^(-1/2), so E(2)/E(8) = 2 and E(2)/E(4) = E(4)/E(8) = sqrt 2.
Per seed: the median of each excess ratio over the caustics with both excesses > 0 (the
others are counted), also within the windows 0-10, 10-20, 20-30; and the median of the plain
amount ratio over every caustic.
(The old stretch cut-off of this analysis, the 90th percentile of S among cusps that became a
branch, is replaced by the halfway S of Analysis 3 / P7.)

P8 band_blurs_folds (drafts/p8_blur.py): one fold (annealed, seed P8_SEED, red band, end of
cycle P8_CYCLE) seen as one launched line and as the band's rows at b = 2, 4, 8, and where each
row's own fold edge sits.
"""
import numpy as np
from . import bands as B
from . import engine as E
from . import stats as st
from . import units as U

NAME = '2'
PAIRS = ((2, 8), (2, 4), (4, 8))
WINDOWS = ((0, 10), (10, 20), (20, 30))
R = B.R


def requirements(cfg):
    C = cfg.exact_cycles()
    return dict(modes=cfg.modes, seeds=cfg.seeds, cycles=max(C, cfg.p8_cycle), bands=C, thick=C, exact=C)


def p8_fold(kicks, prm, cfg):
    """drafts/p8_blur.py, with the settings of cfg (defaults = the draft's)"""
    Tau, row0 = prm.Tau, prm.row0
    NC = int(cfg.p8_cycle)
    dens = int(cfg.single_dens)
    _, a_, b_ = B.band_edges()[0]
    rows = np.arange(np.ceil(a_), np.floor(b_) + 1, 1.0)            # 820 .. 866, as the draft

    def run(x0, y0):
        s = E.new_state(x0, y0)
        for N in range(1, NC + 1):
            E.step(s, kicks[N - 1], Tau, row0)
        return s

    def amt(x, nper, w):
        nb = R // w
        return np.bincount((np.mod(x, R) // w).astype(int) % nb, minlength=nb) / (nper * w)
    line = run(np.arange(R * dens) / dens, np.full(R * dens, float(cfg.p8_line_y)))
    bd = int(cfg.p8_band_dens)
    X, Y = np.meshgrid(np.arange(0, R, 1.0 / bd), rows)
    band = run(X.ravel(), Y.ravel())
    # strongest caustic of the single line away from the edges
    sa = line['a'] > 0
    idx = np.nonzero(sa != np.roll(sa, -1))[0]
    xc = np.mod(line['x'][idx], R)
    A2 = amt(line['x'], dens, 2)
    score = A2[(xc // 2).astype(int) % (R // 2)]
    ok = (xc > 100) & (xc < R - 100)
    x_star = float(xc[ok][np.argmax(score[ok])])
    # caustic position of every row of the band near x_star
    rd = int(cfg.p8_row_dens)
    pos = []
    for r in rows:
        s = run(np.arange(R * rd) / rd, np.full(R * rd, r))
        sg = s['a'] > 0
        ii = np.nonzero(sg != np.roll(sg, -1))[0]
        xx = np.mod(s['x'][ii], R)
        near = xx[np.abs(xx - x_star) < 60]
        pos.append(near[np.argmin(np.abs(near - x_star))] if near.size else np.nan)
    pos = np.array(pos)
    lo, hi = x_star - 60, x_star + 60
    out = dict(x_star=x_star, p0=rows - row0, pos=pos, cycle=NC, line_y=float(cfg.p8_line_y),
               spread=float(np.subtract(*np.nanpercentile(pos, [95, 5]))) if np.isfinite(pos).any() else np.nan)
    widths = [int(w) for w in cfg.strip_widths]
    out['widths'] = np.array(widths)
    for src, xs, nper in (('line', line['x'], dens), ('band', band['x'], bd * rows.size)):
        pk = []
        for w in widths:
            A = amt(xs, nper, w)
            e = np.arange(0, R + 1, w)
            sel = (e[:-1] >= lo) & (e[:-1] < hi)
            out['%s_w%d_x' % (src, w)] = e[:-1][sel]
            out['%s_w%d_a' % (src, w)] = A[sel]
            pk.append(A[sel].max() if sel.any() else np.nan)
        out['peaks_' + src] = np.array(pk)
    return out


def per_seed(sim, cfg):
    C = cfg.exact_cycles()
    NS = int(cfg.nsub)
    T = C * NS + 1
    widths = [int(w) for w in cfg.strip_widths]
    cs = U.caustics(sim, C)
    srcs = U.sources(sim, cfg, T)
    out = dict(cycles=C, widths=np.array(widths), sources=np.array([s[0] for s in srcs]),
               exr={}, exr_n={}, exr_drop={}, amr={}, exr_win={}, med_amount={})
    for name, maps in srcs:
        A = {w: U.amounts(maps[w], cs, w, NS) for w in widths}
        for (w1, w2) in PAIRS:
            if w1 not in A or w2 not in A:
                continue
            key = '%s_%d_%d' % (name, w1, w2)
            e1, e2 = A[w1] - 1, A[w2] - 1
            ok = (e1 > 0) & (e2 > 0)
            out['exr'][key] = float(np.median(e1[ok] / e2[ok])) if ok.any() else np.nan
            out['exr_n'][key] = int(ok.sum())
            out['exr_drop'][key] = int((~ok).sum())
            okA = (A[w1] > 0) & (A[w2] > 0)
            out['amr'][key] = float(np.median(A[w1][okA] / A[w2][okA])) if okA.any() else np.nan
            for a, b in WINDOWS:
                m = ok & (cs['t'] > a) & (cs['t'] <= b)
                out['exr_win']['%s_%d_%d' % (key, a, b)] = float(np.median(e1[m] / e2[m])) if m.any() else np.nan
        for w in widths:
            out['med_amount']['%s_w%d' % (name, w)] = float(np.median(A[w])) if A[w].size else np.nan
    if sim['mode'] == 'annealed' and int(sim['seed']) == int(cfg.p8_seed):
        out['p8'] = p8_fold(sim['kicks'], sim['prm'], cfg)
    return out


def summarize(raws, cfg):
    rows, summ = [], dict(modes={})
    modes = [m for m in ('annealed', 'quenched', 'cosine') if any(r['mode'] == m for r in raws)]
    for mode in modes:
        R_ = sorted([r for r in raws if r['mode'] == mode], key=lambda r: r['seed'])
        names = [str(s) for s in R_[0]['sources']]
        widths = [int(w) for w in R_[0]['widths']]
        sm = dict(sources=names, widths=widths, exr={}, amr={}, exr_win={}, seeds=[int(r['seed']) for r in R_],
                  windows=WINDOWS)
        for name in names:
            for (w1, w2) in PAIRS:
                key = '%s_%d_%d' % (name, w1, w2)
                if key not in R_[0]['exr']:
                    continue
                v = np.array([r['exr'][key] for r in R_], float)
                va = np.array([r['amr'][key] for r in R_], float)
                sm['exr'][(name, w1, w2)] = v
                sm['amr'][(name, w1, w2)] = va
                pred = (w1 / w2) ** -0.5
                m, s = st.mean_sd(v)
                rows.append(dict(mode=mode, source=name, quantity='median E(%d)/E(%d), E = amount - 1' % (w1, w2),
                                 window='all', mean=m, spread_over_seeds=s, predicted=pred, seeds=len(R_),
                                 caustics_used=sum(int(r['exr_n'][key]) for r in R_),
                                 caustics_dropped_E_le_0=sum(int(r['exr_drop'][key]) for r in R_)))
                for a, b in WINDOWS:
                    vw = np.array([r['exr_win']['%s_%d_%d' % (key, a, b)] for r in R_], float)
                    sm['exr_win'][(name, w1, w2, a, b)] = vw
                    m, s = st.mean_sd(vw)
                    rows.append(dict(mode=mode, source=name, quantity='median E(%d)/E(%d)' % (w1, w2),
                                     window='%d-%d' % (a, b), mean=m, spread_over_seeds=s, predicted=pred,
                                     seeds=len(R_)))
                m, s = st.mean_sd(va)
                rows.append(dict(mode=mode, source=name, quantity='median amount(%d)/amount(%d), every caustic' % (w1, w2),
                                 window='all', mean=m, spread_over_seeds=s, predicted='', seeds=len(R_)))
        p8 = [r['p8'] for r in R_ if 'p8' in r]
        if p8:
            d = p8[0]
            sm['p8'] = d
            for src in ('line', 'band'):
                for w, pk in zip(d['widths'], d['peaks_' + src]):
                    rows.append(dict(mode=mode, source=src, quantity='P8: peak amount at the fold, b = %d' % w,
                                     window='end of cycle %d' % int(d['cycle']), mean=pk, seeds=1))
            rows.append(dict(mode=mode, source='band', quantity='P8: spread of the rows\' fold edge (5th-95th percentile, px)',
                             window='end of cycle %d' % int(d['cycle']), mean=d['spread'], seeds=1))
        summ['modes'][mode] = sm
    return rows, summ
