"""
Analysis 2: does brightness scale with strip width as b^(-1/2)?

Same cusps and folds as Analysis 1, read at strip widths b = 2, 4, 8 px. Kaplan:
excess E ~ b^(-1/2), so per cusp E(2)/E(8) = 2 (and E(2)/E(4) = E(4)/E(8) = sqrt 2).
Per seed: the median of each ratio over cusps with both excesses > 0.

Second test: the stretch cut-off. Among cusps that became a branch at threshold 2,
the cut-off is the 90th percentile of S at the cusp (and of e^r), per strip width;
Kaplan predicts cut-off ~ b^(-1/2). The exponent is fitted per seed (ln cut-off vs ln b).
"""
import numpy as np
from . import bands as B
from . import stats as st

NAME = '2'
PAIRS = ((2, 8), (2, 4), (4, 8))


def requirements(cfg):
    return dict(modes=cfg.modes, seeds=cfg.seeds, cycles=cfg.cycles, bands=True)


def per_seed(sim, cfg):
    bp = sim['bands']
    C = cfg.cycles
    bt = B.cached_branch_tables(sim, cfg, C)
    sel = bt['cusp_sel']
    cu = bp['cusps'][sel]
    out = dict(t=cu[:, B.CU['t']], lnS=cu[:, B.CU['lnS']], r=cu[:, B.CU['r']],
               widths=np.array(cfg.strip_widths), deltas=np.array(cfg.deltas))
    for w in cfg.strip_widths:
        for di in range(len(cfg.deltas)):
            out['amount_w%d_d%d' % (w, di)] = B.fold_brightness(bp, int(w), di, C)[sel]
        out['became_w%d_thr20' % w] = bt[(2.0, int(w))]['became']
    return out


def summarize(raws, cfg):
    rows, summ = [], dict(modes={})
    modes = [m for m in ('annealed', 'quenched', 'cosine') if any(r['mode'] == m for r in raws)]
    for mode in modes:
        R_ = [r for r in raws if r['mode'] == mode]
        widths = [int(w) for w in R_[0]['widths']]
        sm = dict(ratios={}, cutoff={}, widths=widths)
        for di, d in enumerate(R_[0]['deltas']):
            for (w1, w2) in PAIRS:
                if w1 not in widths or w2 not in widths:
                    continue
                med = []
                for r in R_:
                    e1 = r['amount_w%d_d%d' % (w1, di)] - 1
                    e2 = r['amount_w%d_d%d' % (w2, di)] - 1
                    ok = np.isfinite(e1) & np.isfinite(e2) & (e1 > 0) & (e2 > 0)
                    med.append(np.median(e1[ok] / e2[ok]) if ok.sum() else np.nan)
                m, s = st.mean_sd(med)
                pred = (w1 / w2) ** -0.5
                rows.append(dict(mode=mode, test='brightness ratio', delta_cycles=float(d),
                                 quantity='median E(%d)/E(%d)' % (w1, w2), mean=m, spread_over_seeds=s,
                                 predicted=pred, seeds=len(med)))
                sm['ratios'][(di, w1, w2)] = np.array(med)
        for pred_name, key in (('S at cusp', 'lnS'), ('e^r at cusp', 'r')):
            cut = np.full((len(R_), len(widths)), np.nan)
            for i, r in enumerate(R_):
                for j, w in enumerate(widths):
                    m = r['became_w%d_thr20' % w].astype(bool)
                    if m.sum() >= 5:
                        cut[i, j] = np.exp(np.quantile(r[key][m], 0.9))
            ex = [st.linfit(np.log(widths), np.log(c))[0] for c in cut]
            m, s = st.mean_sd(ex)
            for j, w in enumerate(widths):
                mm, ss = st.mean_sd(cut[:, j])
                rows.append(dict(mode=mode, test='stretch cut-off (90th percentile, became a branch at thr 2)',
                                 quantity='%s, b = %d' % (pred_name, w), mean=mm, spread_over_seeds=ss,
                                 predicted='', seeds=len(R_)))
            rows.append(dict(mode=mode, test='stretch cut-off exponent', quantity='%s: d ln cut-off / d ln b' % pred_name,
                             mean=m, spread_over_seeds=s, predicted=-0.5, seeds=len(R_)))
            sm['cutoff'][key] = dict(cut=cut, exponent=np.array(ex))
        summ['modes'][mode] = sm
    return rows, summ
