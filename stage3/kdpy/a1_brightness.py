"""
Analysis 1: does branch brightness follow 1/s? (Kaplan 2002, Eq. 7)

Kaplan: a new branch's brightness I_b ~ b^(-1/2) / s(0, t_form). Which stretch plays
s: S (largest singular value) or e^r (stretching along the band)?

Unit = every cusp (not only branches: branches are pre-selected for being bright,
which flattens any slope). The cusp's centre-line point is followed forward; at
Delta = 0.5 and 1.0 cycle after the cusp the fold's brightness is the largest
amount within +-1 strip of that point's x (b = 4). Excess E = amount - 1; points
with E <= 0 are dropped and counted. ln E is fitted against ln S_cusp and against
r_cusp, per seed: slope (Kaplan: -1), Spearman, R^2; also within birth windows
0-10, 10-20, 20-30 and with time since launch as a second variable.
Secondary, labelled selection-biased: branches (thr 2, b 4), excess of the mean
amount in their first half cycle against ln S and r at birth.
"""
import numpy as np
from . import bands as B
from . import stats as st

NAME = '1'
WINDOWS = ((0, 10), (10, 20), (20, 30))


def requirements(cfg):
    return dict(modes=cfg.modes, seeds=cfg.seeds, cycles=cfg.cycles, bands=True)


def per_seed(sim, cfg):
    bp = sim['bands']
    C = cfg.cycles
    bt = B.cached_branch_tables(sim, cfg, C)
    cu = bp['cusps'][bt['cusp_sel']]
    out = dict(t=cu[:, B.CU['t']], lnS=cu[:, B.CU['lnS']], r=cu[:, B.CU['r']], band=cu[:, B.CU['band']],
               deltas=np.array(cfg.deltas))
    for di in range(len(cfg.deltas)):
        out['amount_d%d' % di] = B.fold_brightness(bp, 4, di, C)[bt['cusp_sel']]
    br = bt[(2.0, 4)]['br']
    for k in ('t0', 'h_birth', 'lnS_birth', 'r_birth'):
        out['br_' + k] = br[:, B.BR[k]]
    return out


def _fit_seed(x, amount, t):
    E_ = amount - 1
    fin = np.isfinite(amount)
    ok = fin & (E_ > 0) & np.isfinite(x)
    y = np.log(np.where(ok, E_, 1.0))
    s, c, r2, n = st.linfit(x[ok], y[ok])
    res = dict(slope=s, icpt=c, r2=r2, n=n, dropped=int(np.sum(fin & ~(E_ > 0))),
               spearman=st.spearman(x[ok], y[ok]) if ok.sum() > 2 else np.nan)
    for a, b in WINDOWS:
        m = ok & (t >= a) & (t < b)
        res['slope_%d_%d' % (a, b)] = st.linfit(x[m], y[m])[0]
        res['n_%d_%d' % (a, b)] = int(m.sum())
    _, beta, r2b = st.multifit(np.column_stack([x[ok], t[ok]]), y[ok])
    res['slope_given_time'] = beta[0]
    res['time_coef'] = beta[1]
    res['r2_with_time'] = r2b
    return res


def summarize(raws, cfg):
    rows, summ = [], dict(modes={})
    modes = sorted(set(r['mode'] for r in raws), key=lambda m: ['annealed', 'quenched', 'cosine'].index(m))
    for mode in modes:
        R_ = [r for r in raws if r['mode'] == mode]
        sm = dict(fits={}, points={}, binned={}, branch={})
        deltas = R_[0]['deltas']
        for di, d in enumerate(deltas):
            for pred in ('lnS', 'r'):
                per = [_fit_seed(r[pred], r['amount_d%d' % di], r['t']) for r in R_]
                row = dict(mode=mode, unit='every cusp', delta_cycles=float(d),
                           predictor='ln S at cusp' if pred == 'lnS' else 'r at cusp (ln e^r)',
                           seeds=len(per), cusps_used=sum(p['n'] for p in per),
                           cusps_dropped_E_le_0=sum(p['dropped'] for p in per))
                for key in ('slope', 'spearman', 'r2', 'slope_given_time', 'time_coef') + \
                        tuple('slope_%d_%d' % w for w in WINDOWS):
                    m, s = st.mean_sd([p[key] for p in per])
                    row[key + '_mean'] = m
                    row[key + '_spread_over_seeds'] = s
                row['kaplan_slope'] = -1.0
                rows.append(row)
                sm['fits'][(di, pred)] = per
                if di == 0:
                    x = np.concatenate([r[pred] for r in R_])
                    E_ = np.concatenate([r['amount_d0'] for r in R_]) - 1
                    ok = np.isfinite(E_) & (E_ > 0)
                    x, E_ = x[ok], E_[ok]
                    stride = max(1, x.size // 4000)
                    sm['points'][pred] = (x[::stride], E_[::stride])
                    if x.size >= 20:
                        edges = np.quantile(x, np.linspace(0, 1, 11))
                        edges[-1] += 1e-9
                        cen = 0.5 * (edges[1:] + edges[:-1])
                        Y = []
                        for r in R_:
                            xx = r[pred]
                            ee = r['amount_d0'] - 1
                            o = np.isfinite(ee) & (ee > 0)
                            kb = np.clip(np.digitize(xx[o], edges) - 1, 0, 9)
                            cnt = np.bincount(kb, minlength=10)
                            Y.append(np.where(cnt > 0, np.bincount(kb, np.log(ee[o]), 10) / np.maximum(cnt, 1), np.nan))
                        sm['binned'][pred] = (cen, np.array(Y))
        # secondary: branches, selection-biased
        for pred in ('lnS_birth', 'r_birth'):
            per = []
            for r in R_:
                E_ = r['br_h_birth'] - 1
                ok = np.isfinite(E_) & (E_ > 0)
                s, c, r2, n = st.linfit(r['br_' + pred][ok], np.log(E_[ok]))
                per.append(dict(slope=s, r2=r2, n=n, spearman=st.spearman(r['br_' + pred][ok], np.log(E_[ok]))))
            row = dict(mode=mode, unit='branches (selection-biased)', delta_cycles='first half cycle',
                       predictor='ln S at birth' if pred == 'lnS_birth' else 'r at birth',
                       seeds=len(per), cusps_used=sum(p['n'] for p in per))
            for key in ('slope', 'spearman', 'r2'):
                m, s = st.mean_sd([p[key] for p in per])
                row[key + '_mean'] = m
                row[key + '_spread_over_seeds'] = s
            row['kaplan_slope'] = -1.0
            rows.append(row)
            sm['branch'][pred] = per
        summ['modes'][mode] = sm
    return rows, summ
