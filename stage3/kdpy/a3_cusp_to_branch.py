"""
Analysis 3: which cusps become branches?

(1) Chance that a cusp becomes a branch, by birth window (0-5, 5-10, ..., 25-30
    cycles; plus 10-20 for the check) and by stretch quarter at the cusp (ln S and
    r; quarters are ranks within the seed and window), thresholds 1.5 / 2 / 3, b = 4.
(2) Chance of becoming a branch against S at the cusp: cusps born in cycles 5-25,
    ln S bins of 0.25, every (thr, b); fit P(S) = Pmax / (1 + (S/S*)^k).
    Kaplan: S* ~ 1 / (thr * sqrt b) or 1 / ((thr-1) * sqrt b), so the products
    S*.thr.sqrt(b) and S*.(thr-1).sqrt(b) should not depend on (thr, b).
    Free fit over the nine cells: S* ~ thr^-alpha b^-beta.
(3) Brightness against stretch, every cusp coloured by the highest threshold its
    fold reached as a branch (b = 4), with the lines E = thr - 1.
"""
import numpy as np
from scipy.optimize import curve_fit
from . import bands as B
from . import stats as st

NAME = '3'
WINDOWS = tuple((a, a + 5) for a in range(0, 30, 5))
CHECK_WINDOW = (10, 20)
FIT_WINDOW = (5, 25)
LNS_EDGES = np.arange(0, 12.0001, 0.25)
MIN_BIN = 20                                 # cusps per ln S bin (pooled) to enter the fit


def requirements(cfg):
    return dict(modes=cfg.modes, seeds=cfg.seeds, cycles=cfg.cycles, bands=True)


def per_seed(sim, cfg):
    bp = sim['bands']
    C = cfg.cycles
    bt = B.cached_branch_tables(sim, cfg, C)
    sel = bt['cusp_sel']
    cu = bp['cusps'][sel]
    out = dict(t=cu[:, B.CU['t']], lnS=cu[:, B.CU['lnS']], r=cu[:, B.CU['r']], band=cu[:, B.CU['band']],
               amount_b4=B.fold_brightness(bp, 4, 0, C)[sel], delta=cfg.deltas[0],
               thresholds=np.array(cfg.thresholds), widths=np.array(cfg.strip_widths))
    for w in cfg.strip_widths:
        for thr in cfg.thresholds:
            out['became_w%d_%s' % (w, B.tkey(thr))] = bt[(float(thr), int(w))]['became']
    return out


def _pfun(S, Pmax, lns, k):
    return Pmax / (1 + (S / np.exp(lns)) ** k)


def fit_p(lnS, became):
    """fit Pmax/(1+(S/S*)^k) to the binned chance; returns (Pmax, S*, k, centres, share, counts)"""
    kb = np.digitize(lnS, LNS_EDGES) - 1
    nb = LNS_EDGES.size - 1
    ok = (kb >= 0) & (kb < nb)
    cnt = np.bincount(kb[ok], minlength=nb).astype(float)
    hit = np.bincount(kb[ok], weights=became[ok].astype(float), minlength=nb)
    share = np.where(cnt > 0, hit / np.maximum(cnt, 1), np.nan)
    cen = np.exp(0.5 * (LNS_EDGES[1:] + LNS_EDGES[:-1]))
    use = cnt >= MIN_BIN
    res = (np.nan, np.nan, np.nan)
    if use.sum() >= 4 and np.nanmax(share[use]) > 0:
        p0 = np.nanmax(share[use])
        half = cen[use][np.argmin(np.abs(share[use] - p0 / 2))]
        try:
            pp, _ = curve_fit(_pfun, cen[use], share[use], p0=(p0, np.log(half), 2.0),
                              sigma=1 / np.sqrt(cnt[use]), bounds=([0, -5, 0.1], [1, 20, 30]), maxfev=20000)
            res = (pp[0], np.exp(pp[1]), pp[2])
        except (RuntimeError, ValueError):
            pass
    return res + (cen, share, cnt)


def summarize(raws, cfg):
    rows, summ = [], dict(modes={})
    modes = [m for m in ('annealed', 'quenched', 'cosine') if any(r['mode'] == m for r in raws)]
    for mode in modes:
        R_ = [r for r in raws if r['mode'] == mode]
        thrs = [float(t) for t in R_[0]['thresholds']]
        widths = [int(w) for w in R_[0]['widths']]
        sm = dict(thresholds=thrs, widths=widths, quart={}, pfit={}, cells={}, scatter={})
        # (1) chance by window and stretch quarter, b = 4
        for thr in thrs:
            for pred in ('lnS', 'r'):
                for win in WINDOWS + (CHECK_WINDOW,):
                    sh = np.full((len(R_), 4), np.nan)
                    ntot = 0
                    for i, r in enumerate(R_):
                        m = (r['t'] >= win[0]) & (r['t'] < win[1])
                        if m.sum() < 8:
                            continue
                        q = st.quartile_index(r[pred][m])
                        bec = r['became_w4_%s' % B.tkey(thr)][m]
                        ntot += int(m.sum())
                        for qq in range(4):
                            sh[i, qq] = bec[q == qq].mean()
                    for qq in range(4):
                        mm, ss = st.mean_sd(sh[:, qq])
                        rows.append(dict(mode=mode, part='chance by birth window and stretch quarter', thr=thr, b=4,
                                         predictor='ln S' if pred == 'lnS' else 'r', window='%d-%d' % win,
                                         quarter=qq + 1, quarter_meaning='1 = least stretched, 4 = most',
                                         share_mean=mm, share_spread_over_seeds=ss, cusps=ntot))
                    sm['quart'][(thr, pred, win)] = sh
        # (2) chance against S, Pmax/(1+(S/S*)^k), every (thr, b)
        for w in widths:
            for thr in thrs:
                key = 'became_w%d_%s' % (w, B.tkey(thr))
                sel = [(r['t'] >= FIT_WINDOW[0]) & (r['t'] < FIT_WINDOW[1]) for r in R_]
                lnS_all = np.concatenate([r['lnS'][m] for r, m in zip(R_, sel)])
                bec_all = np.concatenate([r[key][m] for r, m in zip(R_, sel)])
                Pmax, Ss, k, cen, share, cnt = fit_p(lnS_all, bec_all)
                per = [fit_p(r['lnS'][m], r[key][m])[:3] for r, m in zip(R_, sel)]
                per = np.array(per, float)
                sm['pfit'][(thr, w)] = dict(Pmax=Pmax, Ss=Ss, k=k, cen=cen, share=share, cnt=cnt, per=per)
                kap1 = Ss * thr * np.sqrt(w)
                kap2 = Ss * (thr - 1) * np.sqrt(w)
                row = dict(mode=mode, part='chance against S at the cusp (cycles 5-25)', thr=thr, b=w,
                           Pmax=Pmax, S_star=Ss, k=k, cusps=int(cnt.sum()),
                           S_star_x_thr_x_sqrt_b=kap1, S_star_x_thr_minus_1_x_sqrt_b=kap2)
                for j, nm in enumerate(('Pmax', 'S_star', 'k')):
                    row[nm + '_spread_over_seeds'] = st.mean_sd(per[:, j])[1]
                row['S_star_x_thr_x_sqrt_b_spread_over_seeds'] = st.mean_sd(per[:, 1] * thr * np.sqrt(w))[1]
                row['S_star_x_thr_minus_1_x_sqrt_b_spread_over_seeds'] = st.mean_sd(per[:, 1] * (thr - 1) * np.sqrt(w))[1]
                rows.append(row)
        # free fit ln S* = c - alpha ln thr - beta ln b (pooled cells, and per seed for the spread)
        for variant, tf in (('thr', lambda t: t), ('thr - 1', lambda t: t - 1)):
            def ab(get):
                X, y = [], []
                for w in widths:
                    for thr in thrs:
                        v = get(thr, w)
                        if np.isfinite(v) and v > 0 and tf(thr) > 0:
                            X.append([np.log(tf(thr)), np.log(w)])
                            y.append(np.log(v))
                if len(y) < 4:
                    return np.nan, np.nan
                _, beta, _ = st.multifit(np.array(X), np.array(y))
                return -beta[0], -beta[1]
            al, be = ab(lambda thr, w: sm['pfit'][(thr, w)]['Ss'])
            per = [ab(lambda thr, w, i=i: sm['pfit'][(thr, w)]['per'][i, 1]) for i in range(len(R_))]
            per = np.array(per, float)
            rows.append(dict(mode=mode, part='free fit S* ~ (%s)^-alpha b^-beta' % variant,
                             alpha=al, alpha_spread_over_seeds=st.mean_sd(per[:, 0])[1],
                             beta=be, beta_spread_over_seeds=st.mean_sd(per[:, 1])[1],
                             kaplan_alpha=1.0, kaplan_beta=0.5))
            sm['cells'][variant] = (al, be, per)
        # (3) brightness against stretch, coloured by the highest threshold reached (b = 4)
        lv = []
        for r in R_:
            top = np.zeros(r['t'].size)
            for thr in thrs:
                top = np.where(r['became_w4_%s' % B.tkey(thr)].astype(bool), thr, top)
            lv.append(top)
        x = np.concatenate([r['lnS'] for r in R_])
        E_ = np.concatenate([r['amount_b4'] for r in R_]) - 1
        top = np.concatenate(lv)
        ok = np.isfinite(E_) & (E_ > 0)
        stride = max(1, int(ok.sum()) // 6000)
        sm['scatter'] = dict(lnS=x[ok][::stride], E=E_[ok][::stride], top=top[ok][::stride],
                             delta=float(R_[0]['delta']))
        summ['modes'][mode] = sm
    return rows, summ
