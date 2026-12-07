"""
Analysis 6B: does a low-stretch past make a parcel come back to S <= 2?
(reentry_by_lean_collect.py, reentry_by_lean_plot.py, reentry_history_ratios.py)

Tracers every 4 px; lean theta and place (8 x 8 blocks of x mod R and y mod P).
Parcels above S = 2 at cycle N (N = a6b_first..a6b_last); outcome: S <= 2 at N + 1.
  A  chance of S <= 2 next cycle against S now (2 < S <= 5), "just left" (S <= 2
     one cycle ago) against "out for 3 or more cycles";
  B  lean of the parcels with 2 < S <= 2.5, by group;
  C  chance of coming back against lean (2 < S <= 2.5);
  D  ratio of comeback chances, history group / the rest, within groups that look
     the same now: none, same S, same S + lean, same S + lean + place
     (Mantel-Haenszel weights, as reentry_history_ratios.py), for
       (i)   just left vs out >= 3 cycles,
       (ii)  many cycles in the low set so far (above the median of parcels out now) vs not,
       (iii) came back at least once before vs never.
     Part D is repeated for every low set S <= c, c in LOW_CUTS (1.5, 2, 3): the history
     (just left, cycles in the set, came back) and the outcome both use S <= c, and the
     "same S" strata are RB_D scaled by c / 2 (identical to RB_D for c = 2).
  P2 (comeback_nearness_and_lean; drafts/tracers.py): the chance of S <= 2 next cycle against
     S now (bins RB_P2, 2 < S <= 5) and the lean (15-degree bins), all parcels, cycles
     a6b_first..a6b_last, counts per seed (cells with < 200 parcels pooled are left blank).
No random draws.
"""
import numpy as np
from . import stats as st

NAME = '6b'
RB_A = np.array([2, 2.1, 2.2, 2.3, 2.4, 2.5, 2.65, 2.8, 3, 3.5, 4, 5])
TB = np.arange(-90, 91, 15)
RB_D = np.array([2, 2.1, 2.2, 2.3, 2.4, 2.5, 2.65, 2.8, 3, 3.5, 4, 5, 7, 10, 20, 100, np.inf])
RB_P2 = np.array([2, 2.1, 2.2, 2.35, 2.5, 2.75, 3, 3.5, 4, 5])
P2_MIN = 200
CONTROLS = ('none', 'same S', 'same S + lean', 'same S + lean + place')
GROUPS = ('(i) just left vs out >= 3 cycles', '(ii) many cycles in the low set vs few',
          '(iii) came back before vs never')


def requirements(cfg):
    return dict(modes=cfg.modes, seeds=cfg.seeds, cycles=cfg.a6b_last + 1, tracers=cfg.a6b_last + 1,
                theta=True, place=True)


def _cuts(cfg):
    """the low cuts of part D; 2 is always computed (parts A-C and the reference checks use it)"""
    return sorted(set(float(c) for c in cfg.low_cuts) | {2.0})


def _parts(strata, g, y):
    m = strata.max() + 1
    n1 = np.bincount(strata[g], minlength=m)
    n0 = np.bincount(strata[~g], minlength=m)
    a = np.bincount(strata[g], weights=y[g], minlength=m)
    c = np.bincount(strata[~g], weights=y[~g], minlength=m)
    T = n1 + n0
    ok = (n1 > 0) & (n0 > 0)
    return (a[ok] * n0[ok] / T[ok]).sum(), (c[ok] * n1[ok] / T[ok]).sum()


def per_seed(sim, cfg):
    tr = sim['tracers']
    C = cfg.a6b_last + 1
    S = tr['S'][:C + 1]
    TH = tr['theta'][:C + 1]
    PX = tr['place'][:C + 1]
    n = S.shape[1]
    cuts = _cuts(cfg)
    i2 = cuts.index(2.0)
    nbA, nt = RB_A.size - 1, TB.size - 1
    cnt = np.zeros((2, nbA)); hit = np.zeros((2, nbA))
    up = np.zeros((2, 2)); ct = np.zeros((2, nt)); ht = np.zeros((2, nt))
    nc = len(cuts)
    num = np.zeros((nc, 3, 4)); den = np.zeros((nc, 3, 4)); raw = np.zeros((nc, 3, 4))   # raw: n1, hits1, n0, hits0
    since = np.zeros((nc, n), int)
    tlow = np.zeros((nc, n), int)
    came = np.zeros((nc, n), bool)
    np2 = RB_P2.size - 1
    p2n = np.zeros((np2, nt)); p2k = np.zeros((np2, nt))
    for N in range(1, C):
        lows = [(S[N - 1] <= c, S[N] <= c, S[N + 1] <= c) for c in cuts]
        for ci, (l0, l1, _) in enumerate(lows):
            since[ci] = np.where(l1, 0, since[ci] + 1)
            tlow[ci] += l1
            came[ci] |= l1 & ~l0
        if N < cfg.a6b_first:
            continue
        low1 = lows[i2][2]                                   # S <= 2 next cycle
        # A, B, C (reentry_by_lean_collect.py), low set S <= 2
        for gi, g in enumerate([since[i2] == 1, since[i2] >= 3]):
            sel = g & (S[N] > 2) & (S[N] <= 5)
            k = np.digitize(S[N][sel], RB_A) - 1
            y = low1[sel]
            cnt[gi] += np.bincount(k, minlength=nbA)[:nbA]
            hit[gi] += np.bincount(k, y, minlength=nbA)[:nbA]
            s2 = g & (S[N] > 2) & (S[N] <= 2.5)
            up[gi] += [s2.sum(), (np.abs(TH[N][s2]) >= 75).sum()]
            kt = np.clip(np.digitize(TH[N][s2], TB) - 1, 0, nt - 1)
            ct[gi] += np.bincount(kt, minlength=nt)
            ht[gi] += np.bincount(kt, low1[s2], minlength=nt)
        # P2 (drafts/tracers.py, comeback map): every parcel with 2 < S <= 5
        sel = (S[N] > 2) & (S[N] <= 5)
        i = np.clip(np.digitize(S[N][sel], RB_P2) - 1, 0, np2 - 1)
        j = np.clip(np.digitize(TH[N][sel], TB) - 1, 0, nt - 1)
        np.add.at(p2n, (i, j), 1)
        np.add.at(p2k, (i, j), low1[sel])
        # D (reentry_history_ratios.py), every low cut
        for ci, c in enumerate(cuts):
            l1, ln1 = lows[ci][1], lows[ci][2]
            out_ = ~l1
            if not out_.any():
                continue
            y = ln1[out_].astype(float)
            sb = np.digitize(S[N][out_], RB_D * (c / 2.0)) - 1
            tb = np.minimum(((TH[N][out_] + 90) / 10).astype(int), 17)
            pb = PX[N][out_].astype(int)
            strata = [np.zeros(sb.size, int), sb, sb * 18 + tb, (sb * 18 + tb) * 64 + pb]
            sn = since[ci][out_]
            tl = tlow[ci][out_]
            groups = [(sn == 1, (sn == 1) | (sn >= 3)),
                      (tl > np.median(tl), np.ones(sn.size, bool)),
                      (came[ci][out_], np.ones(sn.size, bool))]
            for gi, (g, use) in enumerate(groups):
                for si, s_ in enumerate(strata):
                    p, q = _parts(s_[use], g[use], y[use])
                    num[ci, gi, si] += p
                    den[ci, gi, si] += q
                raw[ci, gi] += [g[use].sum(), y[use][g[use]].sum(), (~g[use]).sum(), y[use][~g[use]].sum()]
    with np.errstate(invalid='ignore', divide='ignore'):
        ratio = num / den
    return dict(n=cnt, k=hit, up=up, nt=ct, kt=ht, ratio=ratio[i2], raw=raw[i2], ratio_cuts=ratio, raw_cuts=raw,
                low_cuts=np.array(cuts), RB=RB_A, TB=TB, first=cfg.a6b_first, last=cfg.a6b_last,
                p2_n=p2n, p2_k=p2k, RB_P2=RB_P2)


def summarize(raws, cfg):
    rows, summ = [], dict(modes={})
    modes = [m for m in ('annealed', 'quenched', 'cosine') if any(r['mode'] == m for r in raws)]
    for mode in modes:
        R_ = sorted([r for r in raws if r['mode'] == mode], key=lambda r: r['seed'])
        n = np.array([r['n'] for r in R_]); k = np.array([r['k'] for r in R_])
        raw = np.array([r['raw'] for r in R_]); rat = np.array([r['ratio'] for r in R_])
        ct = np.array([r['nt'] for r in R_]).sum(0); kt = np.array([r['kt'] for r in R_]).sum(0)
        with np.errstate(invalid='ignore', divide='ignore'):
            P = k / n                                        # seed, group, S bin
            near_rec = n[:, 0, :5].sum(1) / raw[:, 0, 0]
            near_lng = n[:, 1, :5].sum(1) / raw[:, 0, 2]
        c = 0.5 * (TB[:-1] + TB[1:])
        lean_share = ct[0][(c > 15) & (c < 60)].sum() / max(ct[0].sum(), 1)
        sm = dict(P=P, n=n, k=k, ct=ct, kt=kt, ratio=rat, near_rec=near_rec, near_lng=near_lng,
                  lean_share=lean_share, RB=RB_A, TB=TB, seeds=[int(r['seed']) for r in R_],
                  first=int(R_[0]['first']), last=int(R_[0]['last']))
        summ['modes'][mode] = sm

        def add(q, v, extra=None):
            mm, ss = st.mean_sd(v)
            row = dict(mode=mode, quantity=q, mean=mm, spread_over_seeds=ss, seeds=len(R_))
            row.update(extra or {})
            rows.append(row)
        add('chance of S <= 2 next cycle, S 2-2.1: just left', P[:, 0, 0])
        add('chance of S <= 2 next cycle, S 2-2.1: out >= 3 cycles', P[:, 1, 0])
        add('ratio just left / out >= 3 cycles at S 2-2.1 (per seed)', P[:, 0, 0] / P[:, 1, 0],
            dict(smallest_seed=np.nanmin(P[:, 0, 0] / P[:, 1, 0]), largest_seed=np.nanmax(P[:, 0, 0] / P[:, 1, 0])))
        add('share at S <= 2.5 among parcels out now: just left', near_rec)
        add('share at S <= 2.5 among parcels out now: out >= 3 cycles', near_lng)
        rows.append(dict(mode=mode, quantity='share of just-left parcels (S 2-2.5) leaning +15 to +60 deg (pooled)',
                         mean=lean_share, seeds=len(R_)))
        for gi, gn in enumerate(GROUPS):
            for si, cn in enumerate(CONTROLS):
                add('comeback ratio %s, control: %s' % (gn, cn), rat[:, gi, si])
        # part D at every low cut
        cuts = [float(c) for c in R_[0]['low_cuts']]
        rc = np.array([r['ratio_cuts'] for r in R_])                 # seed, cut, group, control
        sm['low_cuts'] = cuts
        sm['ratio_cuts'] = rc
        for ci, c in enumerate(cuts):
            for gi, gn in enumerate(GROUPS):
                for si, cn in enumerate(CONTROLS):
                    add('low set S <= %g: comeback ratio %s, control: %s' % (c, gn, cn), rc[:, ci, gi, si],
                        dict(low_cut=c))
        for gi, gn in enumerate(('just left', 'out >= 3 cycles')):
            for j in range(RB_A.size - 1):
                add('chance of S <= 2 next cycle, %s, S %g-%g' % (gn, RB_A[j], RB_A[j + 1]), P[:, gi, j])
        # P2: pooled counts, cells with < P2_MIN parcels blank
        pn = np.array([r['p2_n'] for r in R_])
        pk = np.array([r['p2_k'] for r in R_])
        sm['p2'] = p2_numbers(pn, pk, R_[0]['RB_P2'], TB)
        if {0, 1, 2, 3, 4} <= set(sm['seeds']):
            ii = [i for i, s in enumerate(sm['seeds']) if s in (0, 1, 2, 3, 4)]
            sm['p2_ref'] = p2_numbers(pn[ii], pk[ii], R_[0]['RB_P2'], TB)
        P2 = sm['p2']['P']
        for i in range(P2.shape[0]):
            row = dict(mode=mode, quantity='P2 %% back at S <= 2 next cycle, S now %g-%g, by lean' % (
                sm['p2']['RB'][i], sm['p2']['RB'][i + 1]), seeds=len(R_))
            for j in range(P2.shape[1]):
                row['lean %+d..%+d' % (TB[j], TB[j + 1])] = P2[i, j]
            rows.append(row)
    return rows, summ


def p2_numbers(pn, pk, RB, TB_):
    """P2 (drafts/p2_reentry.py): pooled over the seeds given, % per cell, blank below P2_MIN"""
    n = pn.sum(0)
    k = pk.sum(0)
    with np.errstate(invalid='ignore', divide='ignore'):
        P = np.where(n >= P2_MIN, 100 * k / np.maximum(n, 1), np.nan)
        P_seed = np.where(pn >= 1, 100 * pk / np.maximum(pn, 1), np.nan)
        allP = 100 * k.sum(1) / n.sum(1)
    return dict(P=P, n=n, k=k, P_seed=P_seed, all=allP, RB=np.asarray(RB), TB=np.asarray(TB_))
