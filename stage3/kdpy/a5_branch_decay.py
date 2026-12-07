"""
Analysis 5: how fast do visible branches die out, and what sets the rate?

Annealed only, seeds a5_seeds (0-19), a5_cycles (60) cycles, all bands, b = 4,
thresholds 1.5 / 2 / 3. Branches alive at each mid-cycle (t0 <= N + 0.5 <= t1),
summed over the bands. Decay rate = -slope of ln(mean over seeds) against the
cycle, over windows 10-35, 15-45, 20-55 (cycles a..b-1, as branch_decay_check.py).
95% intervals from 2000 bootstrap resamples of the seeds, generator
np.random.default_rng(1), one resample per draw shared by every quantity (the
reference order: for each window, 2000 draws of rng.integers(0, n, n)).

Fix 3 -- branch decay that does not depend on counting regions. At thresholds 1.5, 2, 3
(b = 4, branches = the kept regions: amount >= thr for >= MINLIFE cycles), at every moment:
  * the share of the band's material inside branches: sum over strips inside a branch of the
    amount, divided by the number of strips (the band's total material is 1 in these units);
  * the total excess brightness above the threshold: sum over the same strips of
    (amount - thr), divided by the number of strips;
both the mean over the bands, decay fitted at the moment resolution over the same windows
(and bootstrap draws) as the count. The count stays as one series.

Compared with:
  * the low-stretch share of the same bands (S <= 1.5, 2, 3), decay fitted at the
    moment resolution over the same window;
  * the whole tracer lattice: share with S <= 2, decay over cycles a5_fit_from..end;
  * log-normal stretch: lambda^2 / (2 D), lambda and D the slopes of the mean and
    variance of ln S over cycles a5_fit_from..end;
  * caustic count growth (exact centre lines, raw, mean over bands, cycles 10-30).
"""
import numpy as np
from . import bands as B
from . import stats as st

NAME = '5'
W = 4


def requirements(cfg):
    C = int(cfg.a5_cycles)
    return dict(modes=['annealed'], seeds=cfg.a5_seeds, cycles=C, bands=C, tracers=C,
                exact=min(C, int(cfg.caustic_nmax)))


def per_seed(sim, cfg):
    bp, tr = sim['bands'], sim['tracers']
    C = int(cfg.a5_cycles)
    NS = int(bp['nsub'])
    T = C * NS + 1
    nb = len(bp['names'])
    out = dict(cycles=C, nsub=NS, thresholds=np.array(cfg.thresholds), low_c=np.array(B.LOW_C))
    for thr in cfg.thresholds:
        tabs = []
        share = np.zeros(T)
        excess = np.zeros(T)
        for k in range(nb):
            Hk = bp['H'][W][k, :T]
            tab, lab = B.labels(Hk, float(thr), W, bp['LS'][W][k, :T], bp['LR'][W][k, :T], cfg.minlife, NS)
            tabs.append(tab)
            inb = lab > 0
            share += (Hk * inb).sum(1) / Hk.shape[1]
            excess += ((Hk - float(thr)) * inb).sum(1) / Hk.shape[1]
        br = np.vstack(tabs) if tabs else np.zeros((0, len(B.BR)))
        t0, t1 = br[:, B.BR['t0']], br[:, B.BR['t1']]
        out['alive_' + B.tkey(thr)] = np.array([((t0 <= c + 0.5) & (t1 >= c + 0.5)).sum() for c in range(C)], float)
        out['n_branches_' + B.tkey(thr)] = br.shape[0]
        out['matshare_' + B.tkey(thr)] = share / nb
        out['excess_' + B.tkey(thr)] = excess / nb
    out['low'] = bp['low'][:, :T].mean(0)                 # moment, c  (mean of the bands' shares)
    S = tr['S'][:C + 1]
    out['lattice_S2'] = (S <= 2).mean(1)
    out['mean_lnS'] = tr['mean_lnS'][:C + 1]
    out['var_lnS'] = tr['var_lnS'][:C + 1]
    Ce = min(C, int(cfg.caustic_nmax))
    out['caustics'] = np.nanmean(np.array([e['raw'][:Ce + 1] for e in sim['exact']]), 0)
    return out


def _fa(A, a, b):
    """branch_decay_check.fa: decay of A[N] over N = a..b-1"""
    N = np.arange(a, b)
    if b > A.size:
        return np.nan
    y = A[a:b]
    ok = y > 0
    if ok.sum() < 3:
        return np.nan
    return -np.polyfit(N[ok], np.log(y[ok]), 1)[0]


def _fl(L, tt, a, b):
    """branch_decay_check.fl: decay of L(t) over a <= t < b at the moment resolution"""
    sel = (tt >= a) & (tt < b) & (L > 0)
    if tt[-1] < b - 1 or sel.sum() < 3:
        return np.nan
    return -np.polyfit(tt[sel], np.log(L[sel]), 1)[0]


def window_rates(R_, windows, n_boot):
    """decay rates of every quantity over every window, with bootstrap intervals.
    Generator default_rng(1), created once for this set of windows."""
    thrs = [float(t) for t in R_[0]['thresholds']]
    lowc = [float(c) for c in R_[0]['low_c']]
    NS = int(R_[0]['nsub'])
    alive = {thr: np.array([r['alive_' + B.tkey(thr)] for r in R_]) for thr in thrs}
    mats = {thr: np.array([r['matshare_' + B.tkey(thr)] for r in R_]) for thr in thrs}
    excs = {thr: np.array([r['excess_' + B.tkey(thr)] for r in R_]) for thr in thrs}
    low = np.array([r['low'] for r in R_])                 # seed, moment, c
    tt = np.arange(low.shape[1]) / NS
    n = len(R_)
    rng = np.random.default_rng(1)
    res = {}
    for (a, b) in windows:
        qs = {('branches', thr): (lambda j, thr=thr: _fa(alive[thr][j].mean(0), a, b)) for thr in thrs}
        qs.update({('material share', thr): (lambda j, thr=thr: _fl(mats[thr][j].mean(0), tt, a, b)) for thr in thrs})
        qs.update({('excess', thr): (lambda j, thr=thr: _fl(excs[thr][j].mean(0), tt, a, b)) for thr in thrs})
        qs.update({('low share', c): (lambda j, ci=ci: _fl(low[j, :, ci].mean(0), tt, a, b)) for ci, c in enumerate(lowc)})
        draws = {k: [] for k in qs}
        for _ in range(n_boot):
            j = rng.integers(0, n, n)
            for k, f in qs.items():
                draws[k].append(f(j))
        allj = np.arange(n)
        for k, f in qs.items():
            d = np.array(draws[k], float)
            d = d[np.isfinite(d)]
            lo, hi = np.percentile(d, [2.5, 97.5]) if d.size else (np.nan, np.nan)
            res[(k[0], k[1], a, b)] = (f(allj), lo, hi)
    return res


def summarize(raws, cfg):
    rows, summ = [], dict(modes={})
    R_ = sorted([r for r in raws if r['mode'] == 'annealed'], key=lambda r: r['seed'])
    if not R_:
        return rows, summ
    C = int(R_[0]['cycles'])
    sm = dict(seeds=[int(r['seed']) for r in R_], cycles=C)
    main = window_rates(R_, cfg.a5_windows, cfg.n_boot)
    chk = window_rates(R_, cfg.a5_check_windows, cfg.n_boot)
    sm['main'], sm['check'] = main, chk
    names = {'branches': 'visible branches alive (count of regions, b = 4, thr %g)',
             'material share': 'share of band material inside branches (b = 4, thr %g)',
             'excess': 'total excess brightness above the threshold inside branches (b = 4, thr %g)',
             'low share': 'band share with S <= %g'}
    for tag, res in (('main windows', main), ('check windows', chk)):
        for (what, level, a, b), (v, lo, hi) in res.items():
            rows.append(dict(mode='annealed', windows=tag, quantity=names[what] % level,
                             window='%d-%d' % (a, b), decay_per_cycle=v, ci95_low=lo, ci95_high=hi,
                             interval='bootstrap over seeds, %d resamples' % cfg.n_boot, seeds=len(R_)))
    # whole lattice and log-normal, per seed
    a0 = cfg.a5_fit_from
    Ns = np.arange(a0, C + 1)
    lat = np.array([st.decay_rate(Ns, r['lattice_S2'][Ns]) for r in R_])
    lam = np.array([st.slope(Ns, r['mean_lnS'][Ns]) for r in R_])
    D = np.array([st.slope(Ns, r['var_lnS'][Ns]) for r in R_])
    ln_rate = lam ** 2 / (2 * D)
    a, b = cfg.caustic_fit
    gr = []
    for r in R_:
        cc = r['caustics']
        N2 = np.arange(a, b + 1)
        N2 = N2[N2 < cc.size]
        gr.append(st.growth_rate(N2, cc[N2]) if N2.size >= 3 else np.nan)
    gr = np.array(gr)
    sm.update(lattice=lat, lam=lam, D=D, lognormal=ln_rate, caustic_growth=gr,
              alive={float(t): np.array([r['alive_' + B.tkey(t)] for r in R_]) for t in R_[0]['thresholds']},
              matshare={float(t): np.array([r['matshare_' + B.tkey(t)] for r in R_]) for t in R_[0]['thresholds']},
              excess={float(t): np.array([r['excess_' + B.tkey(t)] for r in R_]) for t in R_[0]['thresholds']},
              low=np.array([r['low'] for r in R_]), nsub=int(R_[0]['nsub']),
              lattice_S2=np.array([r['lattice_S2'] for r in R_]))
    for nm, v, span in (('whole tracer lattice: share with S <= 2, decay per cycle', lat, '%d-%d' % (a0, C)),
                        ('lambda (slope of mean ln S)', lam, '%d-%d' % (a0, C)),
                        ('D (slope of variance of ln S)', D, '%d-%d' % (a0, C)),
                        ('log-normal decay lambda^2 / (2 D)', ln_rate, '%d-%d' % (a0, C)),
                        ('caustic count growth per cycle (exact)', gr, '%d-%d' % (a, b))):
        mm, ss = st.mean_sd(v)
        rows.append(dict(mode='annealed', windows='per seed', quantity=nm, window=span, decay_per_cycle=mm,
                         spread_over_seeds=ss, seeds=len(R_)))
    summ['modes']['annealed'] = sm
    return rows, summ
