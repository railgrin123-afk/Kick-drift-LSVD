"""
Analysis 6A: is S a running product of independent steps, or do the steps depend
on each other? (dependence_collect.py + dependence_plot.py, same definitions)

Tracers every 4 px. Per seed:
  A  median S over the lattice: real; each parcel's own kick on a random other
     parcel's past ("shuffled past"); the kick alone ("reset", past thrown away);
  B  Pearson of ln S(N) with ln S(N+1): real, and an independent-steps copy
     (each cycle every parcel gets the ln S change of a random other parcel);
  C  the ln S change in the next cycle against the change in this one (cycles
     10..C-1 pooled, 20 quantile bins of this cycle's change); Pearson real and
     with the next change taken from a random other parcel;
  D  share with S <= 2, real and copy; decay over cycles 20-40.
Random draws: np.random.default_rng(100 + seed) only, in the reference order
(shuffled past during the run, then the copy, then the next-step shuffle).
"""
import numpy as np
from . import stats as st

NAME = '6a'
NB = 20
FIT = (20, 40)


def requirements(cfg):
    return dict(modes=cfg.modes, seeds=cfg.seeds, cycles=cfg.cycles, tracers=cfg.cycles, dependence=cfg.cycles)


def per_seed(sim, cfg):
    tr = sim['tracers']
    C = cfg.cycles
    if tr['dep_cycles'] != C:
        raise RuntimeError('Analysis 6A needs the tracers run with dep_cycles = cycles')
    rng = tr['dep_rng']                                   # default_rng(100 + seed), continued
    lnS = np.log(tr['S'][:C + 1])
    n = lnS.shape[1]
    D = np.diff(lnS, axis=0)
    L = np.zeros((C + 1, n))
    for N in range(1, C + 1):
        L[N] = L[N - 1] + D[N - 1][rng.permutation(n)]
    out = dict(cycles=C,
               med_real=np.exp(np.median(lnS, axis=1)), med_shuf=tr['med_shuf'][:C + 1],
               med_reset=tr['med_reset'][:C + 1],
               lag_real=np.array([st.pearson(lnS[N], lnS[N + 1]) for N in range(1, C)]),
               lag_copy=np.array([st.pearson(L[N], L[N + 1]) for N in range(1, C)]),
               frac_real=(lnS <= np.log(2)).mean(1), frac_copy=(L <= np.log(2)).mean(1))
    if C > 11:
        pres = np.concatenate([D[N - 1] for N in range(10, C)])
        nxt = np.concatenate([D[N] for N in range(10, C)])
        nxt_c = np.concatenate([D[N][rng.permutation(n)] for N in range(10, C)])
        edges = np.quantile(pres, np.linspace(0, 1, NB + 1))   # this seed's edges (reference: first seed's)
        edges[0] -= 1
        edges[-1] += 1
        k = np.clip(np.digitize(pres, edges) - 1, 0, NB - 1)
        cnt = np.maximum(np.bincount(k, minlength=NB), 1)
        out.update(binx_real=np.bincount(k, pres, NB) / cnt, biny_real=np.bincount(k, nxt, NB) / cnt,
                   biny_copy=np.bincount(k, nxt_c, NB) / cnt,
                   r_real=st.pearson(pres, nxt), r_copy=st.pearson(pres, nxt_c))
    return out


def rate(F, a=FIT[0], b=FIT[1]):
    """dependence_plot.rate: decay of the S <= 2 share over cycles a..b (inclusive)"""
    if F.shape[1] <= b:
        return np.full(F.shape[0], np.nan)
    Ns = np.arange(a, b + 1)
    return np.array([-np.polyfit(Ns, np.log(r[Ns]), 1)[0] if np.all(r[Ns] > 0) else np.nan for r in F])


def summarize(raws, cfg):
    rows, summ = [], dict(modes={})
    modes = [m for m in ('annealed', 'quenched', 'cosine') if any(r['mode'] == m for r in raws)]
    for mode in modes:
        R_ = sorted([r for r in raws if r['mode'] == mode], key=lambda r: r['seed'])
        C = int(R_[0]['cycles'])
        A = {k: np.array([r[k] for r in R_]) for k in R_[0] if isinstance(R_[0][k], np.ndarray)}
        for k in ('r_real', 'r_copy'):
            if k in R_[0]:
                A[k] = np.array([r[k] for r in R_], float)
        A['cycles'] = C
        A['seeds'] = [int(r['seed']) for r in R_]
        summ['modes'][mode] = A

        def add(q, v, ref=''):
            mm, ss = st.mean_sd(v)
            rows.append(dict(mode=mode, quantity=q, mean=mm, spread_over_seeds=ss, seeds=len(R_), reference=ref))
        for N in (1, 10, 20, 30):
            if N < C:
                add('Pearson ln S(%d) with ln S(%d): real' % (N, N + 1), A['lag_real'][:, N - 1])
                add('Pearson ln S(%d) with ln S(%d): independent-steps copy' % (N, N + 1), A['lag_copy'][:, N - 1])
        for N in (10, 20, 30, 40):
            if N <= C:
                add('median S at cycle %d: real' % N, A['med_real'][:, N])
                add('median S at cycle %d: shuffled past' % N, A['med_shuf'][:, N])
                add('median S at cycle %d: reset (kick alone)' % N, A['med_reset'][:, N])
        add('median S, reset (kick alone): smallest over cycles 1..C', A['med_reset'][:, 1:].min(1))
        add('median S, reset (kick alone): largest over cycles 1..C', A['med_reset'][:, 1:].max(1))
        if 'r_real' in A:
            add('Pearson of next ln S change with this one (cycles 10..%d pooled): real' % (C - 1), A['r_real'])
            add('Pearson of next ln S change with this one: independent-steps copy', A['r_copy'])
        rr, rc = rate(A['frac_real']), rate(A['frac_copy'])
        A['rate_real'], A['rate_copy'] = rr, rc
        add('share with S <= 2: decay per cycle over cycles %d-%d, real' % FIT, rr)
        add('share with S <= 2: decay per cycle over cycles %d-%d, independent-steps copy' % FIT, rc)
    return rows, summ
