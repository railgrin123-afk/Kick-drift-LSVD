"""
tracers -- the tracer lattice: a parcel every TRACER_STEP px over the frame,
M = I at cycle 0, followed every cycle with engine.step (the MATLAB arithmetic).

Kept per cycle: S of every parcel; optionally the lean theta (degrees from the
x axis) and the place (8 x 8 blocks of x mod R and y mod P, P = cols/Tau the
period in y); the mean and variance of ln S.

Analysis 6A extras (only when dep_cycles > 0): before each update of M, for
cycles 1..dep_cycles, the median S of (a) the kick's own J alone ("reset") and
(b) this parcel's J times a random other parcel's M ("shuffled past"), one
permutation per cycle from dep_rng = np.random.default_rng(100 + seed) -- the
same draws, in the same order, as dependence_collect.py. dep_rng is returned so
Analysis 6A continues the same generator for its independent-steps copy.
"""
import numpy as np
from . import engine as E


def lattice(cfg, prm):
    R = prm.rows
    ys, xs = np.mgrid[0:R:cfg.tracer_step, 0:R:cfg.tracer_step].astype(float)   # as the reference scripts
    return xs, ys


def run_tracers(kicks, prm, cfg, cycles, dep_cycles=0, dep_rng=None, need_theta=False, need_place=False):
    R, Tau, row0 = prm.rows, prm.Tau, prm.row0
    xs, ys = lattice(cfg, prm)
    st = E.new_state(xs, ys)
    n = st['x'].size
    S = np.ones((cycles + 1, n))
    TH = np.zeros((cycles + 1, n), np.float32) if need_theta else None
    PX = np.zeros((cycles + 1, n), np.int16) if need_place else None
    mean_lnS = np.zeros(cycles + 1)
    var_lnS = np.zeros(cycles + 1)
    med_shuf, med_reset = [1.0], [1.0]
    for N in range(1, cycles + 1):
        dp = kicks[N - 1]
        if N <= dep_cycles:
            x = st['x']
            i0 = np.mod(np.floor(x).astype(np.int64), dp.size)
            f = dp[np.mod(i0 + 1, dp.size)] - dp[i0]
            g = 1 + Tau * f
            a, b, c, d = st['a'], st['b'], st['c'], st['d']
            p = dep_rng.permutation(n)
            med_shuf.append(float(np.median(E.sigma_max(g * a[p] + Tau * c[p], g * b[p] + Tau * d[p],
                                                        f * a[p] + c[p], f * b[p] + d[p]))))
            med_reset.append(float(np.median(E.sigma_max(g, Tau + 0 * g, f, 1 + 0 * g))))
        E.step(st, dp, Tau, row0)
        a, b, c, d = st['a'], st['b'], st['c'], st['d']
        S[N] = E.sigma_max(a, b, c, d)
        lS = np.log(S[N])
        mean_lnS[N] = lS.mean()
        var_lnS[N] = lS.var()
        if TH is not None:
            TH[N] = E.lean_deg(a, b, c, d)
        if PX is not None:
            PX[N] = (np.minimum((np.mod(st['y'], prm.P) / (prm.P / 8)).astype(int), 7) * 8 +
                     np.minimum((np.mod(st['x'], R) / (R / 8)).astype(int), 7))
    return dict(S=S, theta=TH, place=PX, mean_lnS=mean_lnS, var_lnS=var_lnS, n=n,
                med_shuf=np.array(med_shuf), med_reset=np.array(med_reset), dep_cycles=dep_cycles,
                dep_rng=dep_rng)


def random_matrix_shares(slopes, cycles, M, rng, Tau, cuts):
    """P1: a product of independent random Jacobians J = [1 + Tau f, Tau; f, 1], every slope f
    drawn with replacement from `slopes` (the kicks' own slopes) by `rng`. Returns the share
    with S <= c for every cut, cycles 0..cycles. drafts/tracers.py ('random-matrix product'),
    which recorded only c = 2; the draws are the same."""
    a = np.ones(M); b = np.zeros(M); c = np.zeros(M); d = np.ones(M)
    out = np.ones((len(cuts), cycles + 1))
    for N in range(1, cycles + 1):
        f = rng.choice(slopes, M); g = 1 + Tau * f
        a, b, c, d = g * a + Tau * c, g * b + Tau * d, f * a + c, f * b + d
        S = E.sigma_max(a, b, c, d)
        for i, cc in enumerate(cuts):
            out[i, N] = float((S <= cc).mean())
    return out
