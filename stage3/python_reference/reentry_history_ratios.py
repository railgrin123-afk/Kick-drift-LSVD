"""Does a parcel's low-stretch past raise its chance of coming back?
Parcels above S = 2 at cycle N; outcome: S <= 2 at N + 1. Three history comparisons:
  A  left 1 cycle ago  vs  out for 3 or more cycles
  B  spent many cycles at S <= 2 so far (above the median of parcels out now)  vs  few
  C  came back at least once before  vs  never came back (the R2 comparison)
each: no control, same S, same S + direction, same S + direction + place.
Usage: python mem2.py <mode> <seed>"""
import sys
sys.path.insert(0, '/home/claude/work/pyz/python')
import numpy as np
import kd_engine as E

mode, seed = sys.argv[1], int(sys.argv[2])
C = 31
prm = E.Params(cycles=C, mode=mode, seed=seed, K_STD=0.5)
kk = E.make_kicks(prm)
R, Tau, row0 = prm.rows, prm.Tau, prm.row0
ys, xs = np.mgrid[0:R:4, 0:R:4].astype(float)
st = E.new_state(xs, ys); n = st['x'].size
S = np.ones((C + 1, n)); TH = np.zeros((C + 1, n), np.float32); PX = np.zeros((C + 1, n), np.int16)
for N in range(1, C + 1):
    E.step(st, kk[N - 1], Tau, row0)
    a, b, c, d = st['a'], st['b'], st['c'], st['d']
    S[N] = E.sigma_max(a, b, c, d)
    TH[N] = np.degrees(0.5 * np.arctan2(2 * (a * c + b * d), (a * a + b * b) - (c * c + d * d)))
    PX[N] = np.minimum((np.mod(st['y'], prm.P) / (prm.P / 8)).astype(int), 7) * 8 + \
        np.minimum((np.mod(st['x'], R) / (R / 8)).astype(int), 7)
low = S <= 2
RB = np.array([2, 2.1, 2.2, 2.3, 2.4, 2.5, 2.65, 2.8, 3, 3.5, 4, 5, 7, 10, 20, 100, np.inf])


def parts(strata, g, y):
    m = strata.max() + 1
    n1 = np.bincount(strata[g], minlength=m); n0 = np.bincount(strata[~g], minlength=m)
    a = np.bincount(strata[g], weights=y[g], minlength=m); c = np.bincount(strata[~g], weights=y[~g], minlength=m)
    T = n1 + n0; ok = (n1 > 0) & (n0 > 0)
    return (a[ok] * n0[ok] / T[ok]).sum(), (c[ok] * n1[ok] / T[ok]).sum()


num = np.zeros((3, 4)); den = np.zeros((3, 4)); raw = np.zeros((3, 4))   # raw: n1, hits1, n0, hits0
since = np.zeros(n, int)            # cycles since last at S <= 2 (0 while low)
tlow = np.zeros(n, int)             # cycles spent at S <= 2 so far (cycles 1..N)
came = np.zeros(n, bool)
for N in range(1, C):
    since = np.where(low[N], 0, since + 1)
    tlow += low[N]
    came |= low[N] & ~low[N - 1]
    out = ~low[N]
    if N < 3 or not out.any():
        continue
    y = low[N + 1][out].astype(float)
    sb = np.digitize(S[N][out], RB) - 1
    tb = np.minimum(((TH[N][out] + 90) / 10).astype(int), 17)
    pb = PX[N][out].astype(int)
    strata = [np.zeros(sb.size, int), sb, sb * 18 + tb, (sb * 18 + tb) * 64 + pb]
    sn = since[out]; tl = tlow[out]
    groups = [(sn == 1, (sn == 1) | (sn >= 3)),
              (tl > np.median(tl), np.ones(sn.size, bool)),
              (came[out], np.ones(sn.size, bool))]
    for gi, (g, use) in enumerate(groups):
        for si, s_ in enumerate(strata):
            p, q = parts(s_[use], g[use], y[use]); num[gi, si] += p; den[gi, si] += q
        raw[gi] += [g[use].sum(), y[use][g[use]].sum(), (~g[use]).sum(), y[use][~g[use]].sum()]
np.savez(f'/home/claude/work/dep/out/mem2_{mode}_{seed}.npz', ratio=num / den, raw=raw)
print(mode, seed, np.round(num / den, 3).tolist())
