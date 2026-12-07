"""Visible-branch decay vs weakly stretched share, from bands_branches_cusps.py output.
Reads out/annealed_<seed>.npy (seeds 0-9), counts branches alive at mid-cycle,
fits exponential decay over several windows, bootstraps over seeds."""
import numpy as np
rng = np.random.default_rng(1)
SEEDS = range(10); C = 40; T = 801
alive = np.zeros((len(SEEDS), C)); low = np.zeros((len(SEEDS), T))
for i, s in enumerate(SEEDS):
    o = np.load('out/annealed_%d.npy' % s, allow_pickle=True).item()
    for b in ['red', 'green', 'blue']:
        br = o[b]['br']; t0 = br[:, 0]; t1 = br[:, 1]
        for c in range(C): alive[i, c] += ((t0 <= c + 0.5) & (t1 >= c + 0.5)).sum()
        low[i] += o[b]['allS2'] / 3
tt = np.arange(T) / 20
def fa(A, a, b):
    N = np.arange(a, b); y = A[a:b]; ok = y > 0; return -np.polyfit(N[ok], np.log(y[ok]), 1)[0]
def fl(L, a, b):
    sel = (tt >= a) & (tt < b); return -np.polyfit(tt[sel], np.log(L[sel]), 1)[0]
for a, b in [(10, 35), (10, 30), (15, 35)]:
    ra = []; rl = []
    for k in range(2000):
        j = rng.integers(0, len(SEEDS), len(SEEDS)); ra.append(fa(alive[j].mean(0), a, b)); rl.append(fl(low[j].mean(0), a, b))
    print('%d-%d visible branches %.3f [%.3f, %.3f]  weakly stretched share %.3f [%.3f, %.3f]' % (
        a, b, fa(alive.mean(0), a, b), *np.percentile(ra, [2.5, 97.5]), fl(low.mean(0), a, b), *np.percentile(rl, [2.5, 97.5])))
