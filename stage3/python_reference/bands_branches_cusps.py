"""Branches, cusps and stretch on the three bands, one run.
Usage: python br2.py <mode> <seed>  ->  out/<mode>_<seed>.npz
For each band: material points every 2 px across the band and 0.5 px along it,
followed with their monodromy M for 40 cycles, 20 moments per cycle.
  H   amount of band per 4-px strip / even amount (the branched-flow map)
  LS  sum of ln S of the material in each strip (geometric-mean S of a branch)
  L2  amount with S <= 2;  Q5 amount in the lowest 5% of S of the band at that moment
Centre line of each band (0.25 px spacing): exact sign changes of a = caustics;
a cusp = a run of points whose a flips sign together inside a region that had one
sign, so two new caustics appear. Recorded with the S of the material there.
"""
import sys
sys.path.insert(0, '/home/claude/work/pyz/python'); sys.path.insert(0, '/home/claude/work/rb')
import numpy as np
import kd_engine as E
from scipy import ndimage as ndi

mode, seed = sys.argv[1], int(sys.argv[2])
R = 1920; SUB = 20; NMAX = 40; nb = R // 4
prm = E.Params(cycles=NMAX, mode=mode, seed=seed, K_STD=0.5)
kk = E.make_kicks(prm); Tau, row0 = prm.Tau, prm.row0
u = R / 41.0
row_of = lambda yd: (41 - yd) * u
BANDS = {'red': (row_of(23.5), row_of(22.5)), 'green': (row_of(20.5), row_of(19.5)), 'blue': (row_of(17.5), row_of(16.5))}
LSE = np.linspace(0, 12, 121)          # ln S bins for the cusp rate


def kick(st, dp):
    x = st['x']; xf = np.floor(x); i0 = np.mod(xf.astype(np.int64), R); d0 = dp[i0]; fp = dp[(i0 + 1) % R] - d0
    st['y'] = st['y'] + d0 + fp * (x - xf); st['c'] = st['c'] + fp * st['a']; st['d'] = st['d'] + fp * st['b']


def lnS(a, b, c, d):
    return np.log(E.sigma_max(a, b, c, d))


out = {}
for band, (r0, r1) in BANDS.items():
    yy = np.arange(np.ceil(r0), np.floor(r1) + 1, 2.0)
    X, Y = np.meshgrid(np.arange(0, R, 0.5), yy)
    st = E.new_state(X.ravel(), Y.ravel()); n0 = st['x'].size / nb
    yc = 0.5 * (r0 + r1)
    ln = E.new_state(np.arange(0, R, 0.25), np.full(4 * R, yc))
    T = NMAX * SUB + 1
    H = np.zeros((T, nb), np.float32); LS = np.zeros((T, nb), np.float32)
    L2 = np.zeros((T, nb), np.float32); Q5 = np.zeros((T, nb), np.float32)
    TT = np.arange(T) / SUB
    H[0] = np.bincount((np.mod(st['x'], R) // 4).astype(int), minlength=nb) / n0
    L2[0] = H[0]; Q5[0] = 0.05 * H[0]
    cusps = []                          # t, x now, ln S, launch x
    mat = np.zeros(LSE.size - 1)        # material-time on the centre line per ln S bin (cycles x fraction of line)
    sg_prev = np.sign(ln['a'])
    i = 0
    for N in range(1, NMAX + 1):
        kick(st, kk[N - 1]); kick(ln, kk[N - 1])
        y = st['y'] - row0; yl = ln['y'] - row0
        for j in range(1, SUB + 1):
            i += 1; s = j / SUB
            x = st['x'] + s * Tau * y
            a = st['a'] + s * Tau * st['c']; b = st['b'] + s * Tau * st['d']
            L = lnS(a, b, st['c'], st['d'])
            k = (np.mod(x, R) // 4).astype(int)
            H[i] = np.bincount(k, minlength=nb) / n0
            LS[i] = np.bincount(k, weights=L, minlength=nb) / n0
            L2[i] = np.bincount(k[L <= np.log(2)], minlength=nb) / n0
            q5 = np.partition(L, int(0.05 * L.size))[int(0.05 * L.size)]
            Q5[i] = np.bincount(k[L <= q5], minlength=nb) / n0
            # centre line
            al = ln['a'] + s * Tau * ln['c']; bl = ln['b'] + s * Tau * ln['d']
            Ll = lnS(al, bl, ln['c'], ln['d'])
            mat += np.histogram(Ll, LSE)[0] / Ll.size / SUB
            sg = np.sign(al)
            fl = sg != sg_prev
            if fl.any():
                lab, nr = ndi.label(fl)
                # runs that wrap around the end are rare; treated as two runs
                idx = ndi.find_objects(lab)
                for sl in idx:
                    i0, i1 = sl[0].start, sl[0].stop - 1
                    L_, R_ = (i0 - 1) % fl.size, (i1 + 1) % fl.size
                    if sg_prev[L_] == sg_prev[i0] and sg_prev[R_] == sg_prev[i1]:      # birth of a pair
                        c_ = (i0 + i1) // 2
                        cusps.append((TT[i], np.mod(ln['x'][c_] + s * Tau * yl[c_], R), Ll[c_], c_ * 0.25))
            sg_prev = sg
        st['x'] = st['x'] + Tau * y; st['a'] = st['a'] + Tau * st['c']; st['b'] = st['b'] + Tau * st['d']
        ln['x'] = ln['x'] + Tau * yl; ln['a'] = ln['a'] + Tau * ln['c']; ln['b'] = ln['b'] + Tau * ln['d']
    # branches: connected streaks with amount >= 2 lasting >= 1 cycle
    lab, nlab = ndi.label(H >= 2.0, structure=np.ones((3, 3)))
    sl = ndi.find_objects(lab)
    br = []
    cu = np.array(cusps) if cusps else np.zeros((0, 4))
    # which branch (if any) each cusp falls in: its moment and strip, +-1 strip
    cl = np.zeros(len(cu), int)
    if len(cu):
        ti = np.clip(np.rint(cu[:, 0] * SUB).astype(int), 0, T - 1); xb = (cu[:, 1] // 4).astype(int) % nb
        for dxb in (0, -1, 1):
            l_ = lab[ti, (xb + dxb) % nb]; cl = np.where(cl == 0, l_, cl)
    keep_ids = []
    for kb in range(1, nlab + 1):
        s_ = sl[kb - 1]; m = lab[s_] == kb
        ii, jj = np.nonzero(m); ii = ii + s_[0].start; jj = jj + s_[1].start
        t0, t1 = TT[ii.min()], TT[ii.max()]
        if t1 - t0 < 1.0:
            continue
        keep_ids.append(kb)
        h = H[ii, jj]
        first = ii <= ii.min() + SUB // 2                      # its first half cycle
        lnS_birth = LS[ii[first], jj[first]].sum() / h[first].sum()
        lnS_life = LS[ii, jj].sum() / h.sum()
        low2 = L2[ii, jj].sum() / h.sum(); q5 = Q5[ii, jj].sum() / h.sum()
        x0 = jj[ii == ii.min()].mean() * 4 + 2
        mine = np.nonzero(cl == kb)[0]
        cS = cu[mine[np.argmin(cu[mine, 0])], 2] if mine.size else np.nan
        tc = cu[mine, 0].min() if mine.size else np.nan
        br.append((t0, t1, x0, float(h.max()), float(h.mean()), lnS_birth, lnS_life, low2, q5, cS,
                   float(t1 >= TT[-1] - 1e-9), tc, mine.size))
    in_branch = np.isin(cl, keep_ids) & (cl > 0)
    # whole-band shares at each moment: low-S share of all material vs of branch material
    inb = H >= 2.0
    allS2 = L2.sum(1) / H.sum(1); brS2 = (L2 * inb).sum(1) / np.maximum((H * inb).sum(1), 1e-12)
    out[band] = dict(br=np.array(br), cusps=cu, cusp_in_branch=in_branch, mat=mat, allS2=allS2, brS2=brS2,
                     brQ5=(Q5 * inb).sum(1) / np.maximum((H * inb).sum(1), 1e-12))
    print(mode, seed, band, 'branches', len(br), 'cusps', len(cusps), flush=True)
np.save(f'/home/claude/work/br/out/{mode}_{seed}.npy', out, allow_pickle=True)
