"""
bands -- the coloured bands followed through the run.

For every band (red, green, blue; optionally two extra) one pass gives:
  * band material: points every DX px along the band and DY px across it, each
    with its monodromy M (kick, then drift, as in bands_branches_cusps.py);
  * amount maps H[w] at strip widths w (2, 4, 8 px): material per strip divided by
    the material per strip at cycle 0, at NSUB moments per cycle (mean over x is
    exactly 1); per-strip sums of ln S and of r (LS[w], LR[w], same normalisation,
    so LS/H is the mean ln S of the material in a strip);
  * the share of the band's material with S <= 1.5, 2, 3 at every moment;
  * the centre line (LINE_DENS points per px) with M, the kick slope every point
    met at every kick, its current length, and its cusps.

Cusp: during a drift, a run of consecutive centre-line points whose a(u) changes
sign between two moments while the points just outside the run keep the old sign,
which is the run's old sign too: two new caustics are born. The run's middle point
is recorded at the exact moment its own a reaches 0 (a(u) = a + u*Tau*c is linear
in u during the drift), so e^r = |c| there. Runs that wrap around the end of the
closed line are joined into one run.
"""
import numpy as np
from scipy import ndimage as ndi
from . import engine as E

R = 1920
LOW_C = (1.5, 2.0, 3.0)
# columns of the cusp table
CU = {k: i for i, k in enumerate(('band', 't', 'x', 'y', 'idx', 'launch_x', 'lnS', 'r', 'theta',
                                  'i_detect', 'a_detect_rel', 'c'))}
# columns of the branch table
BR = {k: i for i, k in enumerate(('band', 't0', 't1', 'x0', 'peak', 'mean', 'h_birth', 'lnS_birth',
                                  'lnS_life', 'r_birth', 'r_life', 'censored', 'id'))}


def band_defs(cfg):
    """the bands: name, the y of every material row (0-based), centre-line y.
    red / green / blue as in bands_branches_cusps.py: rows from ceil to floor of
    the band edges of the 41-unit picture (820-866, 960-1006, 1101-1147), centre
    line at the middle of the edges (842.9, 983.4, 1123.9)."""
    u = R / 41.0
    row_of = lambda yd: (41 - yd) * u
    out = []
    for nm, a, b in (('red', row_of(23.5), row_of(22.5)), ('green', row_of(20.5), row_of(19.5)),
                     ('blue', row_of(17.5), row_of(16.5))):
        out.append(dict(name=nm, rows=np.arange(np.ceil(a), np.floor(b) + 1, cfg.dy), yc=0.5 * (a + b)))
    if cfg.extra_bands:
        for nm, a, b in (('extra_890_936', 890.0, 936.0), ('extra_1030_1076', 1030.0, 1076.0)):
            out.append(dict(name=nm, rows=np.arange(a, b + 1, cfg.dy), yc=0.5 * (a + b)))
    return out


def flip_runs(fl):
    """runs of consecutive True in a closed (circular) boolean array, as (start, length)"""
    n = fl.size
    if not fl.any():
        return []
    if fl.all():
        return [(0, n)]
    d = np.diff(np.r_[0, fl.astype(np.int8), 0])
    st = np.nonzero(d == 1)[0]
    en = np.nonzero(d == -1)[0]
    runs = [(int(s), int(e - s)) for s, e in zip(st, en)]
    if fl[0] and fl[-1] and len(runs) > 1:
        s_last, l_last = runs[-1]
        runs = [(s_last, l_last + runs[0][1])] + runs[1:-1]
    return runs


def run_bands(kicks, prm, cfg, cycles):
    Tau, row0 = prm.Tau, prm.row0
    NS = cfg.nsub
    T = cycles * NS + 1
    widths = tuple(int(w) for w in cfg.strip_widths)
    bands = band_defs(cfg)
    nbd = len(bands)
    nl = R * cfg.line_dens
    H = {w: np.zeros((nbd, T, R // w), np.float32) for w in widths}
    LS = {w: np.zeros((nbd, T, R // w), np.float32) for w in widths}
    LR = {w: np.zeros((nbd, T, R // w), np.float32) for w in widths}
    low = np.zeros((nbd, T, len(LOW_C)))
    n_mat = np.zeros(nbd)
    F = np.zeros((nbd, cycles, nl), np.float32)           # kick slope met by every centre-line point
    line_len = np.zeros((nbd, cycles + 1))
    caus_sampled = np.zeros((nbd, cycles + 1))
    cusps, cusp_f = [], []
    deltas = tuple(cfg.deltas)
    follow = []                                          # per cusp: [sub-step index, x] for each delta
    lnc = np.log(np.array(LOW_C))
    for k, bd in enumerate(bands):
        X, Y = np.meshgrid(np.arange(0, R, cfg.dx), bd['rows'])
        st = E.new_state(X.ravel(), Y.ravel())
        n_mat[k] = st['x'].size
        n0 = {w: st['x'].size / (R // w) for w in widths}
        ln = E.new_state(np.arange(nl) / cfg.line_dens, np.full(nl, bd['yc']))
        xm0 = np.mod(st['x'], R)
        for w in widths:
            H[w][k, 0] = np.bincount(np.minimum((xm0 // w).astype(np.int64), R // w - 1), minlength=R // w) / n0[w]
        low[k, 0] = 1.0
        line_len[k, 0] = R
        sg_prev = np.sign(ln['a'])
        req = {}                                         # sub-step -> [(cusp row, delta index, point)]
        i = 0
        for N in range(1, cycles + 1):
            dp = kicks[N - 1]
            E.kick(st, dp)
            F[k, N - 1] = E.kick(ln, dp)
            ym = st['y'] - row0
            yl = ln['y'] - row0
            for j in range(1, NS + 1):
                i += 1
                s = j / NS
                x = np.mod(st['x'] + s * Tau * ym, R)
                a = st['a'] + s * Tau * st['c']
                b = st['b'] + s * Tau * st['d']
                lS = np.log(E.sigma_max(a, b, st['c'], st['d']))
                r = E.rarefaction(a, st['c'])
                for w in widths:
                    kb = np.minimum((x // w).astype(np.int64), R // w - 1)
                    H[w][k, i] = np.bincount(kb, minlength=R // w) / n0[w]
                    LS[w][k, i] = np.bincount(kb, weights=lS, minlength=R // w) / n0[w]
                    LR[w][k, i] = np.bincount(kb, weights=r, minlength=R // w) / n0[w]
                low[k, i] = (lS[:, None] <= lnc[None, :]).mean(0)
                # ---- centre line: births of caustic pairs between moments i-1 and i
                al = ln['a'] + s * Tau * ln['c']
                sg = np.sign(al)
                fl = sg != sg_prev
                for s0, L in flip_runs(fl):
                    if L >= nl:
                        continue
                    i0 = s0
                    i1 = (s0 + L - 1) % nl
                    left = (s0 - 1) % nl
                    right = (s0 + L) % nl
                    if not (sg_prev[left] == sg_prev[i0] and sg_prev[right] == sg_prev[i1]):
                        continue
                    mid = (s0 + (L - 1) // 2) % nl
                    cm = ln['c'][mid]
                    u = -ln['a'][mid] / (Tau * cm) if cm != 0 else s
                    u = min(max(u, s - 1.0 / NS), s)               # the moment its own a reaches 0
                    a_ = ln['a'][mid] + u * Tau * cm
                    b_ = ln['b'][mid] + u * Tau * ln['d'][mid]
                    dm = ln['d'][mid]
                    t = N - 1 + u
                    row = np.zeros(len(CU))
                    row[[CU['band'], CU['t'], CU['x'], CU['y'], CU['idx'], CU['launch_x']]] = \
                        [k, t, np.mod(ln['x'][mid] + u * Tau * yl[mid], R), ln['y'][mid], mid, mid / cfg.line_dens]
                    row[CU['lnS']] = np.log(E.sigma_max(a_, b_, cm, dm))
                    row[CU['r']] = E.rarefaction(a_, cm)
                    row[CU['theta']] = E.lean_deg(a_, b_, cm, dm)
                    row[CU['i_detect']] = i
                    row[CU['a_detect_rel']] = abs(al[mid]) / max(abs(cm), 1e-300)
                    row[CU['c']] = cm
                    cid = len(cusps)
                    cusps.append(row)
                    fh = np.full(cycles, np.nan)
                    fh[:N] = F[k, :N, mid]
                    cusp_f.append(fh)
                    fo = np.full(2 * len(deltas), np.nan)
                    for di, dl in enumerate(deltas):
                        it = int(round((t + dl) * NS))
                        if i < it <= T - 1:
                            req.setdefault(it, []).append((cid, di, mid))
                    follow.append(fo)
                sg_prev = sg
                for cid, di, mid in req.pop(i, []):
                    follow[cid][2 * di] = i
                    follow[cid][2 * di + 1] = np.mod(ln['x'][mid] + s * Tau * yl[mid], R)
            E.drift(st, Tau, row0)
            E.drift(ln, Tau, row0)
            line_len[k, N] = (R / nl) * np.sum(np.sqrt(ln['a'] ** 2 + ln['c'] ** 2))
            sa = ln['a'] > 0
            caus_sampled[k, N] = np.count_nonzero(sa != np.roll(sa, -1))
    cu = np.array(cusps) if cusps else np.zeros((0, len(CU)))
    return dict(names=np.array([b['name'] for b in bands]), yc=np.array([b['yc'] for b in bands]),
                n_mat=n_mat, cycles=cycles, nsub=NS, widths=np.array(widths), H=H, LS=LS, LR=LR, low=low,
                F=F, line_len=line_len, caus_sampled=caus_sampled, cusps=cu,
                cusp_f=np.array(cusp_f) if cusp_f else np.zeros((0, cycles)),
                follow=np.array(follow) if follow else np.zeros((0, 2 * len(deltas))))


def fold_brightness(bp, w, di, cycles):
    """amount of each cusp's fold di-th delta after the cusp: the largest amount
    within +-1 strip (width w) of the cusp point's x at that moment. NaN when that
    moment is past `cycles` or past the end of the pass."""
    cu, fo = bp['cusps'], bp['follow']
    out = np.full(cu.shape[0], np.nan)
    if cu.shape[0] == 0:
        return out
    it = fo[:, 2 * di]
    x = fo[:, 2 * di + 1]
    ok = np.isfinite(it) & (it <= cycles * bp['nsub'])
    if not ok.any():
        return out
    nb = R // w
    k = cu[ok, CU['band']].astype(int)
    ii = it[ok].astype(int)
    j = np.floor(x[ok] / w).astype(int) % nb
    Hw = bp['H'][w]
    out[ok] = np.max(np.stack([Hw[k, ii, (j + dj) % nb] for dj in (-1, 0, 1)], 1), 1)
    return out


def _periodic_label(B):
    """8-connected regions of B, joined across x = 0 (x periodic)"""
    T, nb = B.shape
    lab, n = ndi.label(B, structure=np.ones((3, 3)))
    if n == 0:
        return lab, 0
    par = np.arange(n + 1)

    def root(q):
        while par[q] != q:
            par[q] = par[par[q]]
            q = par[q]
        return q
    for t in np.nonzero(lab[:, -1])[0]:
        for t2 in (t - 1, t, t + 1):
            if 0 <= t2 < T and lab[t2, 0]:
                r1, r2 = root(lab[t, -1]), root(lab[t2, 0])
                if r1 != r2:
                    par[max(r1, r2)] = min(r1, r2)
    roots = np.array([root(q) for q in range(n + 1)])
    return roots[lab], n


def find_branches(Hm, LSm, LRm, thr, minlife, nsub, w):
    """Branches of one amount map Hm[time, strip]: connected regions (8-connectivity,
    x periodic) with amount >= thr lasting at least minlife cycles. Returns the table
    (columns BR without 'band'; 'id' = label in the returned map) and the label map
    of the kept branches. 'At birth' = the first half cycle of the branch;
    material-weighted means of ln S and r from the LS / LR sums."""
    T, nb = Hm.shape
    lab, n = _periodic_label(Hm >= thr)
    keep = np.zeros(int(lab.max()) + 1 if n else 1, np.int64)
    rows = []
    if n:
        objs = ndi.find_objects(lab)
        for q, sl in enumerate(objs, 1):
            if sl is None:
                continue
            m = lab[sl] == q
            ii, jj = np.nonzero(m)
            ii = ii + sl[0].start
            jj = jj + sl[1].start
            t0, t1 = ii.min() / nsub, ii.max() / nsub
            if t1 - t0 < minlife:
                continue
            h = Hm[ii, jj].astype(float)
            first = ii <= ii.min() + nsub // 2
            ang = 2 * np.pi * (jj[ii == ii.min()] + 0.5) * w / R
            x0 = np.mod(np.arctan2(np.sin(ang).mean(), np.cos(ang).mean()) * R / (2 * np.pi), R)
            hs, hf = h.sum(), h[first].sum()
            rows.append([np.nan, t0, t1, x0, h.max(), h.mean(), h[first].mean(),
                         LSm[ii[first], jj[first]].sum() / hf, LSm[ii, jj].sum() / hs,
                         LRm[ii[first], jj[first]].sum() / hf, LRm[ii, jj].sum() / hs,
                         float(ii.max() == T - 1), 0.0])
            keep[q] = len(rows)
            rows[-1][BR['id']] = len(rows)
    tab = np.array(rows) if rows else np.zeros((0, len(BR)))
    return tab, keep[lab]


def cusp_branch(cu, lab, nsub, w):
    """the branch (label, 0 = none) each cusp falls in: its moment and strip, or a
    neighbouring strip (+-1)"""
    T, nb = lab.shape
    out = np.zeros(cu.shape[0], np.int64)
    if cu.shape[0] == 0:
        return out
    ti = np.clip(np.rint(cu[:, CU['t']] * nsub).astype(int), 0, T - 1)
    xb = np.floor(cu[:, CU['x']] / w).astype(int) % nb
    for dx in (0, -1, 1):
        l_ = lab[ti, (xb + dx) % nb]
        out = np.where(out == 0, l_, out)
    return out


def tkey(thr):
    """file-safe key of a threshold: 1.5 -> 'thr15', 2 -> 'thr20'"""
    return 'thr%02d' % int(round(10 * float(thr)))


def cached_branch_tables(sim, cfg, cycles, widths=None):
    """branch_tables for this simulation, computed once per (cycles, widths) and
    shared by every analysis of the same (mode, seed)"""
    widths = tuple(int(w) for w in (widths if widths is not None else cfg.strip_widths))
    cache = sim.setdefault('_bt', {})
    key = (int(cycles), widths)
    if key not in cache:
        cache[key] = branch_tables(sim['bands'], cycles, cfg.thresholds, widths, cfg.minlife)
    return cache[key]


def branch_tables(bp, cycles, thresholds, widths, minlife):
    """Branches and cusp membership for every (thr, w), on the maps cut at `cycles`.
    Returns {(thr, w): dict(br=table over all bands (col 'band' set), became=bool per
    cusp of the first `cycles`, branch=branch id per cusp), 'cusp_sel': which rows of
    bp['cusps'] belong to the first `cycles`}"""
    NS = bp['nsub']
    T = cycles * NS + 1
    cu_all = bp['cusps']
    sel = cu_all[:, CU['t']] <= cycles if cu_all.shape[0] else np.zeros(0, bool)
    cu = cu_all[sel]
    out = {'cusp_sel': sel}
    nbd = len(bp['names'])
    for w in widths:
        for thr in thresholds:
            tabs = []
            became = np.zeros(cu.shape[0], bool)
            bid = np.zeros(cu.shape[0], np.int64)
            for k in range(nbd):
                tab, lab = find_branches(bp['H'][w][k, :T], bp['LS'][w][k, :T], bp['LR'][w][k, :T],
                                         thr, minlife, NS, w)
                if tab.shape[0]:
                    tab[:, BR['band']] = k
                    tabs.append(tab)
                mk = cu[:, CU['band']] == k if cu.shape[0] else np.zeros(0, bool)
                if mk.any():
                    cb = cusp_branch(cu[mk], lab, NS, w)
                    bid[mk] = cb
                    became[mk] = cb > 0
            out[(float(thr), int(w))] = dict(br=np.vstack(tabs) if tabs else np.zeros((0, len(BR))),
                                            became=became, branch=bid)
    return out
