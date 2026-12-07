"""
bands -- the coloured bands followed through the run.

  run_bands          band material: points every DX px along the band and DY px across it,
                     each with its monodromy M (kick, then drift). Amount maps H[w] at strip
                     widths w (2, 4, 8 px): material per strip / material per strip at cycle 0,
                     at NSUB moments per cycle (mean over x is exactly 1); per-strip sums of
                     ln S and r (LS[w], LR[w], same normalisation); the share of the band's
                     material with S <= 1.5, 2, 3 at every moment.
  run_centre_lines   the SAMPLED centre line (LINE_DENS points per launch px): the kick slope
                     every point met at every kick (F) and the line length. With
                     --legacy-cusps also the old sampled cusp finder; no analysis uses it
                     (it misses most folds late: see exact_line.py).
  thickness_maps     single launched lines and thin bands (Fix 2): BAND_ROWS rows 1 px apart,
                     centred on the band's centre row, launched as lines and binned into amount
                     maps at 20 moments per cycle. 1 row = the single launched line, at
                     SINGLE_DENS points per px (drafts/sim3.py, block "single launched lines").
  find_branches      connected regions of an amount map (unchanged).
  labels, in_branch  ported from drafts/common.py (nsub and minlife as arguments).
  amount_at          the amount next to a caustic: the largest amount in its strip or a
                     neighbouring strip at its moment.
"""
import numpy as np
from scipy import ndimage as ndi
from . import engine as E

R = 1920
LOW_C = (1.5, 2.0, 3.0)
# columns of the legacy (sampled) cusp table
CU = {k: i for i, k in enumerate(('band', 't', 'x', 'y', 'idx', 'launch_x', 'lnS', 'r', 'theta',
                                  'i_detect', 'a_detect_rel', 'c'))}
# columns of the branch table
BR = {k: i for i, k in enumerate(('band', 't0', 't1', 'x0', 'peak', 'mean', 'h_birth', 'lnS_birth',
                                  'lnS_life', 'r_birth', 'r_life', 'censored', 'id'))}


def band_edges(extra=False):
    """(name, lower y, upper y) of every band. red / green / blue as in
    bands_branches_cusps.py: the band edges of the 41-unit picture."""
    u = R / 41.0
    row_of = lambda yd: (41 - yd) * u
    out = [('red', row_of(23.5), row_of(22.5)), ('green', row_of(20.5), row_of(19.5)),
           ('blue', row_of(17.5), row_of(16.5))]
    if extra:
        out += [('extra_890_936', 890.0, 936.0), ('extra_1030_1076', 1030.0, 1076.0)]
    return out


def band_defs(cfg):
    """the bands: name, the y of every material row (0-based), centre-line y.
    Rows from ceil to floor of the edges (820-866, 960-1006, 1101-1147) every DY px;
    centre line at the middle of the edges (842.93, 983.41, 1123.90)."""
    out = []
    for nm, a, b in band_edges(cfg.extra_bands):
        if nm.startswith('extra'):
            rows = np.arange(a, b + 1, cfg.dy)
        else:
            rows = np.arange(np.ceil(a), np.floor(b) + 1, cfg.dy)
        out.append(dict(name=nm, rows=rows, yc=0.5 * (a + b)))
    return out


def rows_series(cfg):
    """the band thicknesses (rows) of the thickness maps: always 1 (the single line), plus BAND_ROWS"""
    return sorted(set([1] + [int(n) for n in cfg.band_rows]))


def row_density(cfg, n):
    """points per px per row: SINGLE_DENS for the single line; for n rows
    max(ROWS_DENS_MIN, ceil(SINGLE_DENS / n)), so a thin band has about as many points per px
    as the single line and the 47-row band 4 per px per row (as drafts/p8_blur.py)"""
    if n == 1:
        return int(cfg.single_dens)
    return max(int(cfg.rows_dens_min), int(np.ceil(cfg.single_dens / float(n))))


def run_bands(kicks, prm, cfg, cycles):
    Tau, row0 = prm.Tau, prm.row0
    NS = cfg.nsub
    T = cycles * NS + 1
    widths = tuple(int(w) for w in cfg.strip_widths)
    bands = band_defs(cfg)
    nbd = len(bands)
    H = {w: np.zeros((nbd, T, R // w), np.float32) for w in widths}
    LS = {w: np.zeros((nbd, T, R // w), np.float32) for w in widths}
    LR = {w: np.zeros((nbd, T, R // w), np.float32) for w in widths}
    low = np.zeros((nbd, T, len(LOW_C)))
    n_mat = np.zeros(nbd)
    lnc = np.log(np.array(LOW_C))
    for k, bd in enumerate(bands):
        X, Y = np.meshgrid(np.arange(0, R, cfg.dx), bd['rows'])
        st = E.new_state(X.ravel(), Y.ravel())
        n_mat[k] = st['x'].size
        n0 = {w: st['x'].size / (R // w) for w in widths}
        xm0 = np.mod(st['x'], R)
        for w in widths:
            H[w][k, 0] = np.bincount(np.minimum((xm0 // w).astype(np.int64), R // w - 1), minlength=R // w) / n0[w]
        low[k, 0] = 1.0
        i = 0
        for N in range(1, cycles + 1):
            E.kick(st, kicks[N - 1])
            ym = st['y'] - row0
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
            E.drift(st, Tau, row0)
    return dict(names=np.array([b['name'] for b in bands]), yc=np.array([b['yc'] for b in bands]),
                n_mat=n_mat, cycles=cycles, nsub=NS, widths=np.array(widths), H=H, LS=LS, LR=LR, low=low)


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


def run_centre_lines(kicks, prm, cfg, cycles, legacy=False):
    """The sampled centre line of every band (LINE_DENS points per launch px).
    F[band, kick, point]: the kick slope the point met; line_len: current length;
    caus_sampled: sign changes of a between neighbouring points (undercounts late).
    legacy=True adds the old sampled cusp finder (legacy_cusps, columns CU)."""
    Tau, row0 = prm.Tau, prm.row0
    NS = cfg.nsub
    bands = band_defs(cfg)
    nbd = len(bands)
    nl = R * cfg.line_dens
    F = np.zeros((nbd, cycles, nl), np.float32)
    line_len = np.zeros((nbd, cycles + 1))
    caus_sampled = np.zeros((nbd, cycles + 1))
    cusps = []
    for k, bd in enumerate(bands):
        ln = E.new_state(np.arange(nl) / cfg.line_dens, np.full(nl, bd['yc']))
        line_len[k, 0] = R
        sg_prev = np.sign(ln['a'])
        i = 0
        for N in range(1, cycles + 1):
            F[k, N - 1] = E.kick(ln, kicks[N - 1])
            if legacy:
                yl = ln['y'] - row0
                for j in range(1, NS + 1):
                    i += 1
                    s = j / NS
                    al = ln['a'] + s * Tau * ln['c']
                    sg = np.sign(al)
                    fl = sg != sg_prev
                    for s0, L in flip_runs(fl):
                        if L >= nl:
                            continue
                        i1 = (s0 + L - 1) % nl
                        left = (s0 - 1) % nl
                        right = (s0 + L) % nl
                        if not (sg_prev[left] == sg_prev[s0] and sg_prev[right] == sg_prev[i1]):
                            continue
                        mid = (s0 + (L - 1) // 2) % nl
                        cm = ln['c'][mid]
                        u = -ln['a'][mid] / (Tau * cm) if cm != 0 else s
                        u = min(max(u, s - 1.0 / NS), s)
                        a_ = ln['a'][mid] + u * Tau * cm
                        b_ = ln['b'][mid] + u * Tau * ln['d'][mid]
                        dm = ln['d'][mid]
                        row = np.zeros(len(CU))
                        row[[CU['band'], CU['t'], CU['x'], CU['y'], CU['idx'], CU['launch_x']]] = \
                            [k, N - 1 + u, np.mod(ln['x'][mid] + u * Tau * yl[mid], R), ln['y'][mid], mid,
                             mid / cfg.line_dens]
                        row[CU['lnS']] = np.log(E.sigma_max(a_, b_, cm, dm))
                        row[CU['r']] = E.rarefaction(a_, cm)
                        row[CU['theta']] = E.lean_deg(a_, b_, cm, dm)
                        row[CU['i_detect']] = i
                        row[CU['a_detect_rel']] = abs(al[mid]) / max(abs(cm), 1e-300)
                        row[CU['c']] = cm
                        cusps.append(row)
                    sg_prev = sg
            E.drift(ln, Tau, row0)
            line_len[k, N] = (R / nl) * np.sum(np.sqrt(ln['a'] ** 2 + ln['c'] ** 2))
            sa = ln['a'] > 0
            caus_sampled[k, N] = np.count_nonzero(sa != np.roll(sa, -1))
    return dict(names=np.array([b['name'] for b in bands]), yc=np.array([b['yc'] for b in bands]),
                cycles=cycles, nsub=NS, line_dens=cfg.line_dens, F=F, line_len=line_len,
                caus_sampled=caus_sampled,
                legacy_cusps=np.array(cusps) if cusps else np.zeros((0, len(CU))))


def thickness_maps(kicks, prm, cfg, cycles):
    """Amount maps of single launched lines and thin bands, {rows: {w: [band, T, R//w]}}.
    n rows y = yc + (k - (n-1)/2), k = 0..n-1 (1 px apart, centred on the centre line yc),
    row_density(n) points per px per row. Amount = points per strip / (points per px * w),
    so an even spread is 1. Same arithmetic as drafts/sim3.py (which is the n = 1 case)."""
    Tau, row0 = prm.Tau, prm.row0
    NS = cfg.nsub
    widths = tuple(int(w) for w in cfg.strip_widths)
    bands = band_defs(cfg)
    T = cycles * NS + 1
    out = {}
    for n in rows_series(cfg):
        out[n] = {w: np.zeros((len(bands), T, R // w), np.float32) for w in widths}
        dens = row_density(cfg, n)
        off = np.arange(n) - (n - 1) / 2.0
        nper = n * dens
        for k, bd in enumerate(bands):
            x = np.tile(np.arange(R * dens) / dens, n)
            y = np.repeat(float(bd['yc']) + off, R * dens)
            for w in widths:
                out[n][w][k, 0] = 1.0
            i = 0
            for N in range(1, cycles + 1):
                dp = kicks[N - 1]
                i0 = np.mod(np.floor(x).astype(np.int64), R)
                y = y + dp[i0] + (dp[np.mod(i0 + 1, R)] - dp[i0]) * (x - np.floor(x))
                v = y - row0
                for s in range(1, NS + 1):
                    i += 1
                    xs = np.mod(x + (s / NS) * Tau * v, R)
                    for w in widths:
                        out[n][w][k, i] = np.bincount((xs // w).astype(np.int64) % (R // w),
                                                      minlength=R // w) / (nper * w)
                x = np.mod(x + Tau * v, R)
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


def tkey(thr):
    """file-safe key of a threshold: 1.5 -> 'thr15', 2 -> 'thr20'"""
    return 'thr%02d' % int(round(10 * float(thr)))


# ---------------------------------------------------- ported from drafts/common.py
def labels(Hm, thr, w, LS=None, LR=None, minlife=1.0, nsub=20):
    """branch table and label map of one amount map (zeros for LS / LR when not given)"""
    z = np.zeros_like(Hm)
    tab, lab = find_branches(Hm, z if LS is None else LS, z if LR is None else LR, thr, minlife, nsub, w)
    return tab, lab


def in_branch(lab, t, x, w, nsub=20):
    """a caustic at (t, x) is inside a branch if its moment and strip, or a neighbouring
    strip, is inside a kept branch of the label map"""
    T, nb = lab.shape
    ti = np.clip(np.rint(t * nsub).astype(int), 0, T - 1); xb = np.floor(x / w).astype(int) % nb
    hit = np.zeros(t.size, bool)
    for dx in (0, -1, 1): hit |= lab[ti, (xb + dx) % nb] > 0
    return hit


# ---------------------------------------------------- new
def amount_at(Hm, t, x, w, nsub=20):
    """amount next to a caustic at (t, x): the largest amount in its strip or a neighbouring
    strip at its moment (the strip index and moment as in in_branch)"""
    T, nb = Hm.shape
    if np.size(t) == 0:
        return np.zeros(0, np.float32)
    ti = np.clip(np.rint(t * nsub).astype(int), 0, T - 1); xb = np.floor(x / w).astype(int) % nb
    return np.max(np.stack([Hm[ti, (xb + dx) % nb] for dx in (-1, 0, 1)], 1), 1)
