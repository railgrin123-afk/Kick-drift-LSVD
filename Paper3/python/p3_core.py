"""
p3_core -- the kick-drift map of kick_drift_stage3.m, its kicks, the stretch S, the
stable points of the repeated kick, island labelling, and the machinery of T5 (thick-band
amount maps, branches, the exact launched line).

Written from kick_drift_stage3.m (s2_kicks, randpot1d_getFFT, randpot1d_four,
bandfig_map_step, kd3_sigma, kd3_band_rows, kd3_thick_band, kd3_find_branches,
kd3_exact_line, kd3_clean). Pixel units, frame 1920 x 1920, x and y 0-based (x = 0 is the
first column; MATLAB column = x + 1).

  kick    y <- y + dp(x)          dp linearly interpolated, periodic in x
  drift   x <- x + Tau*(y - row0)
  M       rows (x, y); one cycle J = [[1 + Tau f', Tau], [f', 1]] (kick then drift)
  S       sigma_max(M) = (sqrt(t + 2) + sqrt(t - 2))/2, t = a^2 + b^2 + c^2 + d^2 (det M = 1)

Positions are never wrapped (as in the script); the motion repeats every 3840 px in y.
Long runs renormalise M (ln S = L + ln sigma_max of the scaled matrix), so a strong kick
cannot overflow; below 1e150 nothing is scaled and S is the script's formula exactly.
"""
import numpy as np
from scipy import ndimage

COLS = ROWS = 1920
ROW0 = ROWS / 2.0
TAU = 0.5
LC = 0.05
K0 = 0.025
KDEF = K0 * ROWS                       # 48 px
K_STD = 0.50                           # cosine mode
NJIT = len(range(6, ROWS, 12)) * len(range(6, COLS, 12))   # 25,600 dots: 2 x NJIT uniforms per cycle
PY = COLS / TAU                        # 3840 px: the period of the motion in y
LN20 = np.log(20.0)
CUTS = (1.5, 2.0, 3.0)                 # S3.LOW_CUTS


# ----------------------------------------------------------------------------- kicks
def cf_x(lc=LC):
    """randpot1d_getFFT(c_x): sqrt(|fft(ifftshift(c))|), c = exp(-x^2/lc^2) on linspace(-0.5, 0.5, cols)."""
    xg = np.linspace(-0.5, 0.5, COLS)
    c = np.exp(-(xg ** 2) / lc ** 2)
    return np.sqrt(np.abs(np.fft.fft(np.fft.ifftshift(c))))


def matlab_stream(seed):
    """MATLAB rng(seed, 'twister'): init_genrand(seed), except that seed 0 means 5489.
    random_sample() is MATLAB's rand (53-bit doubles from two 32-bit draws)."""
    return np.random.RandomState(5489 if seed == 0 else seed)


def randpot1d_four(cf, rs):
    """MATLAB randpot1d_four: random phases on the fixed amplitudes cf, Hermitian, unit std."""
    n = cf.size
    p = (2 * rs.random_sample(n // 2 - 1) - 1) * np.pi
    phase = np.zeros(n)
    phase[1:n // 2] = p
    phase[n // 2 + 1:] = -p[::-1]
    cff = cf * np.exp(1j * phase)
    cff[0] = 0
    u = np.real(np.sqrt(n) * np.fft.ifft(cff))
    s = u.std(ddof=1)
    return u / max(s, 1e-12)


def kicks(mode, seed, C, g=1.0, lc=LC, K=KDEF, M=None, stream=matlab_stream):
    """(C, COLS) kick profiles dp of cycles 1..C, s2_kicks order: rng(seed); quenched draws
    its frozen kick first; every cycle the kick (annealed) then 2 x NJIT dot-jitter draws.
    M: the first M annealed kicks repeated (M = 1 is the quenched run). g scales every kick."""
    if mode == 'cosine':
        x = np.arange(COLS)
        dc = (K_STD * COLS / (2 * np.pi * TAU)) * np.sin(2 * np.pi * x / COLS)
        return np.tile(g * dc, (C, 1))
    cf = cf_x(lc)
    rs = stream(seed)
    if mode == 'quenched':
        k = g * K * randpot1d_four(cf, rs)
        return np.tile(k, (C, 1))
    if mode == 'repeat':
        base = kicks('annealed', seed, M, g=g, lc=lc, K=K, stream=stream)
        return base[np.arange(C) % M]
    out = np.empty((C, COLS))
    for i in range(C):
        out[i] = g * K * randpot1d_four(cf, rs)
        rs.random_sample(2 * NJIT)
    return out


def a_rms(dp):
    """rms of Tau * f' (first differences, periodic)."""
    return np.sqrt(np.mean((TAU * (np.roll(dp, -1) - dp)) ** 2))


# ----------------------------------------------------------------------------- tracers
def grid(step, off=0.0, ymin=0.0, ymax=ROWS):
    """Tracers every step px over the frame, x fastest (kd3_tracers). Returns x, y, (ny, nx)."""
    xs = np.arange(0, COLS, step) + off
    ys = np.arange(ymin, ymax, step) + off
    X, Y = np.meshgrid(xs, ys)
    return X.ravel().astype(float), Y.ravel().astype(float), (ys.size, xs.size)


class State:
    """Positions and monodromy of a set of parcels; L = ln of the scale taken out of M."""

    def __init__(self, x, y):
        self.x = np.array(x, float).ravel()
        self.y = np.array(y, float).ravel()
        n = self.x.size
        self.a = np.ones(n); self.b = np.zeros(n); self.c = np.zeros(n); self.d = np.ones(n)
        self.L = np.zeros(n)

    def step(self, dp):
        """One cycle: the kick then the drift (bandfig_map_step), M updated with the step Jacobian."""
        n = dp.size
        x = self.x
        xf = np.floor(x)
        i0 = np.mod(xf.astype(np.int64), n)
        d0 = dp[i0]
        fp = dp[np.mod(i0 + 1, n)] - d0
        self.y += d0 + fp * (x - xf)
        self.c += fp * self.a
        self.d += fp * self.b
        self.a += TAU * self.c
        self.b += TAU * self.d
        self.x = x + TAU * (self.y - ROW0)

    def renorm(self, big=1e150):
        m = np.maximum(np.maximum(np.abs(self.a), np.abs(self.b)), np.maximum(np.abs(self.c), np.abs(self.d)))
        k = m > big
        if np.any(k):
            s = m[k]
            self.a[k] /= s; self.b[k] /= s; self.c[k] /= s; self.d[k] /= s
            self.L[k] += np.log(s)

    def lnS(self):
        return ln_sigma(self.a, self.b, self.c, self.d, self.L)


def sigma(a, b, c, d):
    """kd3_sigma: sigma_max of [a b; c d] with det 1."""
    t = a * a + b * b + c * c + d * d
    return (np.sqrt(t + 2) + np.sqrt(np.maximum(t - 2, 0))) / 2


def ln_sigma(a, b, c, d, L=None):
    """ln sigma_max; rows with L > 0 were scaled by exp(-L) (det = exp(-2L) < 1e-300 there,
    so sigma_max of the scaled matrix is sqrt(t) to double precision)."""
    t = a * a + b * b + c * c + d * d
    out = np.log((np.sqrt(t + 2) + np.sqrt(np.maximum(t - 2, 0))) / 2)
    if L is not None:
        k = L > 0
        if np.any(k):
            out[k] = L[k] + 0.5 * np.log(t[k])
    return out


def run_tracers(kk, x, y, rec=(), hist_upto=-1, pos=(), cuts=CUTS, renorm_every=20):
    """Step parcels (x, y) through the kicks kk (C x COLS). Returns dict:
      lnS[N]   ln S of every parcel at each cycle N in rec (float64)
      hist     ln S at cycles 0..hist_upto (float32, parcels x cycles), if hist_upto >= 0
      pos[N]   (x, y) at each cycle N in pos
      ple      share with S <= each cut at every cycle 0..C (len(cuts) x C+1)"""
    C = kk.shape[0]
    st = State(x, y)
    n = st.x.size
    rec = set(rec); pos = set(pos)
    lc = np.log(np.asarray(cuts, float))
    out = {'lnS': {}, 'pos': {}, 'ple': np.zeros((len(cuts), C + 1))}
    out['ple'][:, 0] = 1.0
    H = None
    if hist_upto >= 0:
        H = np.zeros((n, hist_upto + 1), np.float32)
    if 0 in rec: out['lnS'][0] = np.zeros(n)
    if 0 in pos: out['pos'][0] = (st.x.copy(), st.y.copy())
    for N in range(1, C + 1):
        st.step(kk[N - 1])
        if N % renorm_every == 0:
            st.renorm()
        l = st.lnS()
        out['ple'][:, N] = (l[None, :] <= lc[:, None]).mean(axis=1)
        if H is not None and N <= hist_upto: H[:, N] = l
        if N in rec: out['lnS'][N] = l
        if N in pos: out['pos'][N] = (st.x.copy(), st.y.copy())
    if H is not None: out['hist'] = H
    return out


# ----------------------------------------------------------------------------- stable points
def zero_crossings(dp):
    """Every cell i -> i+1 (with the wrap 1919 -> 0) where the piecewise-linear dp changes
    sign. Returns x* (0-based px), the slope f' = dp[i+1] - dp[i], and down (f' < 0)."""
    n = dp.size
    d1 = np.roll(dp, -1)
    pos0 = dp > 0
    cross = pos0 != (d1 > 0)
    i = np.nonzero(cross)[0]
    fp = d1[i] - dp[i]
    xs = i + dp[i] / (dp[i] - d1[i])
    xs = np.mod(xs, n)
    return xs, fp, fp < 0


def stable_points(dp):
    """Stable points of the repeated kick on y = row0: downhill crossings with -4 < Tau f' < 0.
    Returns (stable x*, their Tau f'), (unstable x*: uphill crossings and too-steep downhill)."""
    xs, fp, down = zero_crossings(dp)
    a = TAU * fp
    st = down & (a > -4) & (a < 0)
    return xs[st], a[st], xs[~st], a[~st], int(down.sum())


def rotation(a):
    """Rotation per cycle of the linearised motion around a stable point (trace 2 + a)."""
    return np.arccos((2 + a) / 2) / (2 * np.pi)


def pdist(x, y, xs, ys=ROW0):
    """Distance from (x, y) to (xs, ys), x periodic over COLS and y over PY = 3840."""
    dx = np.mod(x - xs + COLS / 2, COLS) - COLS / 2
    dy = np.mod(y - ys + PY / 2, PY) - PY / 2
    return np.hypot(dx, dy)


# ----------------------------------------------------------------------------- labelling
def label_periodic_x(mask):
    """8-connected regions of a (ny, nx) mask, joined across the x seam (x periodic).
    Returns labels (0 = none, 1..n) and n."""
    lab, n = ndimage.label(mask, structure=np.ones((3, 3), int))
    if n == 0:
        return lab, 0
    par = np.arange(n + 1)

    def find(i):
        while par[i] != i:
            par[i] = par[par[i]]
            i = par[i]
        return i
    ny, nx = mask.shape
    L, R = lab[:, 0], lab[:, -1]
    for r in range(ny):
        for dr in (-1, 0, 1):
            rr = r + dr
            if 0 <= rr < ny and R[r] > 0 and L[rr] > 0:
                a, b = find(R[r]), find(L[rr])
                if a != b: par[max(a, b)] = min(a, b)
    root = np.array([find(i) for i in range(n + 1)])
    u, inv = np.unique(root, return_inverse=True)
    newlab = inv.reshape(root.shape)            # root 0 -> 0
    return newlab[lab], u.size - 1


# ----------------------------------------------------------------------------- statistics
def se(v, axis=0):
    v = np.asarray(v, float)
    n = np.sum(np.isfinite(v), axis=axis)
    return np.nanstd(v, axis=axis, ddof=1) / np.sqrt(np.maximum(n, 1))


def spearman(u, v):
    from scipy.stats import spearmanr
    u = np.asarray(u, float); v = np.asarray(v, float)
    k = np.isfinite(u) & np.isfinite(v)
    if k.sum() < 3: return np.nan
    return float(spearmanr(u[k], v[k]).correlation)


# ----------------------------------------------------------------------------- bands (T1g, T5)
def band_rows(n=40, rows=ROWS):
    """kd3_band_rows: red, green, blue band edges a, b (rows, 0-based) and centre yc."""
    off = (2.5, -0.5, -3.5)
    u = rows / (n + 1)
    B = []
    for nm, o in zip(('red', 'green', 'blue'), off):
        a = (n + 1 - (n / 2 + o + 1)) * u
        b = (n + 1 - (n / 2 + o)) * u
        B.append(dict(name=nm, a=a, b=b, yc=0.5 * (a + b)))
    return B


def band_points(k, dx=0.5, dy=2.0):
    """kd3_thick_band: points every dx px along x and every dy px over rows ceil(a)..floor(b)."""
    B = band_rows()[k]
    rk = np.arange(np.ceil(B['a']), np.floor(B['b']) + 1e-9, dy)
    xs = np.arange(0, COLS, dx)
    X, Y = np.meshgrid(xs, rk)
    return X.ravel(), Y.ravel()


def thick_band(kk, k, w=4, nsub=20, dx=0.5, dy=2.0, keep_lnS=True):
    """Amount map of band k (kd3_thick_band): every cycle the kick, then nsub moments of the
    drift (moment j at t = N - 1 + j/nsub). H: moments x strips, amount = material per strip /
    material per strip at cycle 0. SL: sum of ln S per strip and moment (for the amount-
    weighted mean ln S); LOW: share of the band with S <= each cut at every moment."""
    C = kk.shape[0]
    x, y = band_points(k, dx, dy)
    n = x.size
    nb = COLS // w
    Tn = C * nsub + 1
    H = np.zeros((Tn, nb), np.float32)
    SL = np.zeros((Tn, nb), np.float32) if keep_lnS else None
    LOW = np.zeros((Tn, len(CUTS)))
    a = np.ones(n); b = np.zeros(n); c = np.zeros(n); d = np.ones(n)
    kb = np.minimum(np.floor(np.mod(x, COLS) / w).astype(int), nb - 1)
    H[0] = np.bincount(kb, minlength=nb) / (n / nb)
    LOW[0] = 1.0
    lcut = np.log(np.asarray(CUTS))
    i = 0
    for N in range(1, C + 1):
        dp = kk[N - 1]
        xf = np.floor(x); i0 = np.mod(xf.astype(np.int64), COLS)
        d0 = dp[i0]; fp = dp[np.mod(i0 + 1, COLS)] - d0
        y = y + d0 + fp * (x - xf)
        c = c + fp * a; d = d + fp * b
        ym = y - ROW0
        for j in range(1, nsub + 1):
            i += 1
            u = j / nsub
            xm = np.mod(x + u * TAU * ym, COLS)
            lS = np.log(sigma(a + u * TAU * c, b + u * TAU * d, c, d))
            kb = np.minimum(np.floor(xm / w).astype(int), nb - 1)
            H[i] = np.bincount(kb, minlength=nb) / (n / nb)
            if keep_lnS:
                SL[i] = np.bincount(kb, weights=lS, minlength=nb)
            LOW[i] = (lS[None, :] <= lcut[:, None]).mean(axis=1)
        x = x + TAU * ym; a = a + TAU * c; b = b + TAU * d
    return dict(H=H, SL=SL, LOW=LOW, n=n, nb=nb, w=w, nsub=nsub, C=C)


def find_branches(Hm, thr=2.0, minlife=1.0, nsub=20):
    """kd3_find_branches: 8-connected regions of amount >= thr in the (moment x strip) map,
    joined across the strip seam, lasting >= minlife cycles. Returns lab (0 = none, 1..n,
    numbered by first moment then strip as MATLAB's run order), t0, t1 (cycles)."""
    Bm = Hm >= thr
    lab, n = label_periodic_x(Bm)
    if n == 0:
        return np.zeros(Hm.shape, np.int32), np.zeros(0), np.zeros(0)
    T = Hm.shape[0]
    rows = np.repeat(np.arange(T)[:, None], Hm.shape[1], axis=1)
    k = lab > 0
    first = ndimage.minimum(rows[k], lab[k], index=np.arange(1, n + 1))
    last = ndimage.maximum(rows[k], lab[k], index=np.arange(1, n + 1))
    first = np.asarray(first, int); last = np.asarray(last, int)
    keep = (last / nsub - first / nsub) >= minlife
    # order: MATLAB numbers kept regions by the first run (moment, then strip) of each region
    cols = np.repeat(np.arange(Hm.shape[1])[None, :], T, axis=0)
    key = rows * Hm.shape[1] + cols
    firstkey = np.asarray(ndimage.minimum(key[k], lab[k], index=np.arange(1, n + 1)), int)
    ids = np.nonzero(keep)[0]
    ids = ids[np.argsort(firstkey[ids], kind='stable')]
    newid = np.zeros(n + 1, np.int32)
    newid[ids + 1] = np.arange(1, ids.size + 1)
    return newid[lab], first[ids] / nsub, last[ids] / nsub


# ----------------------------------------------------------------------------- exact launched line
def _runs_of(sg):
    m = sg.size
    st = np.nonzero(sg != np.roll(sg, 1))[0]
    if st.size == 0:
        return np.array([0]), np.array([m])
    ln = np.diff(np.append(st, st[0] + m))
    return st, ln


def clean(sg, lo, hi, minpx=1.0):
    """kd3_clean: flip sign islands whose x-extent is < minpx (one pass, >= 3 runs)."""
    out = sg.copy()
    st, ln = _runs_of(sg)
    nr = st.size
    if nr < 3:
        return out
    sh = st[0]
    idx = np.repeat(np.arange(nr), ln)
    hr = np.roll(hi, -sh); lr = np.roll(lo, -sh)
    ext = np.full(nr, -np.inf); np.maximum.at(ext, idx, hr)
    mn = np.full(nr, np.inf); np.minimum.at(mn, idx, lr)
    small = (ext - mn) < minpx
    if np.any(small):
        fl = np.roll(small[idx], sh)
        out[fl] = ~out[fl]
    return out


def exact_line(kk, yrow, Nmax, nsub=20, ev=5, minpx=1.0, maxp=8e6):
    """kd3_exact_line with opt.rec only: caustic records every ev moments (cleaned sign
    changes of a): t, x, ln S, r. Stops (break_at = N) once the pieces would exceed maxp."""
    n = COLS
    u = np.arange(n, dtype=float); L = np.ones(n); x = u.copy(); y = np.full(n, float(yrow))
    a = np.ones(n); b = np.zeros(n); c = np.zeros(n); d = np.ones(n)
    raw = np.full(Nmax + 1, np.nan); raw[0] = 0
    rec = []
    break_at = np.nan
    for N in range(1, Nmax + 1):
        dp = kk[N - 1]
        xR = x + a * L; lo = np.minimum(x, xR); hi = np.maximum(x, xR)
        k0 = np.floor(lo) + 1; k1 = np.ceil(hi) - 1
        ncut = np.maximum(k1 - k0 + 1, 0).astype(np.int64)
        npc = x.size
        tot = int(ncut.sum()) + npc
        if tot > maxp:
            break_at = N
            break
        reps = ncut + 1
        pid = np.repeat(np.arange(npc), reps)
        cs = np.cumsum(reps)
        j = np.arange(tot) - np.repeat(cs - reps, reps)
        asc = a[pid] >= 0
        kint = k1[pid] - j + 1
        kint[asc] = k0[pid[asc]] + j[asc] - 1
        j0 = j == 0
        xl = kint.astype(float); xl[j0] = x[pid[j0]]
        ap = a[pid].copy(); ap[ap == 0] = 1
        s_l = (xl - x[pid]) / ap; s_l[j0] = 0
        last = j == reps[pid] - 1
        s_r = np.append(s_l[1:], 0.0); s_r[last] = L[pid[last]]
        u_n = u[pid] + s_l; L_n = s_r - s_l
        y_n = y[pid] + c[pid] * s_l
        a_n = a[pid]; b_n = b[pid]; c_n = c[pid]; d_n = d[pid]
        xm = xl + 0.5 * a_n * L_n
        cel = np.floor(xm); i0 = np.mod(cel.astype(np.int64), n)
        fp = dp[np.mod(i0 + 1, n)] - dp[i0]
        y_n = y_n + dp[i0] + fp * (xl - cel)
        keep = L_n > 0
        u_n, L_n, xl, y_n = u_n[keep], L_n[keep], xl[keep], y_n[keep]
        a_n, b_n, c_n, d_n, fp = a_n[keep], b_n[keep], c_n[keep], d_n[keep], fp[keep]
        cK = fp * a_n + c_n; dK = fp * b_n + d_n; v = y_n - ROW0
        for s in range(ev, nsub + 1, ev):
            uu = s / nsub; t = N - 1 + uu
            aa = a_n + uu * TAU * cK
            x0 = xl + uu * TAU * v; x1 = x0 + aa * L_n
            sg = aa > 0
            cl = clean(sg, np.minimum(x0, x1), np.maximum(x0, x1), minpx)
            bnd = np.nonzero(cl != np.roll(cl, -1))[0]
            if bnd.size:
                bb = b_n[bnd] + uu * TAU * dK[bnd]
                S = sigma(aa[bnd], bb, cK[bnd], dK[bnd])
                r = 0.5 * np.log(aa[bnd] ** 2 + cK[bnd] ** 2 + 1e-300)
                rec.append(np.column_stack([np.full(bnd.size, t), np.mod(x1[bnd], COLS), np.log(S), r]))
        x = xl + TAU * v; y = y_n
        a = (1 + TAU * fp) * a_n + TAU * c_n; c = cK
        b = (1 + TAU * fp) * b_n + TAU * d_n; d = dK
        u = u_n; L = L_n
        raw[N] = np.count_nonzero(a * np.roll(a, -1) < 0)
    rec = np.vstack(rec) if rec else np.zeros((0, 4))
    return dict(rec=rec, raw=raw, break_at=break_at)
