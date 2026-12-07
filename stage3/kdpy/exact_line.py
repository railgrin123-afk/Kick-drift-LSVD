"""
exact_line -- the exact piecewise-straight launched line (Fix 1).

The kick is the piecewise-linear interpolant of dp, so one step is affine inside every
unit cell of x and the line stays piecewise straight: every kick, each piece is cut
where its image crosses an integer x. On a piece, a = dx/dx0 is constant, so the
caustics (fold edges) are exactly the sign changes of a between consecutive pieces.
Sign islands narrower than MINPX px in x are artefacts of the interpolated force and
are merged into their surroundings ('cleaned'); 'raw' counts every sign change.

Ported from the reviewer's drafts/cusps_clean.py:
  runs_of, clean, exact_caustics_track   unchanged
  exact_cusps                            two changes, marked '# changed':
      (1) each birth also records 'dist', its distance to the nearest caustic of the
          previous moment, and isolation is applied as dist >= iso, so one pass at
          iso = 0 serves every isolation;
      (2) that distance is circular per candidate. The draft took the smaller of the
          two raw distances before wrapping, which is wrong for a birth near x = 0 or
          x = R whose nearest caustic is across the seam.
New: track (the settings wrapper), births_by_isolation, nearest_caustic.
"""
import numpy as np

REC_COLS = ('t', 'x', 'lnS', 'r')
CUSP_COLS = ('t', 'x', 'launch_x', 'lnS', 'r', 'f_last', 'f_prev', 'f_prev2', 'dist')


def runs_of(sg):
    """runs of equal value in a circular boolean array: (starts, lengths)"""
    m = sg.size
    ch = np.nonzero(sg != np.roll(sg, 1))[0]          # index where a new run starts
    if ch.size == 0:
        return np.array([0]), np.array([m])
    st = ch; ln = np.diff(np.r_[st, st[0] + m])
    return st, ln


def clean(sg, lo, hi, minpx):
    """flip islands (runs) whose x-extent is < minpx to the surrounding sign; one pass"""
    st, ln = runs_of(sg)
    if st.size < 3:
        return sg
    m = sg.size
    # x-extent per run (handle wrap by rolling so that the first run starts at 0)
    sh = st[0]
    lo_r = np.roll(lo, -sh); hi_r = np.roll(hi, -sh); st0 = st - sh
    ext = np.maximum.reduceat(hi_r, st0) - np.minimum.reduceat(lo_r, st0)
    small = ext < minpx
    out = sg.copy()
    if small.any():
        idx = np.repeat(np.arange(st.size), ln)        # run id per position (rolled frame)
        flip_pos = np.roll(small[idx], sh)
        out[flip_pos] = ~out[flip_pos]
    return out


def exact_cusps(kk, prm, y_row, Nmax, NS=20, minpx=1.0, iso=0.0, max_pieces=6e6):
    """Fold births on the exact line (secondary output). Rows CUSP_COLS:
    t, x, launch x, ln S, r, kick slope at the last three kicks, isolation distance."""
    R = prm.cols; Tau, row0 = prm.Tau, prm.row0; n = R
    u = np.arange(n, dtype=float); L = np.ones(n); x = u.copy(); y = np.full(n, float(y_row))
    a = np.ones(n); b = np.zeros(n); c = np.zeros(n); d = np.ones(n); fh = np.zeros((3, n))
    cus = []; caus_raw = np.full(Nmax + 1, np.nan); caus_cln = np.full(Nmax + 1, np.nan)
    caus_raw[0] = caus_cln[0] = 0
    for N in range(1, Nmax + 1):
        dp = kk[N - 1]
        xR = x + a * L; lo = np.minimum(x, xR); hi = np.maximum(x, xR)
        k0 = np.floor(lo).astype(np.int64) + 1; k1 = np.ceil(hi).astype(np.int64) - 1
        ncut = np.maximum(k1 - k0 + 1, 0); tot = int(ncut.sum()) + x.size
        if tot > max_pieces: break
        reps = ncut + 1; pid = np.repeat(np.arange(x.size), reps)
        j = np.arange(tot) - np.repeat(np.cumsum(reps) - reps, reps)
        asc = a[pid] >= 0
        kint = np.where(asc, k0[pid] + j - 1, k1[pid] - j + 1)
        xl = np.where(j == 0, x[pid], kint.astype(float))
        s_l = np.where(j == 0, 0.0, (xl - x[pid]) / np.where(a[pid] != 0, a[pid], 1))
        last = j == reps[pid] - 1
        s_r = np.empty(tot); s_r[:-1] = s_l[1:]; s_r[last] = L[pid[last]]
        u_n = u[pid] + s_l; L_n = s_r - s_l; y_n = y[pid] + c[pid] * s_l
        a_n, b_n, c_n, d_n = a[pid], b[pid], c[pid], d[pid]; fh_n = fh[:, pid]
        xm = xl + 0.5 * a_n * L_n; i0 = np.mod(np.floor(xm).astype(np.int64), n)
        fp = dp[np.mod(i0 + 1, n)] - dp[i0]; cell = np.floor(xm)
        y_n = y_n + dp[i0] + fp * (xl - cell)
        keep = L_n > 0
        u_n, L_n, xl, y_n, a_n, b_n, c_n, d_n, fp = [q[keep] for q in (u_n, L_n, xl, y_n, a_n, b_n, c_n, d_n, fp)]
        fh_n = np.vstack([fp[None], fh_n[:2, keep]])
        cK = fp * a_n + c_n; dK = fp * b_n + d_n; v = y_n - row0

        def state(uu):
            aa = a_n + uu * Tau * cK; x0 = xl + uu * Tau * v; x1 = x0 + aa * L_n
            return aa > 0, np.minimum(x0, x1), np.maximum(x0, x1), aa
        sg, lo_, hi_, _ = state(0.0); prev = clean(sg, lo_, hi_, minpx); prev_hi = hi_
        for s in range(1, NS + 1):
            uu = s / NS
            sg, lo_, hi_, aa = state(uu); cur = clean(sg, lo_, hi_, minpx)
            fl = cur != prev
            if fl.any():
                bnd = np.nonzero(prev != np.roll(prev, -1))[0]      # caustics of the previous pattern
                cx = np.sort(np.mod(prev_hi[bnd], R)) if bnd.size else np.zeros(0)
                st, ln = runs_of(fl)
                m = cur.size
                for s0, l0 in zip(st, ln):
                    if not fl[s0]: continue
                    lft = (s0 - 1) % m; rgt = (s0 + l0) % m; e = (s0 + l0 - 1) % m
                    if prev[lft] == prev[s0] and prev[rgt] == prev[e] and cur[lft] == prev[lft] and cur[rgt] == prev[rgt]:
                        mid = (s0 + l0 // 2) % m
                        xb = (xl[mid] + uu * Tau * v[mid]) % R
                        dd = np.inf                                                    # changed (1), (2)
                        if cx.size:
                            k = np.searchsorted(cx, xb)
                            d1 = abs(xb - cx[k % cx.size]); d2 = abs(xb - cx[k - 1])
                            dd = min(d1, R - d1, d2, R - d2)
                        if dd < iso: continue
                        bb = b_n[mid] + uu * Tau * dK[mid]; T2 = aa[mid] ** 2 + bb ** 2 + cK[mid] ** 2 + dK[mid] ** 2
                        S = 0.5 * (np.sqrt(T2 + 2) + np.sqrt(max(T2 - 2, 0)))
                        r = 0.5 * np.log(aa[mid] ** 2 + cK[mid] ** 2)
                        cus.append((N - 1 + uu, (xl[mid] + uu * Tau * v[mid]) % R, (u_n[mid] + 0.5 * L_n[mid]) % R,
                                    np.log(S), r, fh_n[0, mid], fh_n[1, mid], fh_n[2, mid], dd))  # changed (1)
            prev = cur; prev_hi = hi_
        x = xl + Tau * v; y = y_n
        a = (1 + Tau * fp) * a_n + Tau * c_n; c = cK; b = (1 + Tau * fp) * b_n + Tau * d_n; d = dK
        u, L, fh = u_n, L_n, fh_n
        caus_raw[N] = np.count_nonzero(a * np.roll(a, -1) < 0)
        sg = a > 0; x1 = x + a * L; cl = clean(sg, np.minimum(x, x1), np.maximum(x, x1), minpx)
        caus_cln[N] = np.count_nonzero(cl != np.roll(cl, -1))
    return np.array(cus).reshape(-1, len(CUSP_COLS)), caus_raw, caus_cln


def exact_caustics_track(kk, prm, y_row, Nmax, every=5, NS=20, minpx=1.0, max_pieces=8e6, lag_until=0, lag_dens=2):
    """Caustics (sign changes of a, islands < minpx removed) on a launched line, recorded every
    `every` sub-steps: rows (t, x, lnS, r). Also cleaned/raw caustic counts at the end of each
    cycle, and for cycles <= lag_until a Lagrangian picture: folded (a<0) on a launch grid."""
    R = prm.cols; Tau, row0 = prm.Tau, prm.row0; n = R
    u = np.arange(n, dtype=float); L = np.ones(n); x = u.copy(); y = np.full(n, float(y_row))
    a = np.ones(n); b = np.zeros(n); c = np.zeros(n); d = np.ones(n)
    rec = []; caus_raw = np.full(Nmax + 1, np.nan); caus_cln = np.full(Nmax + 1, np.nan)
    caus_raw[0] = caus_cln[0] = 0
    grid = np.arange(0, R, 1.0 / lag_dens); lag = []
    for N in range(1, Nmax + 1):
        dp = kk[N - 1]
        xR = x + a * L; lo = np.minimum(x, xR); hi = np.maximum(x, xR)
        k0 = np.floor(lo).astype(np.int64) + 1; k1 = np.ceil(hi).astype(np.int64) - 1
        ncut = np.maximum(k1 - k0 + 1, 0); tot = int(ncut.sum()) + x.size
        if tot > max_pieces: break
        reps = ncut + 1; pid = np.repeat(np.arange(x.size), reps)
        j = np.arange(tot) - np.repeat(np.cumsum(reps) - reps, reps)
        asc = a[pid] >= 0
        kint = np.where(asc, k0[pid] + j - 1, k1[pid] - j + 1)
        xl = np.where(j == 0, x[pid], kint.astype(float))
        s_l = np.where(j == 0, 0.0, (xl - x[pid]) / np.where(a[pid] != 0, a[pid], 1))
        last = j == reps[pid] - 1
        s_r = np.empty(tot); s_r[:-1] = s_l[1:]; s_r[last] = L[pid[last]]
        u_n = u[pid] + s_l; L_n = s_r - s_l; y_n = y[pid] + c[pid] * s_l
        a_n, b_n, c_n, d_n = a[pid], b[pid], c[pid], d[pid]
        xm = xl + 0.5 * a_n * L_n; i0 = np.mod(np.floor(xm).astype(np.int64), n)
        fp = dp[np.mod(i0 + 1, n)] - dp[i0]; cell = np.floor(xm)
        y_n = y_n + dp[i0] + fp * (xl - cell)
        keep = L_n > 0
        u_n, L_n, xl, y_n, a_n, b_n, c_n, d_n, fp = [q[keep] for q in (u_n, L_n, xl, y_n, a_n, b_n, c_n, d_n, fp)]
        cK = fp * a_n + c_n; dK = fp * b_n + d_n; v = y_n - row0
        for s in range(every, NS + 1, every):
            uu = s / NS
            aa = a_n + uu * Tau * cK; x0 = xl + uu * Tau * v; x1 = x0 + aa * L_n
            cl = clean(aa > 0, np.minimum(x0, x1), np.maximum(x0, x1), minpx)
            bnd = np.nonzero(cl != np.roll(cl, -1))[0]
            if bnd.size:
                bb = b_n[bnd] + uu * Tau * dK[bnd]
                T2 = aa[bnd] ** 2 + bb ** 2 + cK[bnd] ** 2 + dK[bnd] ** 2
                S = 0.5 * (np.sqrt(T2 + 2) + np.sqrt(np.maximum(T2 - 2, 0)))
                r = 0.5 * np.log(aa[bnd] ** 2 + cK[bnd] ** 2 + 1e-300)
                rec.append(np.c_[np.full(bnd.size, N - 1 + uu), np.mod(x1[bnd], R), np.log(S), r])
            if N <= lag_until:
                um = np.mod(u_n + 0.5 * L_n, R); o = np.argsort(um)
                k = np.clip(np.searchsorted(um[o], grid), 0, um.size - 1)
                lag.append((N - 1 + uu, (~cl)[o][k]))
        x = xl + Tau * v; y = y_n
        a = (1 + Tau * fp) * a_n + Tau * c_n; c = cK; b = (1 + Tau * fp) * b_n + Tau * d_n; d = dK
        u, L = u_n, L_n
        caus_raw[N] = np.count_nonzero(a * np.roll(a, -1) < 0)
        x1 = x + a * L; cl = clean(a > 0, np.minimum(x, x1), np.maximum(x, x1), minpx)
        caus_cln[N] = np.count_nonzero(cl != np.roll(cl, -1))
    return (np.vstack(rec) if rec else np.zeros((0, 4))), caus_raw, caus_cln, lag


# ------------------------------------------------------------------ new
def track(kicks, prm, y_row, cfg, cycles, lag_until=0):
    """The exact caustic track of one launched line with the settings of cfg:
      rec       caustic records (REC_COLS), cleaned at MINPX, every CAUSTIC_EVERY moments
      raw, cln  caustic counts at the end of each cycle (NaN after the piece budget)
      lag_t, lag_fold   Lagrangian fold map (folded = a < 0) for cycles <= lag_until
      fine      raw caustics (no cleaning) at EVERY moment of cycles <= FINE_UNTIL, (t, x):
                exact_caustics_track itself with every = 1 and minpx = 0"""
    lu = min(int(lag_until), int(cycles))
    rec, raw, cln, lag = exact_caustics_track(kicks, prm, y_row, int(cycles), every=int(cfg.caustic_every),
                                              NS=int(cfg.nsub), minpx=float(cfg.minpx),
                                              max_pieces=float(cfg.max_pieces), lag_until=lu,
                                              lag_dens=int(cfg.lag_dens))
    out = dict(rec=rec, raw=raw, cln=cln)
    if lag:
        out['lag_t'] = np.array([q[0] for q in lag])
        out['lag_fold'] = np.array([q[1] for q in lag])
    else:
        out['lag_t'] = np.zeros(0)
        out['lag_fold'] = np.zeros((0, int(prm.cols) * int(cfg.lag_dens)), bool)
    nf = min(int(cfg.fine_until), int(cycles))
    if nf > 0:
        fine = exact_caustics_track(kicks, prm, y_row, nf, every=1, NS=int(cfg.nsub), minpx=0.0,
                                    max_pieces=float(cfg.max_pieces))[0]
        out['fine'] = fine[:, :2]
    else:
        out['fine'] = np.zeros((0, 2))
    return out


def births_by_isolation(cus, isolations, nmax):
    """births per cycle (index N = 1..nmax; births of cycle N have N-1 < t <= N) at each
    isolation: a birth counts at isolation iso when its 'dist' >= iso. Shape (iso, nmax + 1)."""
    out = np.zeros((len(isolations), nmax + 1))
    if cus.shape[0] == 0:
        return out
    N = np.ceil(cus[:, 0] - 1e-9).astype(int)
    ok = (N >= 1) & (N <= nmax)
    for i, iso in enumerate(isolations):
        m = ok & (cus[:, CUSP_COLS.index('dist')] >= iso)
        out[i] = np.bincount(N[m], minlength=nmax + 1)[:nmax + 1]
    return out


def nearest_caustic(t, x, x0, t0, dx, dt, R=1920):
    """how close the nearest caustic record comes to (x0, t0), in units of the allowed
    distance: min over records of max(|x - x0| (circular) / dx, |t - t0| / dt).
    <= 1 means a caustic within dx px and dt cycles exists."""
    t = np.asarray(t, float); x = np.asarray(x, float)
    if t.size == 0:
        return np.nan
    ddx = np.abs(np.mod(x - x0 + R / 2, R) - R / 2)
    return float(np.min(np.maximum(ddx / dx, np.abs(t - t0) / dt)))
