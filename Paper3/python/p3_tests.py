"""
p3_tests -- section 2 checks and tests T1-T5, T7 of PAPER3_CLAUDE_CODE_PROMPT.md.

  python3 p3_tests.py checks            section 2 (PASS/FAIL)
  python3 p3_tests.py t1 [--check]      --check: 2 seeds, short runs (the check run)
  python3 p3_tests.py t2|t3|t4|t7|t5 [--check]
  python3 p3_tests.py all [--check]

Results: ../data/<test>.npz (arrays) and ../data/<test>_summary.json (the numbers in
REPORT.md). Every job runs in a pool of worker processes (P3_WORKERS, default 4).
"""
import json, os, sys, time
import numpy as np
import multiprocessing as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p3_core as pc

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
WORKERS = int(os.environ.get('P3_WORKERS', '4'))
CHECK = False                      # set by --check


def save(name, summary, **arrays):
    os.makedirs(DATA, exist_ok=True)
    tag = name + ('_check' if CHECK else '')
    if arrays:
        np.savez_compressed(os.path.join(DATA, tag + '.npz'), **arrays)
    with open(os.path.join(DATA, tag + '_summary.json'), 'w') as f:
        json.dump(summary, f, indent=1, default=_js)
    print('saved', tag)


def _js(o):
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.floating,)): return float(o)
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, (np.bool_,)): return bool(o)
    raise TypeError(type(o))


def pool_map(fn, jobs, label):
    t = time.time()
    out = [None] * len(jobs)
    with mp.get_context('fork').Pool(WORKERS) as P:
        for k, (i, r) in enumerate(P.imap_unordered(_call, [(fn, i, j) for i, j in enumerate(jobs)])):
            out[i] = r
            if (k + 1) % max(1, len(jobs) // 10) == 0 or k + 1 == len(jobs):
                print('  %s: %d/%d jobs, %.0f s' % (label, k + 1, len(jobs), time.time() - t), flush=True)
    return out


def _call(a):
    fn, i, j = a
    return i, fn(j)


def mean_se(v):
    v = np.asarray(v, float)
    return float(np.mean(v)), float(pc.se(v))


# ============================================================================ section 2
def checks():
    res = []

    def add(name, ok, detail):
        res.append(dict(check=name, status='PASS' if ok else 'FAIL', detail=detail))
        print('%s  %s: %s' % ('PASS' if ok else 'FAIL', name, detail))
    ref = np.load(os.path.join(DATA, 'reference_octave', 'octave_reference.npz'))
    # 1 kicks
    r3 = pc.matlab_stream(0).random_sample(3)
    add('1a stream: Python seed 0 = MATLAB rng(0,\'twister\')', np.allclose(r3, [0.8147236863931789, 0.9057919370756192, 0.1269868162935061], atol=1e-15),
        'first three uniforms %s; MATLAB documents 0.8147, 0.9058, 0.1270 (seed 0 is MT seed 5489, not RandomState(0) = %.4f)'
        % (np.array2string(r3, precision=4), np.random.RandomState(0).random_sample()))
    KK = ref['KK']; modes = ['annealed', 'quenched', 'cosine']
    mx = 0.0; mx2 = 0.0
    cfo = ref['cf_x_octave']
    for s in range(5):
        for m, mo in enumerate(modes):
            mx = max(mx, np.abs(pc.kicks(mo, s, 60) - KK[s, m]).max())
            save_cf = pc.cf_x
            pc.cf_x = lambda lc=pc.LC: cfo.copy()
            mx2 = max(mx2, np.abs(pc.kicks(mo, s, 60) - KK[s, m]).max())
            pc.cf_x = save_cf
    dcf = np.abs(pc.cf_x() - cfo).max()
    add('1b kicks: Python = the script\'s s2_kicks (run in Octave 8.4, MATLAB stream), seeds 0-4, 3 modes, 60 cycles, < 1e-10 px',
        mx < 1e-10, 'max |difference| %.2e px. Cause: the spectral filter cf_x = sqrt(|fft(c)|) differs by %.1e between '
        'FFT libraries in its round-off tail (sqrt lifts 1e-16 to 1e-8); with Octave\'s cf_x the Python kicks agree to %.1e px'
        % (mx, dcf, mx2))
    add('1c kick transcription with the same filter, < 1e-10 px', mx2 < 1e-10, 'max |difference| %.2e px' % mx2)
    ko = ref['kicks_seed0_13']
    add('1d kicks saved by the script\'s own run (Octave, seed 0 annealed, 13 cycles)', np.abs(pc.kicks('annealed', 0, 13) - ko).max() < 1e-10,
        'max |difference| %.2e px (same filter cause as 1b)' % np.abs(pc.kicks('annealed', 0, 13) - ko).max())
    # 2, 3 S and det on 1000 random tracers at cycle 30
    rs = np.random.RandomState(12345)
    x = rs.random_sample(1000) * pc.COLS; y = rs.random_sample(1000) * pc.ROWS
    st = pc.State(x, y)
    kk = pc.kicks('annealed', 0, 30)
    for N in range(30): st.step(kk[N])
    S = pc.sigma(st.a, st.b, st.c, st.d)
    Ssvd = np.array([np.linalg.svd(np.array([[a, b], [c, d]]), compute_uv=False)[0] for a, b, c, d in zip(st.a, st.b, st.c, st.d)])
    rel = np.abs(S - Ssvd) / Ssvd
    add('2 S closed form = svd, 1000 random tracers, cycle 30, rel. diff < 1e-9', rel.max() < 1e-9,
        'max rel. difference %.1e (S from %.2f to %.3g)' % (rel.max(), S.min(), S.max()))
    det = st.a * st.d - st.b * st.c
    bound = 30 * np.finfo(float).eps * (st.a ** 2 + st.b ** 2 + st.c ** 2 + st.d ** 2)
    add('3 det M = 1 to 1e-9 at cycle 30 (same tracers)', np.abs(det - 1).max() < 1e-9,
        'max |det - 1| = %.1e; %d of 1000 above 1e-9, all at S > %.0f; every |det - 1| is below 30 eps |M|^2 (round-off of the '
        'product): %s' % (np.abs(det - 1).max(), int((np.abs(det - 1) > 1e-9).sum()),
                         S[np.abs(det - 1) > 1e-9].min() if (np.abs(det - 1) > 1e-9).any() else np.nan,
                         bool((np.abs(det - 1) <= bound).all())))
    k = S < 1000
    add('3b det M = 1 to 1e-9 where round-off allows it (S < 1000), and within 30 eps |M|^2 everywhere',
        bool(np.abs(det[k] - 1).max() < 1e-9 and (np.abs(det - 1) <= bound).all()),
        'max |det - 1| = %.1e over the %d tracers with S < 1000' % (np.abs(det[k] - 1).max(), int(k.sum())))
    # 4 P(S <= 2) at cycles 5, 10, 13: script's S on its 2-px launch grid, 4-px sub-grid
    S4 = ref['S_4px_cycles_5_10_13']
    x4, y4, sh = pc.grid(4)
    o = pc.run_tracers(pc.kicks('annealed', 0, 13), x4, y4, rec=(5, 10, 13))
    parts = []; ok = True
    for i, N in enumerate((5, 10, 13)):
        pm = float(np.mean(S4[i] <= 2)); pp = float(np.mean(o['lnS'][N] <= np.log(2)))
        nd = int(np.sum((S4[i].ravel() <= 2) != (o['lnS'][N] <= np.log(2))))
        ok &= abs(pm - pp) <= 1.0 / S4[i].size + 1e-12
        parts.append('cycle %d: script %.5f, Python %.5f (%d of %d parcels differ)' % (N, pm, pp, nd, S4[i].size))
    P1 = ref['P_le_1px'][:, 2]
    add('4 seed-0 annealed P(S <= 2), 4-px tracer grid = the script\'s own (Octave run, MATLAB stream)', ok,
        '; '.join(parts) + '. The script\'s 1-px Eulerian table gives %.4f, %.4f, %.4f (another estimator)' % (P1[5], P1[10], P1[13]))
    ar = pc.a_rms(pc.kicks('annealed', 0, 1)[0])
    add('5 a_rms of the seed-0 kick = 0.3704 +- 0.0005', abs(ar - 0.3704) <= 0.0005, 'a_rms = %.5f' % ar)
    add('6 coordinates', True, 'x, y are 0-based px (x = 0 is the first column); MATLAB column = x + 1, MATLAB row = y + 1; '
        'Paper3/matlab uses the same 0-based x, y internally')
    save('checks', dict(checks=res))
    return res


# ============================================================================ T1
def island_ranges(row, step, xs_list, radius=30.0):
    """Runs of island pixels on the grid row y = row0 (x periodic). For each x* the run that
    contains it or lies within radius px: (lo, hi) in px (edges at +- step/2), else NaN."""
    nx = row.size
    out = np.full((len(xs_list), 2), np.nan)
    if not row.any():
        return out, []
    st, ln = pc._runs_of(row)
    runs = [(s, l) for s, l in zip(st, ln) if row[s]]
    R = []
    for s, l in runs:
        lo = s * step - step / 2; hi = (s + l - 1) * step + step / 2
        R.append((lo, hi))
    for i, xs in enumerate(xs_list):
        best = None; bd = np.inf
        for lo, hi in R:
            c = 0.5 * (lo + hi); half = 0.5 * (hi - lo)
            dd = abs(np.mod(xs - c + pc.COLS / 2, pc.COLS) - pc.COLS / 2) - half
            if dd < bd: bd, best = dd, (lo, hi)
        if best is not None and bd <= radius:
            out[i] = best
    return out, R


def in_ranges(x, ranges):
    """x (any real) inside any (lo, hi) range, periodic over COLS."""
    x = np.mod(x, pc.COLS)
    m = np.zeros(x.shape, bool)
    for lo, hi in ranges:
        if not np.isfinite(lo): continue
        m |= np.mod(x - lo, pc.COLS) <= (hi - lo)
    return m


def range_cover(ranges):
    cov = np.zeros(pc.COLS * 4, bool)
    xx = (np.arange(pc.COLS * 4) + 0.5) / 4
    return float(in_ranges(xx, ranges).mean())


def _encloses(m, row, cols):
    """True if region m (bool picture, periodic in x), with its holes filled, covers any of the
    cells (row, c) for c in cols. Tiled three times in x so a ring across the seam fills."""
    from scipy import ndimage
    if not cols: return False
    nx = m.shape[1]
    f = ndimage.binary_fill_holes(np.hstack([m, m, m]))[:, nx:2 * nx]
    return bool(any(f[row, c] and not m[row, c] for c in cols) or any(m[row, c] for c in cols))


def t1_job(j):
    seed, step, C, w = j['seed'], j['step'], j['C'], j['windows']
    kk = pc.kicks('quenched', seed, C)
    dp = kk[0]
    xs, a_st, xu, a_un, ndown = pc.stable_points(dp)
    x, y, sh = pc.grid(step)
    Nl = j['Nlow']
    o = pc.run_tracers(kk, x, y, rec=sorted(set([Nl, w[0], w[1], w[0] // 2])), pos=(Nl, w[1]))
    isl = (o['lnS'][w[1]] - o['lnS'][w[0]]) < pc.LN20
    isl_100 = (o['lnS'][w[0]] - o['lnS'][w[0] // 2]) < pc.LN20
    low = o['lnS'][Nl] <= np.log(2)
    xN, yN = o['pos'][w[1]]
    xl, yl = o['pos'][Nl]
    found_b = np.array([bool(np.any(pc.pdist(xN[isl], yN[isl], s) <= 30)) for s in xs])
    found_c = np.array([bool(np.any(pc.pdist(xl[low], yl[low], s) <= 60)) for s in xs])
    near_unst = np.array([bool(np.any(pc.pdist(xN[isl], yN[isl], s) <= 30)) for s in xu])
    dmin_st = np.array([float(np.min(pc.pdist(xN[isl], yN[isl], s))) if isl.any() else np.inf for s in xs])
    dmin_un = np.array([float(np.min(pc.pdist(xN[isl], yN[isl], s))) if isl.any() else np.inf for s in xu])
    if low.any() and xs.size:
        dmin = np.min(np.stack([pc.pdist(xl[low], yl[low], s) for s in xs]), axis=0)
        share_e = float(np.mean(dmin <= 300))
    else:
        share_e = np.nan
    mask = isl.reshape(sh)
    r0 = int(round(pc.ROW0 / step))
    ranges, runs = island_ranges(mask[r0], step, xs)
    lab, nreg = pc.label_periodic_x(mask)
    area = np.bincount(lab.ravel(), minlength=nreg + 1)[1:] * step * step
    cross = np.unique(lab[r0][lab[r0] > 0])
    pred = set()
    for i, s in enumerate(xs):
        if np.isfinite(ranges[i, 0]):
            c = int(np.mod(np.round(0.5 * (ranges[i, 0] + ranges[i, 1]) / step), sh[1]))
            cols = np.nonzero(in_ranges(np.arange(sh[1]) * step, [ranges[i]]))[0]
            pred |= set(np.unique(lab[r0, cols][lab[r0, cols] > 0]).tolist())
    # a region whose holes, once filled (periodic in x), cover a stable point's cell on y = row0
    # also holds that point: the outer rings of an island, cut off from its core by a thin
    # chaotic layer
    xcell = [int(np.mod(np.round(s / step), sh[1])) for s in xs]
    ring = set()
    for r in cross:
        if int(r) not in pred and _encloses(lab == r, r0, xcell):
            ring.add(int(r))
    pred |= ring
    unpred = [int(r) for r in cross if r not in pred]
    unpred_info = []
    for r in unpred:
        cols = np.nonzero(lab[r0] == r)[0]
        xc = float(np.mod(np.angle(np.mean(np.exp(2j * np.pi * cols * step / pc.COLS))) / (2 * np.pi) * pc.COLS, pc.COLS))
        du = float(np.min(np.abs(np.mod(xu - xc + 960, 1920) - 960))) if xu.size else np.nan
        rr_, cc_ = np.nonzero(lab == r)
        ds_ = float(np.min(np.abs(np.mod(xs - xc + 960, 1920) - 960))) if xs.size else np.nan
        unpred_info.append(dict(seed=seed, area=float(area[r - 1]), x=xc, dist_unstable=du, dist_stable=ds_,
                                y_range=[float(rr_.min() * step), float(rr_.max() * step)],
                                x_cells_row0=int(cols.size)))
    area_st = np.full(len(xs), np.nan)
    for i in range(len(xs)):
        if np.isfinite(ranges[i, 0]):
            cols_ = np.nonzero(in_ranges(np.arange(sh[1]) * step, [ranges[i]]))[0]
            ids_ = np.unique(lab[r0, cols_][lab[r0, cols_] > 0])
            area_st[i] = float(area[ids_ - 1].sum())
    # (d) as the prompt words it: the current x-y picture at cycle w[1]. Island parcels are put
    # on the 2-px grid by where they are now; a cell is island if it holds an island parcel.
    # Regions are 8-connected (periodic in x); a region's area is its parcels x step^2 (the map
    # keeps area). A region "contains" a predicted point if one of its cells lies within 4 px
    # (two cells, one sampling gap) of (x*, row0); it "crosses row0" if it has a cell touching y = row0.
    ncx = int(pc.COLS // 2)
    cx = (np.mod(xN[isl], pc.COLS) // 2).astype(int); cy = np.floor(yN[isl] / 2).astype(int)
    inside = (cy >= 0) & (cy < ncx)
    occ = np.zeros((ncx, ncx), bool); occ[cy[inside], cx[inside]] = True
    labc, nregc = pc.label_periodic_x(occ)
    cnt = np.bincount(labc[cy[inside], cx[inside]], minlength=nregc + 1)[1:] * step * step
    rr0 = int(pc.ROW0 // 2)
    crossc = np.unique(np.concatenate([labc[rr0 - 1], labc[rr0]]))
    crossc = crossc[crossc > 0]
    gx = (np.arange(ncx) + 0.5) * 2.0
    predc = set()
    for s in xs:
        dxg = np.abs(np.mod(gx - s + 960, 1920) - 960)
        cols = np.nonzero(dxg <= 5)[0]
        for rr in range(rr0 - 3, rr0 + 3):
            dyy = abs((rr + 0.5) * 2.0 - pc.ROW0)
            for c in cols:
                if np.hypot(dxg[c], dyy) <= 4.0 + 1.42 and labc[rr, c] > 0:
                    predc.add(int(labc[rr, c]))
    xcellc = [int(np.mod(np.floor(s / 2), ncx)) for s in xs]
    ringc = set()
    for r in crossc:
        if int(r) not in predc and (_encloses(labc == r, rr0, xcellc) or _encloses(labc == r, rr0 - 1, xcellc)):
            ringc.add(int(r))
    predc |= ringc
    unpc = []
    for r in crossc:
        if int(r) in predc: continue
        rr_, cc_ = np.nonzero(labc == r)
        on = np.nonzero((labc[rr0 - 1] == r) | (labc[rr0] == r))[0]
        xc = float(np.mod(np.angle(np.mean(np.exp(2j * np.pi * gx[on] / pc.COLS))) / (2 * np.pi) * pc.COLS, pc.COLS))
        unpc.append(dict(seed=seed, area=float(cnt[r - 1]), cells=int(rr_.size), x=xc,
                         dist_stable=float(np.min(np.abs(np.mod(xs - xc + 960, 1920) - 960))) if xs.size else np.nan,
                         dist_unstable=float(np.min(np.abs(np.mod(xu - xc + 960, 1920) - 960))) if xu.size else np.nan,
                         y_range=[float(rr_.min() * 2), float(rr_.max() * 2 + 2)]))
    area_pred_c = float(sum(cnt[r - 1] for r in predc))
    out = dict(seed=seed, area_st=area_st, xs=xs, a_st=a_st, xu=xu, a_un=a_un, ndown=ndown, found_b=found_b, found_c=found_c,
               near_unstable=near_unst, dmin_st=dmin_st, dmin_un=dmin_un, share=float(isl.mean()), share_100=float(isl_100.mean()),
               share_e=share_e, ranges=ranges, nreg=nreg, ncross=int(cross.size), unpred=unpred_info,
               area_pred=float(sum(area[r - 1] for r in pred)), rot=pc.rotation(a_st),
               nreg_cur=int(nregc), ncross_cur=int(crossc.size), unpred_cur=unpc, area_pred_cur=area_pred_c,
               npred_cur=len(predc), area_isl_cur=float(cnt.sum()), n_ring=len(ring), n_ring_cur=len(ringc),
               area_ring=float(sum(area[r - 1] for r in ring)), area_ring_cur=float(sum(cnt[r - 1] for r in ringc)))
    # (g) band link and (f) sway: three bands, every 0.5 px in x, every 2 px in y, cycles 0-60
    Cb = j['Cband']
    bx, by, bk = [], [], []
    for k in range(3):
        u, v = pc.band_points(k)
        bx.append(u); by.append(v)
    bx = np.concatenate(bx); by = np.concatenate(by)
    stb = pc.State(bx, by)
    nbin = pc.COLS // 4
    hist = np.zeros((Cb + 1, nbin))
    tin = 0; tall = 0
    sway = np.full((len(xs), Cb + 1), np.nan)
    hist[0] = np.bincount((np.mod(bx, pc.COLS) // 4).astype(int), minlength=nbin)
    for N in range(1, Cb + 1):
        stb.step(kk[N - 1])
        lo2 = stb.lnS() <= np.log(2)
        xm = np.mod(stb.x[lo2], pc.COLS)
        hist[N] = np.bincount((xm // 4).astype(int), minlength=nbin)
        for i in range(len(xs)):
            if np.isfinite(ranges[i, 0]):
                half = 0.5 * (ranges[i, 1] - ranges[i, 0]); c = 0.5 * (ranges[i, 0] + ranges[i, 1])
                dxx = np.mod(xm - c + 960, 1920) - 960
                m = np.abs(dxx) <= half + 60
                if m.sum() >= 5: sway[i, N] = c + np.mean(dxx[m])
        if N >= Cb - 20:
            tin += int(in_ranges(xm, [r for r in ranges if np.isfinite(r[0])]).sum()); tall += int(xm.size)
    out['band_share_in'] = tin / tall if tall else np.nan
    out['band_cover'] = range_cover([r for r in ranges if np.isfinite(r[0])])
    out['sway'] = sway
    # measured sway period per island: dominant period of the detrended mean x, cycles 5..Cb
    per = np.full(len(xs), np.nan)
    for i in range(len(xs)):
        s = sway[i, 5:]
        if np.isfinite(s).sum() > 30:
            t = np.arange(5, Cb + 1)[np.isfinite(s)]; v = s[np.isfinite(s)]
            v = v - np.polyval(np.polyfit(t, v, 1), t)
            ff = np.linspace(1 / 40, 1 / 4, 400)
            pw = np.abs(np.exp(-2j * np.pi * ff[:, None] * t[None, :]) @ v)
            per[i] = 1 / ff[np.argmax(pw)]
    out['sway_period'] = per
    if j.get('keep'):
        out['mask'] = mask; out['low_hist'] = hist.astype(np.float32); out['dp'] = dp
        out['low60_xy'] = np.stack([np.mod(xl[low], pc.COLS), yl[low]]).astype(np.float32)
        out['labc'] = labc.astype(np.int32)
    if any(u['area'] >= 400 for u in unpc):
        out['labc_big'] = labc.astype(np.int32)
    if any(u['area'] >= 10000 for u in unpred_info):
        out['mask_big'] = mask
    return out


def t1():
    seeds = range(2) if CHECK else range(20)
    C = 100 if CHECK else 400
    jobs = [dict(seed=s, step=2, C=C, windows=(C // 2, C), Nlow=60, Cband=60, keep=(s == 0)) for s in seeds]
    R = pool_map(t1_job, jobs, 'T1')
    nst = np.array([len(r['xs']) for r in R])
    fb = np.array([r['found_b'].sum() for r in R]); fc = np.array([r['found_c'].sum() for r in R])
    rot = np.concatenate([r['rot'] for r in R])
    se_ = np.array([r['share_e'] for r in R])
    sw_pred = np.concatenate([1 / r['rot'] for r in R]); sw_meas = np.concatenate([r['sway_period'] for r in R])
    unpred = [u for r in R for u in r['unpred']]
    summ = dict(
        seeds=list(seeds), cycles=C, windows=[C // 2, C],
        stable_per_seed=nst.tolist(), stable_total=int(nst.sum()), stable_mean=float(nst.mean()),
        unstable_per_seed=[len(r['xu']) for r in R], downhill_per_seed=[r['ndown'] for r in R],
        found_b=int(fb.sum()), found_c=int(fc.sum()), found_b_per_seed=fb.tolist(), found_c_per_seed=fc.tolist(),
        island_near_unstable=int(sum(r['near_unstable'].sum() for r in R)),
        dmin_stable=[float(v) for r in R for v in r['dmin_st']], dmin_unstable=[float(v) for r in R for v in r['dmin_un']],
        a_unstable=[float(v) for r in R for v in r['a_un']],
        rot_seed0=R[0]['rot'].tolist(), area_stable=[r['area_st'].tolist() for r in R],
        a_stable=[r['a_st'].tolist() for r in R],
        seed0_xs=R[0]['xs'].tolist(), seed0_a=R[0]['a_st'].tolist(), seed0_share=R[0]['share'],
        share_strict=[r['share'] for r in R], share_100_200=[r['share_100'] for r in R],
        share_e=se_.tolist(), share_e_min=float(np.nanmin(se_)), share_e_max=float(np.nanmax(se_)),
        share_e_median=float(np.nanmedian(se_)),
        rotation_min=float(rot.min()), rotation_max=float(rot.max()),
        sway_pred=sw_pred.tolist(), sway_meas=sw_meas.tolist(),
        regions_per_seed=[r['nreg'] for r in R], crossing_row0=[r['ncross'] for r in R],
        unpredicted_launch=unpred, n_unpredicted_launch=len(unpred), area_unpredicted_launch=float(sum(u['area'] for u in unpred)),
        area_predicted_launch=float(sum(r['area_pred'] for r in R)),
        regions_current=[r['nreg_cur'] for r in R], crossing_row0_current=[r['ncross_cur'] for r in R],
        unpredicted=[u for r in R for u in r['unpred_cur']], n_unpredicted=int(sum(len(r['unpred_cur']) for r in R)),
        area_unpredicted=float(sum(u['area'] for r in R for u in r['unpred_cur'])),
        area_predicted=float(sum(r['area_pred_cur'] for r in R)), area_island_current=float(sum(r['area_isl_cur'] for r in R)),
        n_ring_regions=int(sum(r['n_ring_cur'] for r in R)), area_ring_regions=float(sum(r['area_ring_cur'] for r in R)),
        n_ring_regions_launch=int(sum(r['n_ring'] for r in R)), area_ring_regions_launch=float(sum(r['area_ring'] for r in R)),
        band_share_in=[r['band_share_in'] for r in R], band_cover=[r['band_cover'] for r in R],
        ranges=[r['ranges'].tolist() for r in R], xs=[r['xs'].tolist() for r in R], xu=[r['xu'].tolist() for r in R])
    r0 = R[0]
    big = {'labc_seed%d' % r['seed']: r['labc_big'] for r in R if 'labc_big' in r}
    big.update({'mask_seed%d' % r['seed']: r['mask_big'] for r in R if 'mask_big' in r})
    save('T1', summ, mask0=r0['mask'], low_hist0=r0['low_hist'], dp0=r0['dp'], low60_xy0=r0['low60_xy'],
         sway0=r0['sway'], ranges0=r0['ranges'], xs0=r0['xs'], xu0=r0['xu'], a0=r0['a_st'], labc0=r0['labc'], **big)
    print('T1: stable %d (per seed %s), found (b) %d, (c) %d; seed-0 island share %.4f; unpredicted regions %d (current), %d (launch)'
          % (nst.sum(), nst.tolist(), fb.sum(), fc.sum(), R[0]['share'], summ['n_unpredicted'], len(unpred)))
    print('T1 unpredicted (current) >= 400 px2:', [(u['seed'], round(u['x']), u['area']) for u in summ['unpredicted'] if u['area'] >= 400])
    return summ


# ============================================================================ T2
def spectrum_prediction(lc, sig_a):
    """Rice (half the zero-crossing rate) x the chance a downhill crossing is not too steep."""
    P = pc.cf_x(lc) ** 2
    P[0] = 0.0
    m = np.fft.fftfreq(pc.COLS, 1.0 / pc.COLS)              # signed integer frequencies
    k = 2 * np.pi * m / pc.COLS
    rice = pc.COLS / (2 * np.pi) * np.sqrt(np.sum(k ** 2 * P) / np.sum(P))
    rice_disc = pc.COLS / (2 * np.pi) * np.arccos(np.sum(np.cos(k) * P) / np.sum(P))   # sampled sequence
    lam2 = np.sum(4 * np.sin(k / 2) ** 2 * P) / np.sum(P)  # variance of first differences of unit-variance u
    return rice, rice_disc, (1 - np.exp(-8 / sig_a ** 2)), lam2


def kick_only(lc, K, seeds):
    cf = pc.cf_x(lc)
    out = []
    for s in seeds:
        rs = pc.matlab_stream(s)
        out.append(K * pc.randpot1d_four(cf, rs))
    return np.array(out)


def t2_counts(dps, g_list):
    nd = np.array([pc.zero_crossings(dp)[2].sum() for dp in dps])
    ns = np.zeros((len(g_list), len(dps)))
    for gi, g in enumerate(g_list):
        for i, dp in enumerate(dps):
            xs, fp, down = pc.zero_crossings(dp)
            a = g * pc.TAU * fp
            ns[gi, i] = np.sum(down & (a > -4) & (a < 0))
    return nd, ns


def mjob(j):
    """One M-sweep run (T2b, T4, T7): repeated kick of period M (0 = fresh kick), g, lc."""
    seed, M, g, lc, K, step, C = j['seed'], j['M'], j['g'], j['lc'], j['K'], j['step'], j['C']
    if M == 0:
        kk = pc.kicks('annealed', seed, C, g=g, lc=lc, K=K)
    else:
        kk = pc.kicks('repeat', seed, C, g=g, lc=lc, K=K, M=M)
    x, y, sh = pc.grid(step)
    w = j['windows']                           # (N100, N200, N400)
    o = pc.run_tracers(kk, x, y, rec=sorted(set((60, w[0], w[1], w[2]))))
    d = o['lnS'][w[2]] - o['lnS'][w[1]]
    isl = d < pc.LN20
    lab, nreg = pc.label_periodic_x(isl.reshape(sh))
    area = np.bincount(lab.ravel(), minlength=nreg + 1)[1:] * step * step
    out = dict(seed=seed, M=M, g=g, lc=lc,
               share=float(isl.mean()), share_100=float(((o['lnS'][w[1]] - o['lnS'][w[0]]) < pc.LN20).mean()),
               share_cut={c: float((d < np.log(c)).mean()) for c in (5, 20, 100)},
               p60=float(o['ple'][1, 60]), pend=float(o['ple'][1, C]), lam=float(np.median(o['lnS'][C]) / C),
               nreg=int(nreg), mean_area=float(area.mean()) if nreg else 0.0, nreg4=int((area >= 4 * step * step).sum()),
               mean_area4=float(area[area >= 4 * step * step].mean()) if (area >= 4 * step * step).any() else 0.0,
               ple=o['ple'][1].astype(np.float32))
    if j.get('keep'):
        out['mask'] = isl.reshape(sh)
    return out


def t2():
    nseed = 20 if CHECK else 200
    g_list = [0.25, 0.5, 1, 2, 3, 4, 5, 6, 8, 10, 12]
    dps = kick_only(pc.LC, pc.KDEF, range(nseed))
    sig_seed = np.array([pc.a_rms(dp) for dp in dps])
    sig_a = float(np.sqrt(np.mean(sig_seed ** 2)))
    rice, rice_disc, _, lam2 = spectrum_prediction(pc.LC, sig_a)
    sig_spec = pc.TAU * pc.KDEF * np.sqrt(lam2)
    nd, ns = t2_counts(dps, g_list)
    pred = [rice * (1 - np.exp(-8 / (g * sig_a) ** 2)) for g in g_list]
    rows = []
    for gi, g in enumerate(g_list):
        m, s = mean_se(ns[gi])
        rows.append(dict(g=g, measured=m, se=s, predicted=pred[gi], z=(m - pred[gi]) / s if s > 0 else np.nan))
    md, sd = mean_se(nd)
    # (c) correlation length, a_rms held at the lc = 0.05 value
    lcs = [0.025, 0.05, 0.1]
    lc_rows = []
    for lc in lcs:
        d1 = kick_only(lc, 1.0, range(nseed))
        s1 = float(np.sqrt(np.mean([pc.a_rms(dp) ** 2 for dp in d1])))
        K = sig_a / s1
        dl = d1 * K
        r_lc, r_lc_d, _, _ = spectrum_prediction(lc, sig_a)
        ndl, nsl = t2_counts(dl, [1.0])
        m1, s1e = mean_se(nsl[0]); m2, s2e = mean_se(ndl)
        p1 = r_lc * (1 - np.exp(-8 / sig_a ** 2))
        lc_rows.append(dict(lc=lc, K=K, downhill=m2, downhill_se=s2e, rice=r_lc, rice_sampled=r_lc_d,
                            stable=m1, stable_se=s1e, predicted=p1, z=(m1 - p1) / s1e))
    # (b) island area against g, 10 seeds, repeated kick
    gb = [0.5, 1, 2, 3, 4, 6, 8]
    C = 100 if CHECK else 400
    seeds = range(2) if CHECK else range(10)
    jobs = [dict(seed=s, M=1, g=g, lc=pc.LC, K=pc.KDEF, step=4, C=C, windows=(C // 4, C // 2, C)) for g in gb for s in seeds]
    R = pool_map(mjob, jobs, 'T2b')
    area = []
    for g in gb:
        a = [r for r in R if r['g'] == g]
        m1, s1 = mean_se([r['share_100'] for r in a]); m2, s2 = mean_se([r['share'] for r in a])
        area.append(dict(g=g, share_100=m1, se_100=s1, share_strict=m2, se_strict=s2))
    summ = dict(nseed=nseed, sig_a=sig_a, sig_a_spectrum=sig_spec, sig_a_seed0=float(sig_seed[0]),
                rice=rice, rice_sampled=rice_disc, rice_gauss_continuum=float(np.sqrt(2) / pc.LC / (2 * np.pi)),
                downhill=md, downhill_se=sd, by_g=rows, by_lc=lc_rows, area=area,
                passed=bool(all(abs(r['z']) <= 2.5 for r in rows) and all(abs(r['z']) <= 2.5 for r in lc_rows)))
    save('T2', summ, ns=ns, nd=nd, g=np.array(g_list))
    print('T2: downhill %.3f +- %.3f vs Rice %.3f (sampled %.3f); stable by g:' % (md, sd, rice, rice_disc),
          ['%g: %.3f+-%.3f vs %.3f' % (r['g'], r['measured'], r['se'], r['predicted']) for r in rows])
    print('T2 lc:', [(r['lc'], round(r['stable'], 3), round(r['predicted'], 3), round(r['z'], 2)) for r in lc_rows])
    print('T2b:', [(r['g'], round(100 * r['share_100'], 2), round(100 * r['share_strict'], 2)) for r in area])
    return summ


def t2_diag(nseed=2000):
    """Diagnostic for T2c: the script's random-phase kick (fixed amplitudes) against a
    Gaussian kick with the same spectrum (complex Gaussian coefficients, stream 99), 2000
    seeds each, a_rms held at 0.3704."""
    sig_a = 0.3704
    rows = []
    for lc in (0.025, 0.05, 0.1):
        cf = pc.cf_x(lc)
        rice, _, _, _ = spectrum_prediction(lc, sig_a)
        pred = rice * (1 - np.exp(-8 / sig_a ** 2))
        U = np.array([pc.randpot1d_four(cf, pc.matlab_stream(s)) for s in range(nseed)])
        U *= sig_a / np.sqrt(np.mean([pc.a_rms(u) ** 2 for u in U]))
        rs = np.random.RandomState(99)
        G = []
        for s in range(nseed):
            z = (rs.standard_normal(pc.COLS) + 1j * rs.standard_normal(pc.COLS)) * cf
            z[0] = 0
            u = np.real(np.fft.ifft(z)); G.append(u / u.std(ddof=1))
        G = np.array(G); G *= sig_a / np.sqrt(np.mean([pc.a_rms(u) ** 2 for u in G]))
        st = np.array([pc.stable_points(u)[0].size for u in U]); sg = np.array([pc.stable_points(u)[0].size for u in G])
        rows.append(dict(lc=lc, predicted=pred, random_phase=mean_se(st), gaussian=mean_se(sg),
                         z_random_phase=(st.mean() - pred) / pc.se(st), z_gaussian=(sg.mean() - pred) / pc.se(sg)))
        print('T2 diag lc %.3f: predicted %.3f; script kick %.3f +- %.3f (z %.1f); Gaussian kick %.3f +- %.3f (z %.1f)' % (
            lc, pred, st.mean(), pc.se(st), rows[-1]['z_random_phase'], sg.mean(), pc.se(sg), rows[-1]['z_gaussian']))
    save('T2_diag', dict(nseed=nseed, rows=rows))


# ============================================================================ T3
T3_REC = (20, 60, 100, 200, 250, 400, 500, 1000)
T3_SNAP = (5, 10, 20, 30, 40)
T3_AHEAD = (1, 3, 5, 10)


def t3_job(j):
    mode, seed, step, off, C = j['mode'], j['seed'], j['step'], j['off'], j['C']
    kk = pc.kicks(mode, seed, C)
    x, y, sh = pc.grid(step, off)
    rec = [N for N in T3_REC if N <= C]
    H = 50
    o = pc.run_tracers(kk, x, y, rec=rec, hist_upto=H)
    L = o['lnS']; h = o['hist']
    out = dict(mode=mode, seed=seed, off=off, ple=o['ple'].astype(np.float64), n=x.size)
    win = [(100, 200), (250, 500), (500, 1000)]
    if C >= 400:
        out['island'] = {'%d-%d' % w: float(((L[w[1]] - L[w[0]]) < pc.LN20).mean()) for w in win if w[1] <= C}
        d = L[400] - L[200]
        out['island_cut'] = {c: float((d < np.log(c)).mean()) for c in (5, 20, 100)}
        isl = d < pc.LN20
        out['n_island'] = int(isl.sum())
        out['sees'] = {c: {N: (float((L[N][isl] <= np.log(c)).mean()) if isl.any() else np.nan) for N in (20, 60, 100, 200, 400, 1000) if N <= C}
                       for c in pc.CUTS}
        # the other direction: of the parcels with S <= c at cycle N, the share that is island material
        out['prec'] = {c: {N: (float(isl[L[N] <= np.log(c)].mean()) if (L[N] <= np.log(c)).any() else np.nan)
                           for N in (20, 60, 100, 200, 400, 1000) if N <= C} for c in pc.CUTS}
        out['island_strict'] = float(isl.mean())
    # (d) snapshot miss and (e) persistence, every cutoff
    miss = {}; pers = {}
    for c in pc.CUTS:
        lcut = np.log(c)
        low = h <= lcut
        miss[c] = {}; pers[c] = {}
        for N in T3_SNAP:
            anyw = low[:, N - 2:N + 3].any(axis=1)
            miss[c][N] = float(low[anyw, N].mean()) if anyw.any() else np.nan
            base = low[:, N]
            pers[c][N] = {}
            for a in T3_AHEAD:
                if N + a <= H:
                    pers[c][N][a] = float(low[base, N + 1:N + a + 1].all(axis=1).mean()) if base.any() else np.nan
        miss[c]['n'] = {N: int(low[:, N - 2:N + 3].any(axis=1).sum()) for N in T3_SNAP}
    out['miss'] = miss; out['pers'] = pers
    return out


def fit_exp(N, P, a, b):
    k = (N >= a) & (N <= b) & (P > 0)
    s = np.polyfit(N[k], np.log(P[k]), 1)
    return -s[0]


def fit_pow(N, P, a, b, npts=40):
    Ns = np.unique(np.round(np.geomspace(a, b, npts)).astype(int))
    k = P[Ns] > 0
    s = np.polyfit(np.log(Ns[k]), np.log(P[Ns][k]), 1)
    return s[0]


def t3():
    nq = 2 if CHECK else 10
    Cq = 400 if CHECK else 1000
    Ca = 60 if CHECK else 100
    jobs = [dict(mode='quenched', seed=s, step=4, off=0.0, C=Cq) for s in range(nq)]
    jobs += [dict(mode='cosine', seed=0, step=4, off=0.4 * i, C=Cq) for i in range(nq)]
    jobs += [dict(mode='annealed', seed=s, step=2, off=0.0, C=Ca) for s in range(nq)]
    R = pool_map(t3_job, jobs, 'T3')
    summ = dict(seeds=nq, Cq=Cq, Ca=Ca)
    arrays = {}
    for mode in ('quenched', 'cosine', 'annealed'):
        rr = [r for r in R if r['mode'] == mode]
        P = np.array([r['ple'] for r in rr])         # runs x cuts x cycles
        arrays['ple_' + mode] = P
        Nn = np.arange(P.shape[2]).astype(float)
        mP = P[:, 1].mean(axis=0)
        s = dict(runs=len(rr), n_parcels=rr[0]['n'])
        if mode == 'annealed':
            rates = [fit_exp(Nn, p[1], 20, min(60, Ca)) for p in P]
            s.update(rate=fit_exp(Nn, mP, 20, min(60, Ca)), rate_se=float(pc.se(rates)), rate_seeds=rates,
                     P100=float(mP[min(100, Ca)]), P100_seeds=P[:, 1, min(100, Ca)].tolist())
        else:
            ex = [fit_pow(Nn, p[1], 100, Cq) for p in P]
            s.update(P={N: mean_se(P[:, 1, N]) for N in (60, 100, 200, 1000) if N <= Cq},
                     exponent=fit_pow(Nn, mP, 100, Cq), exponent_se=float(pc.se(ex)), exponent_seeds=ex)
            s['island'] = {k: mean_se([r['island'][k] for r in rr]) for k in rr[0]['island']}
            s['island_cut'] = {c: mean_se([r['island_cut'][c] for r in rr]) for c in (5, 20, 100)}
            s['sees'] = {c: {N: mean_se([r['sees'][c][N] for r in rr]) for N in rr[0]['sees'][c]} for c in pc.CUTS}
            s['prec'] = {c: {N: mean_se([r['prec'][c][N] for r in rr if np.isfinite(r['prec'][c][N])]) for N in rr[0]['prec'][c]} for c in pc.CUTS}
            s['island_strict'] = mean_se([r['island_strict'] for r in rr])
        s['miss'] = {c: {N: mean_se([r['miss'][c][N] for r in rr]) for N in T3_SNAP} for c in pc.CUTS}
        s['miss_n'] = {c: {N: int(sum(r['miss'][c]['n'][N] for r in rr)) for N in T3_SNAP} for c in pc.CUTS}
        s['pers'] = {c: {N: {a: mean_se([r['pers'][c][N][a] for r in rr]) for a in T3_AHEAD if a in rr[0]['pers'][c][N]}
                         for N in T3_SNAP} for c in pc.CUTS}
        summ[mode] = s
    save('T3', summ, **arrays)
    q = summ['quenched']; a = summ['annealed']
    print('T3: annealed rate %.4f +- %.4f, P(100) %.2e; quenched P %s, exponent %.3f +- %.3f, island %s'
          % (a['rate'], a['rate_se'], a['P100'], {k: '%.4f' % v[0] for k, v in q['P'].items()}, q['exponent'], q['exponent_se'],
             {k: '%.4f' % v[0] for k, v in q['island'].items()}))
    return summ


# ============================================================================ T4, T7
M_LIST = [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 0]          # 0 = fresh kick (annealed)


def fit_rate(Ms, means, ses):
    """share = A exp(-r M) over the M whose mean exceeds 3 SE (weighted fit of ln mean)."""
    Ms = np.asarray(Ms, float); means = np.asarray(means); ses = np.asarray(ses)
    k = (means > 3 * ses) & (means > 0) & (Ms > 0)
    if k.sum() < 2:
        return np.nan, np.nan, k
    w = (means[k] / np.maximum(ses[k], 1e-30)) ** 2
    s = np.polyfit(Ms[k], np.log(means[k]), 1, w=np.sqrt(w))
    return -s[0], float(np.exp(s[1])), k


def sweep_summary(R, Ms, seeds, boot=2000, rs_seed=7):
    """Means, SEs, fit and bootstrap over seeds for one (g, lc) sweep."""
    S = np.full((len(Ms), len(seeds)), np.nan)
    lam = np.full(len(seeds), np.nan)
    rows = []
    for mi, M in enumerate(Ms):
        for si, s in enumerate(seeds):
            r = [x for x in R if x['M'] == M and x['seed'] == s]
            if r:
                S[mi, si] = r[0]['share']
                if M == 0: lam[si] = r[0]['lam']
        a = [x for x in R if x['M'] == M]
        rows.append(dict(M=M, share=mean_se([x['share'] for x in a]), share_100=mean_se([x['share_100'] for x in a]),
                         p60=mean_se([x['p60'] for x in a]), pend=mean_se([x['pend'] for x in a]),
                         nreg=mean_se([x['nreg'] for x in a]), nreg4=mean_se([x['nreg4'] for x in a]), mean_area4=mean_se([x['mean_area4'] for x in a]),
                         mean_area=mean_se([x['mean_area'] for x in a])))
    Mpos = [M for M in Ms if M > 0]
    ip = [i for i, M in enumerate(Ms) if M > 0]
    mean = np.nanmean(S, axis=1); sev = pc.se(S, axis=1)
    r, A, used = fit_rate(Mpos, mean[ip], sev[ip])
    lam_m = float(np.nanmean(lam)) if np.isfinite(lam).any() else np.nan
    gone = next((M for M, mu, s in zip(Mpos, mean[ip], sev[ip]) if mu < 3 * s), None)
    rs = np.random.RandomState(rs_seed)
    rb = []; lb = []; qb = []
    for b in range(boot):
        J = rs.randint(0, len(seeds), len(seeds))
        Sb = S[:, J]
        mb = np.nanmean(Sb, axis=1); sb = pc.se(Sb, axis=1)
        rr, _, _ = fit_rate(Mpos, mb[ip], sb[ip])
        lm = np.nanmean(lam[J]) if np.isfinite(lam).any() else np.nan
        rb.append(rr); lb.append(lm); qb.append(rr / lm if lm else np.nan)

    def ci(v):
        v = np.asarray(v, float); v = v[np.isfinite(v)]
        return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))] if v.size else [np.nan, np.nan]
    return dict(rows=rows, r=r, A=A, used=[M for M, u in zip(Mpos, used) if u], lam=lam_m, r_over_lam=r / lam_m,
                r_ci=ci(rb), lam_ci=ci(lb), ratio_ci=ci(qb), first_gone=gone,
                shares=S.tolist(), lam_seeds=lam.tolist())


def stable_product_chance(g, Mmax=16, n=2_000_000, seed=0, rs_seed=11):
    kk = pc.kicks('annealed', seed, 200, g=g)
    sl = (np.roll(kk, -1, axis=1) - kk).ravel()
    rs = np.random.RandomState(rs_seed)
    a = np.ones(n); b = np.zeros(n); c = np.zeros(n); d = np.ones(n)
    out = []
    for M in range(1, Mmax + 1):
        f = sl[rs.randint(0, sl.size, n)]
        g1 = 1 + pc.TAU * f
        a, b, c, d = g1 * a + pc.TAU * c, g1 * b + pc.TAU * d, f * a + c, f * b + d
        out.append(float(np.mean(np.abs(a + d) < 2)))
    return out


def t4():
    C = 100 if CHECK else 400
    W = (C // 4, C // 2, C)
    Ms = [1, 2, 4, 0] if CHECK else M_LIST
    s1 = range(2) if CHECK else range(20)
    s2 = range(2) if CHECK else range(10)
    jobs = [dict(seed=s, M=M, g=1.0, lc=pc.LC, K=pc.KDEF, step=4, C=C, windows=W) for M in Ms for s in s1]
    jobs += [dict(seed=s, M=M, g=2.0, lc=pc.LC, K=pc.KDEF, step=4, C=C, windows=W) for M in Ms for s in s2]
    jobs += [dict(seed=0, M=M, g=1.0, lc=pc.LC, K=pc.KDEF, step=2, C=C, windows=W, keep=True, tag='map') for M in (1, 2, 4, 8)]
    R = pool_map(mjob, jobs, 'T4')
    maps = {r['M']: r['mask'] for r in R if 'mask' in r}
    R = [r for r in R if 'mask' not in r]
    out = {}
    for g, seeds in ((1.0, list(s1)), (2.0, list(s2))):
        out['g%g' % g] = sweep_summary([r for r in R if r['g'] == g], Ms, seeds)
    out['product'] = {'g1': stable_product_chance(1.0), 'g2': stable_product_chance(2.0)}
    out['cycles'] = C; out['Ms'] = Ms
    arr = {'map_M%d' % M: m for M, m in maps.items()}
    arr['ple_g1_M1'] = np.array([r['ple'] for r in R if r['g'] == 1 and r['M'] == 1])
    arr['ple_g1_Minf'] = np.array([r['ple'] for r in R if r['g'] == 1 and r['M'] == 0])
    save('T4', out, **arr)
    for k in ('g1', 'g2'):
        o = out[k]
        print('T4 %s: r %.3f %s, A %.4f, lam %.4f, r/lam %.2f, gone at M=%s, shares %s' % (
            k, o['r'], o['r_ci'], o['A'], o['lam'], o['r_over_lam'], o['first_gone'],
            ['%d:%.4f' % (row['M'], 100 * row['share'][0]) for row in o['rows']]))
    print('T4 product:', ['%.3f' % v for v in out['product']['g1']])
    return out


def t7():
    C = 100 if CHECK else 400
    W = (C // 4, C // 2, C)
    Ms = [1, 2, 4, 0] if CHECK else [1, 2, 3, 4, 5, 6, 8, 10, 0]
    seeds = list(range(2)) if CHECK else list(range(10))
    sets = [('g', g, pc.LC) for g in (0.5, 0.75, 1, 1.5, 2, 3)] + [('lc', 1.0, lc) for lc in (0.025, 0.1)]
    Ks = {}
    for kind, g, lc in sets:
        if lc not in Ks:
            d1 = kick_only(lc, 1.0, range(200))
            s1 = float(np.sqrt(np.mean([pc.a_rms(dp) ** 2 for dp in d1])))
            d0 = kick_only(pc.LC, pc.KDEF, range(200))
            s0 = float(np.sqrt(np.mean([pc.a_rms(dp) ** 2 for dp in d0])))
            Ks[lc] = s0 / s1
    jobs = [dict(seed=s, M=M, g=g, lc=lc, K=Ks[lc], step=4, C=C, windows=W) for kind, g, lc in sets for M in Ms for s in seeds]
    R = pool_map(mjob, jobs, 'T7')
    out = dict(cycles=C, Ms=Ms, seeds=seeds, sets=[])
    for kind, g, lc in sets:
        sub = [r for r in R if r['g'] == g and r['lc'] == lc]
        s = sweep_summary(sub, Ms, seeds)
        s.update(kind=kind, g=g, lc=lc, K=Ks[lc], a_rms=g * 0.3704)
        out['sets'].append(s)
        print('T7 %s g=%g lc=%g: r %.3f %s lam %.4f r/lam %.2f %s' % (kind, g, lc, s['r'], np.round(s['r_ci'], 3),
                                                                  s['lam'], s['r_over_lam'], np.round(s['ratio_ci'], 2)))
    save('T7', out, **t7_arrays(out))
    return out


def t7_arrays(out):
    """T7's per-seed numbers as arrays [run, M, seed] (runs in the order of out['sets']; M = 0 is the fresh kick)."""
    S = out['sets']
    return dict(Ms=np.array(out['Ms']), seeds=np.array(out['seeds']),
                g=np.array([s['g'] for s in S]), lc=np.array([s['lc'] for s in S]),
                a_rms=np.array([s['a_rms'] for s in S]),
                share=np.array([s['shares'] for s in S], float),          # island share (strict test 200->400 at 400 cycles)
                lam_seeds=np.array([s['lam_seeds'] for s in S], float),
                r=np.array([s['r'] for s in S]), A=np.array([s['A'] for s in S]),
                lam=np.array([s['lam'] for s in S]), r_over_lam=np.array([s['r_over_lam'] for s in S]),
                r_ci=np.array([s['r_ci'] for s in S]), ratio_ci=np.array([s['ratio_ci'] for s in S]))


# ============================================================================ main
if __name__ == '__main__':
    args = sys.argv[1:]
    CHECK = '--check' in args
    args = [a for a in args if a != '--check']
    what = args[0] if args else 'all'
    T = {}
    todo = ['checks', 't1', 't2', 't3', 't4', 't7', 't5'] if what == 'all' else [what]
    for w in todo:
        t = time.time()
        if w == 't5':
            import p3_t5
            p3_t5.CHECK = CHECK
            p3_t5.t5()
        else:
            globals()[w]()
        T[w] = time.time() - t
        print('%s: %.1f min' % (w, T[w] / 60), flush=True)
    fn = os.path.join(DATA, 'runtimes%s.json' % ('_check' if CHECK else ''))
    old = json.load(open(fn)) if os.path.exists(fn) else {}
    old.update(T)
    json.dump(old, open(fn, 'w'), indent=1)
