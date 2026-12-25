"""
a10_growth -- A10: algebraic or exponential stretching (CLAUDE_CODE_A10_PROMPT.md).

The Python twin of the kd3_a10_* block of stage3/matlab/kick_drift_stage3.m: the same rays,
the same definitions, the same figures (one panel each, PNG + CSV) and the same checks.
Status: untested; the only check was `python -m py_compile`.

Free flight alone has the stability matrix [1 N*Tau; 0 1] (M_N = J_N ... J_1 with every kick
zero), whose stretch S_drift(N) = (sqrt(4 + (N Tau)^2) + N Tau) / 2 grows like N (shear);
a chaotic ray grows like e^(lambda N). Per medium (annealed, quenched, cosine) and per ray:

  (a) percentiles of ln S per cycle and the mean
  (b) shares with S_N <= m * S_drift(N) (m in --drift-mult) and with S_N <= 2, and their
      decay rates (slope of ln share over --rate-win, zeros skipped); the first also against
      chance: products of independent random Jacobians with the slopes of the same kicks (the
      draws are numpy's, not MATLAB's, so the chance shares agree only within their sampling error)
  (c) finite-time exponents ln S_N / N at --hist-n on edges -0.05:0.005:0.40
  (d) per-ray least-squares fits over --fit: ln S = c1 + lambda N (rssE) and ln S = c2 + p ln N
      (rssA); classes bounded / free-flight-like / exponential / unclear from p and lambda
      (classify_rule; rssE, rssA kept, not used); shares for p_max = 1.5, 2, 3 and --p-max
  (e) quenched and cosine: fixed points of the frozen kick at y = row0
  (f) annealed: P7's branch chance against u = ln S - ln S_drift(t), from the MATLAB run files;
      halfway u from halfway() on u + c0, c0 = mean ln S_drift(12..24)

ln S of every ray comes from <runs>/<mode>_seed<k>.mat (tr.lnS, MATLAB -v7.3 = HDF5, read with
h5py) when that file holds at least --cycles + 1 columns and the rays of --tracer-dx; otherwise
the rays are simulated here with the MATLAB kicks. h5py is needed only for loading and for (f);
without it everything is simulated and (f) is skipped with the reason.

Run from stage3/ (the folder that holds kdpy/):

    python -m kdpy.a10_growth
    python -m kdpy.a10_growth --runs ../figures_stage3/runs --out figures_stage3/python_a10
    python -m kdpy.a10_growth --modes annealed --seeds 0 --cycles 20 --no-figures

--njit must equal the MATLAB run's S3.PHYS.nJit (2 x nJit dot-jitter uniforms per cycle; the
default -1 takes kdpy's 25,600, i.e. SHOW_LOW_STRETCH_DOTS = true with a 12-px pitch), or the
annealed kicks differ from MATLAB's.
"""
import argparse
import csv
import os
import textwrap
import time
import warnings

import numpy as np

from . import engine as E

MODES_ALL = ('annealed', 'quenched', 'cosine')
CLASS_NAMES = ['bounded', 'free-flight-like', 'exponential', 'unclear']   # codes 1..4

# MATLAB kd3_palette (not kdpy.plots: its green differs)
BLUE, ORANGE, GREEN = '#257de0', '#f47230', '#1b9e77'
INK, INK2, GRAY, GRID = '#191919', '#666666', '#9c9c9c', '#e6e6e6'
MODE_COL = {'annealed': BLUE, 'quenched': ORANGE, 'cosine': GREEN}
CLASS_COL = [GREEN, ORANGE, BLUE, GRAY]
STEPS = ['#9ecae1', '#6baed6', '#4292c6', '#2171b5', '#08519c', '#08306b']
SPREAD_ALPHA = 0.18


# ------------------------------------------------------------------------- settings
def _ints(s):
    """'0-4' -> [0, 1, 2, 3, 4]; '0,2,5' -> [0, 2, 5]"""
    out = []
    for part in str(s).split(','):
        part = part.strip()
        if not part:
            continue
        if '-' in part:
            a, b = part.split('-', 1)
            out += list(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return out


def _floats(s):
    return [float(v) for v in str(s).split(',') if v.strip()]


def parse_args(argv=None):
    p = argparse.ArgumentParser(description='A10: algebraic or exponential stretching (Stage 3).')
    p.add_argument('--runs', default=os.path.join('figures_stage3', 'runs'),
                   help='folder of the MATLAB run files <mode>_seed<k>.mat')
    p.add_argument('--out', default=os.path.join('figures_stage3', 'python_a10'), help='output folder')
    p.add_argument('--modes', default='annealed,quenched,cosine')
    p.add_argument('--seeds', default='0-4', help='cosine uses the first seed only')
    p.add_argument('--cycles', type=int, default=60, help='S3.A10_CYCLES')
    p.add_argument('--tracer-dx', type=int, default=4, help='S3.TRACER_DX')
    p.add_argument('--k-std', type=float, default=0.5, help='K_STD (cosine amplitude)')
    p.add_argument('--njit', type=int, default=-1, help='S3.PHYS.nJit; -1 = kdpy np_dots (25,600)')
    p.add_argument('--kappa-kicks', type=int, default=60, help='S3.KAPPA_KICKS (only sets how many kicks are drawn)')
    p.add_argument('--p8-cycle', type=int, default=5, help='S3.P8.CYCLE (as above)')
    p.add_argument('--thresholds', default='1.5,2,3', help='S3.THRESHOLDS of the run files')
    p.add_argument('--widths', default='2,4,8', help='S3.WIDTHS of the run files')
    p.add_argument('--band-rows', default='1,5,15,47', help='S3.BAND_ROWS (line definitions need 1)')
    p.add_argument('--nsub', type=int, default=20, help='S3.NSUB')
    p.add_argument('--p7-min', type=int, default=100, help='S3.P7_MIN')
    p.add_argument('--pct', default='1,5,10,25,50,75,90', help='S3.A10_PCT')
    p.add_argument('--drift-mult', default='1,2', help='S3.A10_DRIFT_MULT')
    p.add_argument('--rm-samples', type=int, default=400000, help='S3.RM_SAMPLES (chance: random products per seed)')
    p.add_argument('--rm-seed', type=int, default=7, help='S3.RM_SEED')
    p.add_argument('--hist-n', default='5,10,20,40,60', help='S3.A10_HIST_N')
    p.add_argument('--fit', default='20,60', help='S3.A10_FIT')
    p.add_argument('--rate-win', default='20,60', help='S3.A10_RATE_WIN')
    p.add_argument('--p-max', type=float, default=2.0, help='S3.A10_P_MAX: fitted p above it = exponential')
    p.add_argument('--p-flat', type=float, default=0.3, help='S3.A10_P_FLAT')
    p.add_argument('--bounded-s', type=float, default=4.0, help='S3.A10_BOUNDED_S')
    p.add_argument('--lam-min', type=float, default=0.02, help='S3.A10_LAM_MIN')
    p.add_argument('--dpi', type=int, default=200)
    p.add_argument('--figs', default='', help='comma-separated name prefixes (default: every A10 figure)')
    p.add_argument('--no-figures', action='store_true')
    a = p.parse_args(argv)
    cfg = argparse.Namespace(
        runs=a.runs, out=a.out, modes=[m.strip() for m in a.modes.split(',') if m.strip()],
        seeds=_ints(a.seeds), cycles=a.cycles, tracer_dx=a.tracer_dx, k_std=a.k_std, njit=a.njit,
        kappa_kicks=a.kappa_kicks, p8_cycle=a.p8_cycle, thresholds=_floats(a.thresholds),
        widths=[int(v) for v in _floats(a.widths)], band_rows=_ints(a.band_rows), nsub=a.nsub,
        p7_min=a.p7_min, pct=_floats(a.pct), drift_mult=_floats(a.drift_mult),
        rm_samples=a.rm_samples, rm_seed=a.rm_seed,
        hist_n=_ints(a.hist_n), fit=_ints(a.fit), rate_win=_ints(a.rate_win), p_max=a.p_max,
        p_flat=a.p_flat, bounded_s=a.bounded_s, lam_min=a.lam_min, dpi=a.dpi,
        figs=[f.strip() for f in a.figs.split(',') if f.strip()], no_figures=a.no_figures)
    validate(cfg)
    return cfg


def validate(cfg):
    """the checks of kd3_a10_validate"""
    if not cfg.modes:
        raise SystemExit('A10: --modes is empty')
    for m in cfg.modes:
        if m not in MODES_ALL:
            raise SystemExit('A10: unknown mode %r (annealed, quenched, cosine)' % m)
    if not cfg.seeds:
        raise SystemExit('A10: --seeds is empty')
    C = cfg.cycles
    for name in ('fit', 'rate_win'):
        w = getattr(cfg, name)
        if len(w) != 2 or w[0] < 1 or w[1] > C or w[1] - w[0] < 2:
            raise SystemExit('A10: --%s must be a,b with 1 <= a, b <= --cycles (%d) and at least 3 cycles'
                             % (name.replace('_', '-'), C))
    if any(n < 1 or n > C for n in cfg.hist_n):
        raise SystemExit('A10: every --hist-n must lie in 1..--cycles (%d)' % C)
    if any(m <= 0 for m in cfg.drift_mult):
        raise SystemExit('A10: --drift-mult must be positive')
    if cfg.rm_samples < 1:
        raise SystemExit('A10: --rm-samples must be positive')
    if any(q <= 0 or q >= 100 for q in cfg.pct):
        raise SystemExit('A10: --pct must lie between 0 and 100')
    if not cfg.p_max > cfg.p_flat:
        raise SystemExit('A10: --p-max must be larger than --p-flat')


def params(cfg, mode='annealed', seed=0):
    prm = E.Params(cycles=cfg.cycles, mode=mode, seed=seed, K_STD=cfg.k_std)
    prm.njit = prm.np_dots if cfg.njit < 0 else cfg.njit
    return prm


# ------------------------------------------------------------------------- small helpers
def sdrift(N, Tau):
    """stretch of free flight over time N (any real N >= 0): largest singular value of [1 N*Tau; 0 1]"""
    N = np.asarray(N, float)
    return (np.sqrt(4 + (N * Tau) ** 2) + N * Tau) / 2


def slope(t, y):
    """least-squares slope over the finite points (at least 3), as kd3_slope"""
    t = np.asarray(t, float).ravel(); y = np.asarray(y, float).ravel()
    ok = np.isfinite(t) & np.isfinite(y)
    if ok.sum() < 3:
        return np.nan
    t = t[ok]; y = y[ok]
    tm = t - t.mean(); den = np.sum(tm ** 2)
    return np.nan if den == 0 else float(np.sum(tm * (y - y.mean())) / den)


def decay(t, y):
    """-slope of ln y over the points with y > 0 (at least 3), as kd3_decay"""
    t = np.asarray(t, float).ravel(); y = np.asarray(y, float).ravel()
    ok = np.isfinite(y) & (y > 0) & np.isfinite(t)
    if ok.sum() < 3:
        return np.nan
    return -slope(t[ok], np.log(y[ok]))


def mean_sd(v):
    """mean and sd (n - 1) over seeds, NaN ignored; sd NaN for one value (kd3_mean_sd)"""
    v = np.asarray(v, float).ravel(); v = v[np.isfinite(v)]
    if v.size == 0:
        return np.nan, np.nan
    return float(v.mean()), (float(v.std(ddof=1)) if v.size > 1 else np.nan)


def digitize(edges, v):
    """kd3_digitize = numpy.digitize for increasing edges: the number of edges <= v"""
    return np.searchsorted(np.asarray(edges, float), np.asarray(v, float), side='right')


def halfway(p, cen):
    """kd3_halfway (drafts/p6_p7.halfway), unchanged: S where the chance has fallen halfway from its
    value at cen < 1 to its floor (6 < cen < 9); linear interpolation in cen; returns exp of it"""
    p = np.asarray(p, float); cen = np.asarray(cen, float)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        P0 = np.nanmean(p[cen < 1]) if np.any(cen < 1) else np.nan
        sel = (cen > 6) & (cen < 9)
        Pf = np.nanmean(p[sel]) if np.any(sel) else np.nan
    half = 0.5 * (P0 + Pf)
    for j in range(1, p.size):
        if np.isfinite(p[j]) and p[j] <= half and np.isfinite(p[j - 1]):
            x0, x1, y0, y1 = cen[j - 1], cen[j], p[j - 1], p[j]
            return float(np.exp(x0 + (half - y0) * (x1 - x0) / (y1 - y0))) if y1 != y0 else float(np.exp(x1))
    return np.nan


def in_branch(lab, t, x, w, nsub):
    """kd3_in_branch: the moment and strip of each (t, x), or a neighbouring strip, lies in a branch
    of the label map lab (moment x strip). MATLAB's round (half away from zero; t >= 0 here)."""
    T, nb = lab.shape
    hit = np.zeros(np.size(t), bool)
    if T == 0 or nb == 0 or np.size(t) == 0:
        return hit
    ti = np.clip(np.floor(np.asarray(t, float) * nsub + 0.5).astype(np.int64), 0, T - 1)
    xb = np.mod(np.floor(np.asarray(x, float) / w).astype(np.int64), nb)
    for dx in (0, -1, 1):
        hit |= lab[ti, np.mod(xb + dx, nb)] > 0
    return hit


def big(n):
    return '{:,}'.format(int(round(n)))


def seeds_text(sd):
    sd = list(sd)
    if len(sd) == 1:
        return 'seed %d' % sd[0]
    if all(b - a == 1 for a, b in zip(sd[:-1], sd[1:])):
        return 'seeds %d-%d' % (sd[0], sd[-1])
    return 'seeds ' + ', '.join(str(s) for s in sd)


def tkey(thr):
    return 'thr%02d' % int(round(10 * float(thr)))


# ------------------------------------------------------------------------- kicks and rays
def kicks(mode, seed, C, cfg, prm):
    """kd3_a10_kicks = s2_kicks with Ck = max(C, KAPPA_KICKS, P8.CYCLE): rng(seed, 'twister'); the
    frozen kick first (quenched); per cycle the kick (annealed), then 2 x nJit jitter uniforms.
    Returns the first C kicks (later draws do not change them)."""
    Ck = max(C, cfg.kappa_kicks, cfg.p8_cycle)
    rs = E.matlab_stream(seed)
    frozen = dcos = None
    if mode == 'quenched':
        frozen = prm.K * E.randpot1d_four(prm.cf_x, rs)
    elif mode == 'cosine':
        x = np.arange(prm.cols)
        dcos = (prm.K_STD * prm.cols / (2 * np.pi * prm.Tau)) * np.sin(2 * np.pi * x / prm.cols)
    out = []
    for _ in range(Ck):
        if mode == 'annealed':
            out.append(prm.K * E.randpot1d_four(prm.cf_x, rs))
        else:
            out.append(frozen if mode == 'quenched' else dcos)
        if prm.njit > 0:
            rs.random_sample(prm.njit); rs.random_sample(prm.njit)
    return out[:C]


def frozen_kick(mode, seed, cfg, prm):
    """kk{1} of a quenched or cosine run"""
    return kicks(mode, seed, 1, argparse.Namespace(kappa_kicks=1, p8_cycle=1), prm)[0]


def ray_grid(cfg, prm):
    """kd3_tracers' rays: every TRACER_DX px over the frame, x fastest"""
    ys, xs = np.mgrid[0:prm.rows:cfg.tracer_dx, 0:prm.rows:cfg.tracer_dx].astype(float)
    return xs.ravel(), ys.ravel()


def tracers(kk, C, cfg, prm, dtype=np.float32):
    """kd3_a10_tracers: stability matrix = I at cycle 0, stepped with the map; kept: ln S of every
    ray per cycle (column N = cycle N), in dtype"""
    xs, ys = ray_grid(cfg, prm)
    st = E.new_state(xs, ys)
    lnS = np.zeros((xs.size, C + 1), dtype)
    for N in range(1, C + 1):
        E.step(st, kk[N - 1], prm.Tau, prm.row0)
        lnS[:, N] = np.log(E.sigma_max(st['a'], st['b'], st['c'], st['d']))
    return lnS


def zero_kick(cfg, prm):
    """check 1: every kick zero for 10 cycles; max |S_N - S_drift(N)| over rays and cycles 0-10"""
    kk = [np.zeros(prm.cols)] * 10
    lnS = tracers(kk, 10, cfg, prm, np.float64)
    return float(np.max(np.abs(np.exp(lnS) - sdrift(np.arange(11), prm.Tau)[None, :]))), lnS.shape[0]


# ------------------------------------------------------------------------- MATLAB -v7.3 files
def _h5py():
    try:
        import h5py
        return h5py
    except ImportError:
        return None


def _mclass(obj):
    c = obj.attrs.get('MATLAB_class', b'')
    return c.decode() if isinstance(c, bytes) else str(c)


def h5_read(f, obj):
    """A MATLAB -v7.3 object as Python: struct -> dict, cell or struct-array field -> object array
    (MATLAB's shape), numeric -> array (MATLAB's shape), char -> str, logical -> bool, empty -> zeros(0)."""
    h5py = _h5py()
    if isinstance(obj, h5py.Group):
        return {k: h5_read(f, obj[k]) for k in obj.keys()}
    if obj.attrs.get('MATLAB_empty', 0):
        return np.zeros(0)
    data = obj[()]
    if obj.dtype == h5py.ref_dtype or (data.dtype == object):
        out = np.empty(data.shape, object)
        for idx in np.ndindex(data.shape):
            out[idx] = h5_read(f, f[data[idx]])
        return out.T
    mc = _mclass(obj)
    if mc == 'char':
        return ''.join(chr(c) for c in np.asarray(data).ravel(order='F'))
    data = np.asarray(data).T
    if mc == 'logical':
        data = data.astype(bool)
    return data


def h5_scalar(f, name):
    return float(np.asarray(f[name][()]).ravel()[0])


def load_lnS(fn, C, n):
    """tr.lnS of a run file when it has >= C + 1 columns and n rays; (lnS float64 or None, why)"""
    h5py = _h5py()
    if not os.path.isfile(fn):
        return None, 'no run file'
    if h5py is None:
        return None, 'h5py not installed'
    try:
        with h5py.File(fn, 'r') as f:
            if 'tr' not in f:
                return None, 'the run file holds no tr'
            if 'lnS' not in f['tr']:
                return None, 'the run file has no tr.lnS'
            d = f['tr']['lnS']                       # HDF5 shape (cycles + 1, rays): MATLAB's transposed
            if d.shape[0] < C + 1:
                return None, 'tr.lnS holds %d cycles, A10 needs %d' % (d.shape[0] - 1, C)
            if d.shape[1] != n:
                return None, 'tr.lnS has %d rays, --tracer-dx gives %d' % (d.shape[1], n)
            return np.asarray(d[:C + 1, :], np.float64).T.copy(), ''
    except OSError as err:
        return None, 'not readable as MATLAB -v7.3 (%s)' % err


def get_lnS(fn, mode, seed, cfg, prm):
    """kd3_a10_lnS: (lnS float64 rays x (C + 1), how, loaded)"""
    C = cfg.cycles
    n = len(range(0, prm.rows, cfg.tracer_dx)) ** 2
    lnS, why = load_lnS(fn, C, n)
    if lnS is not None:
        return lnS, 'loaded tr.lnS from %s' % fn, True
    kk = kicks(mode, seed, C, cfg, prm)
    return tracers(kk, C, cfg, prm).astype(np.float64), 'simulated (%s)' % why, False


def loader_check(lnS, cfg, prm):
    """check 3: 20 cycles of annealed seed 0 simulated now against the loaded tr.lnS"""
    C = min(20, lnS.shape[1] - 1)
    l2 = tracers(kicks('annealed', 0, C, cfg, params(cfg, 'annealed', 0)), C, cfg, prm)
    return float(np.max(np.abs(l2.astype(np.float64) - lnS[:, :C + 1])))


# ------------------------------------------------------------------------- A10 per seed
def fits(Y, Ns):
    """closed-form least squares per row of Y (rays x cycles Ns): y = c1 + lam N (rssE) and
    y = c2 + p ln N (rssA); ymax = max y over Ns"""
    Ns = np.asarray(Ns, float)
    Yc = Y - Y.mean(axis=1, keepdims=True)
    syy = np.sum(Yc ** 2, axis=1)
    xe = Ns - Ns.mean(); sxxE = np.sum(xe ** 2)
    la = np.log(Ns); xa = la - la.mean(); sxxA = np.sum(xa ** 2)
    sxyE = Yc @ xe; sxyA = Yc @ xa
    lam = sxyE / sxxE; p = sxyA / sxxA
    rssE = np.maximum(syy - sxyE ** 2 / sxxE, 0)
    rssA = np.maximum(syy - sxyA ** 2 / sxxA, 0)
    return lam, p, rssE, rssA, Y.max(axis=1)


def classify_rule(lam, p, ymax, cfg, pmax=None):
    """kd3_a10_rule: class from p (fitted slope of ln S against ln N; free flight p ~ 1, exponential
    growth lambda N has p ~ lambda N) and lambda; residuals are not used. Disjoint sets:
    1 bounded (p < p_flat and max ln S < ln bounded_s), 2 free-flight-like (p_flat <= p <= pmax),
    3 exponential (p > pmax and lam > lam_min), 4 unclear (the rest, NaN included).
    pmax: --p-max by default."""
    pmax = cfg.p_max if pmax is None else pmax
    c = np.full(np.size(lam), 4, np.int8)
    with np.errstate(invalid='ignore'):
        ex = (p > pmax) & (lam > cfg.lam_min)
        ff = (p >= cfg.p_flat) & (p <= pmax)
        bo = (p < cfg.p_flat) & (ymax < np.log(cfg.bounded_s))
    c[ex] = 3; c[ff] = 2; c[bo] = 1
    return c


def classify(Y, Ns, cfg, pmax=None):
    lam, p, _, _, ymax = fits(Y, Ns)
    return classify_rule(lam, p, ymax, cfg, pmax)


def noise_check(cfg):
    """kd3_a10_noise_check: the classifier on 20,000 random walks (ln S_0 = 0, normal steps, mean 0.15,
    variance 0.164) -> share called exponential, and on 20,000 rays ln(N/4 + 1) + 0.15 sin(1.3 N + phase),
    phase uniform in [0, 2 pi) -> share called free-flight-like. Own generator (numpy default_rng(10)):
    the draws differ from MATLAB's, so the shares differ slightly."""
    rg = np.random.default_rng(10)
    nr, Nmax = 20000, cfg.fit[1]
    Nf = np.arange(cfg.fit[0], cfg.fit[1] + 1); N = np.arange(Nmax + 1)
    Y = np.hstack([np.zeros((nr, 1)), np.cumsum(0.15 + np.sqrt(0.164) * rg.standard_normal((nr, Nmax)), axis=1)])
    e = float(np.mean(classify(Y[:, Nf], Nf, cfg) == 3))
    ph = 2 * np.pi * rg.random((nr, 1))
    Y = np.log(N / 4 + 1)[None, :] + 0.15 * np.sin(1.3 * N[None, :] + ph)
    f = float(np.mean(classify(Y[:, Nf], Nf, cfg) == 2))
    return [e, f]


def fixed_points(dp, prm):
    """kd3_a10_fixed_points: zero crossings of a repeating kick at y = row0, on the segment
    [i, i + 1) the map uses (crossing when dp[i], dp[i+1] have opposite signs, or dp[i] = 0 and
    dp[i+1] != 0); a = dp[i+1] - dp[i]; elliptic iff -4 < Tau a < 0. n_total = sign changes of dp
    round the frame with zeros dropped (independent count)."""
    dp = np.asarray(dp, float).ravel()
    s = dp; t = np.roll(dp, -1)
    k = np.flatnonzero((s * t < 0) | ((s == 0) & (t != 0)))
    a = t[k] - s[k]
    x = k - s[k] / a
    ta = prm.Tau * a
    ell = (ta > -4) & (ta < 0)
    sg = np.sign(dp); sg = sg[sg != 0]
    nt = int(np.count_nonzero(sg != np.roll(sg, -1))) if sg.size > 1 else 0
    return dict(x=x, a=a, tau_a=ta, elliptic=ell, row0=prm.row0, n_ell=int(ell.sum()),
                n_hyp=int((~ell).sum()), n_total=nt)


def chance(kk, lc, cfg, prm):
    """kd3_a10_chance: shares with ln S <= lc for products of independent random Jacobians whose slopes
    are drawn from every pixel of the kicks kk. lc: ln of the cut, multiples x (C + 1). Annealed kicks
    have no memory, so the rays should agree there (a check); quenched and cosine repeat one kick, so
    a difference there comes from the repetition."""
    sl = np.concatenate([np.roll(k, -1) - k for k in kk])
    rng = np.random.default_rng(cfg.rm_seed); M = cfg.rm_samples; Tau = prm.Tau
    a = np.ones(M); b = np.zeros(M); c = np.zeros(M); d = np.ones(M)
    sh = (lc >= 0).astype(float)                         # cycle 0: S = 1; the other columns follow
    for N in range(1, lc.shape[1]):
        f = rng.choice(sl, M); g = 1 + Tau * f
        a, b, c, d = g * a + Tau * c, g * b + Tau * d, f * a + c, f * b + d
        sh[:, N] = np.mean(np.log(E.sigma_max(a, b, c, d))[None, :] <= lc[:, N, None], axis=1)
    return sh


def seed_a10(lnS, mode, seed, cfg, prm):
    """kd3_a10_seed: parts (a)-(e) for one (mode, seed); lnS rays x (C + 1), column N = cycle N"""
    lnS = np.asarray(lnS, np.float64)
    n, C1 = lnS.shape; C = C1 - 1; N = np.arange(C1)
    ld = np.log(sdrift(N, prm.Tau))
    P = dict(mode=mode, seed=seed, C=C, n=n, N=N, ld=ld, g0=np.arange(0, prm.rows, cfg.tracer_dx))
    # (a)
    pc = np.asarray(cfg.pct, float) / 100
    P['pct'] = np.quantile(lnS, pc, axis=0)                  # numpy linear = kd3_quantile
    P['mean'] = lnS.mean(axis=0)
    # (b)
    mu = np.asarray(cfg.drift_mult, float)
    P['mult'] = mu
    P['share_drift'] = np.stack([np.mean(lnS <= np.log(m) + ld[None, :], axis=0) for m in mu])
    P['share2'] = np.mean(lnS <= np.log(2), axis=0)
    P['share_rm'] = chance(kicks(mode, seed, C, cfg, prm), np.log(mu)[:, None] + ld[None, :], cfg, prm)
    # (c)
    HN = np.asarray(cfg.hist_n, int)
    edges = np.arange(-10, 81) * 0.005; nb = edges.size - 1
    P['hist_N'] = HN; P['edges'] = edges
    P['hist'] = np.zeros((HN.size, nb)); P['hist_out'] = np.zeros((HN.size, 2)); P['med_ftle'] = np.zeros(HN.size)
    for i, h in enumerate(HN):
        v = lnS[:, h] / h
        k = digitize(edges, v) - 1
        ok = (k >= 0) & (k < nb)
        P['hist'][i] = np.bincount(k[ok], minlength=nb)
        P['hist_out'][i] = [np.count_nonzero(k < 0), np.count_nonzero(k >= nb)]
        P['med_ftle'][i] = np.median(v)
    # (d)
    Nf = np.arange(cfg.fit[0], cfg.fit[1] + 1)
    P['fit_win'] = np.asarray(cfg.fit)
    pm = np.unique(np.r_[1.5, 2.0, 3.0, cfg.p_max])
    P['pmax'] = pm
    jm = int(np.flatnonzero(np.abs(pm - cfg.p_max) < 1e-12)[0])
    P['pmax_main'] = jm
    lam, pp, rE, rA, ym = fits(lnS[:, Nf], Nf)
    P['class_n'] = np.zeros((4, pm.size))
    for j, m in enumerate(pm):
        c = classify_rule(lam, pp, ym, cfg, m)
        P['class_n'][:, j] = np.bincount(c - 1, minlength=4)
        if j == jm:
            cm = c
    P['class_share'] = P['class_n'] / n
    med = lambda v, k: float(np.median(v[cm == k])) if np.any(cm == k) else np.nan
    P['class_lam_med'] = np.array([med(lam, k) for k in range(1, 5)])
    P['class_p_med'] = np.array([med(pp, k) for k in range(1, 5)])
    P['class_rssE_med'] = np.array([med(rE, k) for k in range(1, 5)])
    P['class_rssA_med'] = np.array([med(rA, k) for k in range(1, 5)])
    P['class_E_better'] = np.array([float(np.mean(rE[cm == k] < rA[cm == k])) if np.any(cm == k) else np.nan
                                    for k in range(1, 5)])
    P['E_better'] = float(np.mean(rE < rA))     # all rays: the exponential fit has the smaller residual
    first = seed == cfg.seeds[0]
    P['map'] = cm if first else None
    P['map_fit'] = np.column_stack([lam, pp, rE, rA]).astype(np.float32) if first else None
    # (e)
    P['fp'] = fixed_points(frozen_kick(mode, seed, cfg, prm), prm) if mode in ('quenched', 'cosine') else None
    return P


def branch_seed(fn, cfg, prm):
    """kd3_a10_branch_seed: annealed (f) from a MATLAB run file holding A3's data"""
    W = np.array([[12, 18], [18, 24]], float)
    ue = np.arange(25) * 0.5 - 4; le = np.arange(21) * 0.5
    nbu, nbl, nW = ue.size - 1, le.size - 1, W.shape[0]
    f = dict(why='', keys=[], missing=[], W=W, uedges=ue, ledges=le, Cf=np.nan, n_caustics=0,
             nu=np.zeros((nW, nbu)), nl=np.zeros((nW, nbl)), hu=None, hl=None)
    h5py = _h5py()
    if not os.path.isfile(fn):
        f['why'] = 'no run file'; return f
    if h5py is None:
        f['why'] = 'h5py not installed (pip install h5py)'; return f
    want = [('band_thr20_w4', 'band'), ('line_thr20_w4', 'line')]
    defs = []
    for key, src in want:
        ok = (any(abs(t - 2.0) < 1e-9 for t in cfg.thresholds) and 4 in cfg.widths
              and (src == 'band' or 1 in cfg.band_rows))
        if ok:
            defs.append((key, src))
        else:
            f['missing'].append(key)
    if not defs:
        f['why'] = 'neither band_thr20_w4 nor line_thr20_w4 exists with these thresholds / widths'; return f
    try:
        with h5py.File(fn, 'r') as F:
            if not all(v in F for v in ('ex', 'br', 'Cf', 'nsub')) or not ('tb' in F or 'tm' in F):
                f['why'] = 'the run file holds no A3 data (ex, br, tb / tm)'; return f
            Cf = h5_scalar(F, 'Cf'); nsub = h5_scalar(F, 'nsub')
            ti = int(np.flatnonzero(np.abs(np.asarray(cfg.thresholds) - 2.0) < 1e-9)[0])
            wi = cfg.widths.index(4)
            labs = {}
            for key, src in list(defs):
                if src not in F['br']:
                    defs.remove((key, src)); f['missing'].append(key); continue
                ref = F['br'][src][()].T                 # MATLAB cell {nTH, nW, 3}
                if src == 'band' and ref.shape != (len(cfg.thresholds), len(cfg.widths), 3):
                    f['why'] = 'the run file was made with other thresholds / widths'; return f
                labs[key] = []
                for k in range(3):
                    g = F[ref[ti, wi, k]]
                    has = isinstance(g, h5py.Group) and 'lab' in g
                    labs[key].append(np.atleast_2d(h5_read(F, g['lab'])) if has else np.zeros((0, 0)))
            if nsub != cfg.nsub:
                f['why'] = 'the run file was made with another NSUB (%g)' % nsub; return f
            if not defs:
                f['why'] = 'the run file holds no branch maps for these definitions'; return f
            rec = h5_read(F, F['ex']['rec'])             # struct array ex(1..3): object array of rec
            recs = list(rec.ravel(order='F')) if rec.dtype == object else [rec]
    except OSError as err:
        f['why'] = 'not readable as MATLAB -v7.3 (%s)' % err; return f
    t, x, l, bd = [], [], [], []
    for k, r in enumerate(recs):
        r = np.atleast_2d(np.asarray(r, np.float64))
        if r.size == 0:
            continue
        m = r[:, 0] <= Cf + 1e-9
        t.append(r[m, 0]); x.append(r[m, 1]); l.append(r[m, 2]); bd.append(np.full(m.sum(), k))
    t = np.concatenate(t) if t else np.zeros(0); x = np.concatenate(x) if x else np.zeros(0)
    l = np.concatenate(l) if l else np.zeros(0); bd = np.concatenate(bd) if bd else np.zeros(0, int)
    f['Cf'] = Cf; f['n_caustics'] = t.size; f['keys'] = [k for k, _ in defs]
    u = l - np.log(sdrift(t, prm.Tau))
    iu = digitize(ue, u) - 1; okU = (iu >= 0) & (iu < nbu)
    il = digitize(le, l) - 1; okL = (il >= 0) & (il < nbl)
    sw = [(t > W[j, 0]) & (t <= W[j, 1]) for j in range(nW)]
    for j in range(nW):
        f['nu'][j] = np.bincount(iu[sw[j] & okU], minlength=nbu)
        f['nl'][j] = np.bincount(il[sw[j] & okL], minlength=nbl)
    f['hu'] = np.zeros((len(defs), nW, nbu)); f['hl'] = np.zeros((len(defs), nW, nbl))
    for di, (key, src) in enumerate(defs):
        hit = np.zeros(t.size, bool)
        for k in range(3):
            m = bd == k
            if np.any(m):
                hit[m] = in_branch(labs[key][k], t[m], x[m], 4, cfg.nsub)
        for j in range(nW):
            s = sw[j] & okU
            f['hu'][di, j] = np.bincount(iu[s], weights=hit[s].astype(float), minlength=nbu)
            s = sw[j] & okL
            f['hl'][di, j] = np.bincount(il[s], weights=hit[s].astype(float), minlength=nbl)
    return f


# ------------------------------------------------------------------------- A10 per mode
def summarize(Ps, cfg, Tau):
    """kd3_sum_a10: spread always over seeds (min-max for curves, sd for rates and shares)"""
    ns = len(Ps); p1 = Ps[0]
    o = dict(mode=p1['mode'], seeds=np.array([p['seed'] for p in Ps]), C=p1['C'], n=p1['n'], N=p1['N'],
             ld=p1['ld'], g0=p1['g0'], pct=np.asarray(cfg.pct, float), one_run=ns == 1,
             how=[p['how'] for p in Ps], loaded=np.array([p['loaded'] for p in Ps]),
             fit_win=np.asarray(cfg.fit), rate_win=np.asarray(cfg.rate_win))
    PC = np.stack([p['pct'] for p in Ps], 2)
    o['pct_mean'] = PC.mean(2); o['pct_lo'] = PC.min(2); o['pct_hi'] = PC.max(2)
    MN = np.stack([p['mean'] for p in Ps])
    o['mean_mean'] = MN.mean(0); o['mean_lo'] = MN.min(0); o['mean_hi'] = MN.max(0)
    im = np.flatnonzero(o['pct'] == 50)
    im = int(im[0]) if im.size else int(np.argmin(np.abs(o['pct'] - 50)))
    o['i_med'] = im
    Nf = np.arange(cfg.fit[0], cfg.fit[1] + 1)
    y = o['pct_mean'][im, Nf]
    o['med_lam'] = slope(Nf, y); o['med_lam_c'] = y.mean() - o['med_lam'] * Nf.mean()
    o['med_p'] = slope(np.log(Nf), y); o['med_p_c'] = y.mean() - o['med_p'] * np.log(Nf).mean()
    # growth ratio of the median [ln S(60) - ln S(30)] / [ln S(30) - ln S(15)]: 2 exponential, 1 algebraic
    gr = lambda v: (v[60] - v[30]) / (v[30] - v[15])
    o['med_ratio'] = gr(o['pct_mean'][im]) if o['C'] >= 60 else np.nan
    o['med_ratio_seed'] = np.array([gr(p['pct'][im]) if o['C'] >= 60 else np.nan for p in Ps])
    o['mult'] = p1['mult']
    SD = np.stack([p['share_drift'] for p in Ps], 2)
    o['share_drift_mean'] = SD.mean(2); o['share_drift_lo'] = SD.min(2); o['share_drift_hi'] = SD.max(2)
    S2 = np.stack([p['share2'] for p in Ps])
    o['share2_mean'] = S2.mean(0); o['share2_lo'] = S2.min(0); o['share2_hi'] = S2.max(0)
    Nr = np.arange(cfg.rate_win[0], cfg.rate_win[1] + 1)
    nm = o['mult'].size
    o['rate_drift'] = np.array([[decay(Nr, SD[m, Nr, i]) for m in range(nm)] for i in range(ns)])
    o['rate2'] = np.array([decay(Nr, S2[i, Nr]) for i in range(ns)])
    ms = [mean_sd(o['rate_drift'][:, m]) for m in range(nm)]
    o['rate_drift_m'] = np.array([v[0] for v in ms]); o['rate_drift_sd'] = np.array([v[1] for v in ms])
    o['rate2_m'], o['rate2_sd'] = mean_sd(o['rate2'])
    # against chance: share / chance per cycle (lo, hi: smallest, largest seed); win_rm: per seed, mean
    # share / mean chance over --rate-win (means first, so a cycle with a zero share still counts)
    RM = np.stack([p['share_rm'] for p in Ps], 2)
    div = lambda x, y: np.divide(x, y, out=np.full(np.shape(x), np.nan), where=y > 0)
    o['share_rm_mean'] = RM.mean(2); o['vs_rm'] = div(o['share_drift_mean'], o['share_rm_mean'])
    q = div(SD, RM); o['vs_rm_lo'] = q.min(2); o['vs_rm_hi'] = q.max(2)
    o['win_rm'] = div(SD[:, Nr].mean(1), RM[:, Nr].mean(1)).T
    o['hist_N'] = p1['hist_N']; o['edges'] = p1['edges']
    H = sum(p['hist'] for p in Ps); HO = sum(p['hist_out'] for p in Ps)
    o['dens'] = H / (ns * o['n'] * 0.005)
    o['out_share'] = HO / (ns * o['n'])
    MF = np.stack([p['med_ftle'] for p in Ps])
    o['med_ftle'] = MF; o['med_ftle_m'] = MF.mean(0); o['med_ftle_lo'] = MF.min(0); o['med_ftle_hi'] = MF.max(0)
    o['pmax'] = p1['pmax']; o['pmax_main'] = p1['pmax_main']
    CS = np.stack([p['class_share'] for p in Ps], 2)
    o['class_seed'] = CS; o['class_m'] = CS.mean(2)
    o['class_sd'] = CS.std(2, ddof=1) if ns > 1 else np.full(o['class_m'].shape, np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        for k in ('class_lam_med', 'class_p_med', 'class_rssE_med', 'class_rssA_med', 'class_E_better'):
            o[k] = np.nanmean(np.stack([p[k] for p in Ps]), 0)
    o['E_better'] = np.array([p['E_better'] for p in Ps])
    o['map'] = None; o['map_fit'] = None; o['map_seed'] = np.nan
    for p in Ps:
        if p['map'] is not None:
            o['map'] = p['map']; o['map_fit'] = p['map_fit']; o['map_seed'] = p['seed']; break
    o['fp'] = [p['fp'] for p in Ps]
    o['n_ell'] = np.array([p['fp']['n_ell'] if p['fp'] else np.nan for p in Ps], float)
    o['n_hyp'] = np.array([p['fp']['n_hyp'] if p['fp'] else np.nan for p in Ps], float)
    o['n_total'] = np.array([p['fp']['n_total'] if p['fp'] else np.nan for p in Ps], float)
    o['f'] = pool_f(Ps, cfg, Tau) if o['mode'] == 'annealed' else None
    return o


def pool_f(Ps, cfg, Tau):
    """kd3_a10_pool_f: counts and hits pooled over seeds; chance where the pooled count reaches
    P7_MIN; per window halfway ln S = ln(halfway(p_lnS)) and halfway u = ln(halfway(p_u, ucen + c0)) - c0
    with c0 = mean ln S_drift(t), t = 12..24 (halfway's start and floor levels are for ln S)"""
    ok = [('f' in p) and p['f']['why'] == '' for p in Ps]
    whys = sorted(set(p['f']['why'] for p, k in zip(Ps, ok) if not k))
    g = dict(why='', seeds=[p['seed'] for p, k in zip(Ps, ok) if k],
             seeds_missing=[p['seed'] for p, k in zip(Ps, ok) if not k], why_missing='; '.join(whys))
    if not any(ok):
        g['why'] = "no annealed run file holds A3's data: " + g['why_missing']
        return g
    F = [p['f'] for p, k in zip(Ps, ok) if k]; f1 = F[0]
    for fi in F[1:]:
        if fi['keys'] != f1['keys']:
            raise SystemExit('A10(f): the run files have different branch definitions')
    g.update(keys=f1['keys'], missing=f1['missing'], W=f1['W'], Cf=f1['Cf'], uedges=f1['uedges'],
             ledges=f1['ledges'])
    g['ucen'] = 0.5 * (g['uedges'][:-1] + g['uedges'][1:])
    g['lcen'] = 0.5 * (g['ledges'][:-1] + g['ledges'][1:])
    g['c0'] = float(np.mean(np.log(sdrift(np.arange(12, 25), Tau))))
    g['nu'] = sum(fi['nu'] for fi in F); g['nl'] = sum(fi['nl'] for fi in F)
    g['hu'] = sum(fi['hu'] for fi in F); g['hl'] = sum(fi['hl'] for fi in F)
    g['n_caustics'] = sum(fi['n_caustics'] for fi in F)
    nd, nW = len(g['keys']), g['W'].shape[0]
    g['pu'] = np.full((nd, nW, g['ucen'].size), np.nan); g['pl'] = np.full((nd, nW, g['lcen'].size), np.nan)
    for k in ('half_u', 'half_ratio', 'half_S', 'half_lnS'):
        g[k] = np.full((nd, nW), np.nan)
    for d in range(nd):
        for j in range(nW):
            pu = g['hu'][d, j] / np.maximum(g['nu'][j], 1); pu[g['nu'][j] < cfg.p7_min] = np.nan
            pl = g['hl'][d, j] / np.maximum(g['nl'][j], 1); pl[g['nl'][j] < cfg.p7_min] = np.nan
            g['pu'][d, j] = pu; g['pl'][d, j] = pl
            g['half_u'][d, j] = np.log(halfway(pu, g['ucen'] + g['c0'])) - g['c0']
            g['half_ratio'][d, j] = np.exp(g['half_u'][d, j])
            g['half_S'][d, j] = halfway(pl, g['lcen']); g['half_lnS'][d, j] = np.log(g['half_S'][d, j])
    return g


# ------------------------------------------------------------------------- checks
def ck(K, cid, what, expected, got, tol, kind, need='', note=''):
    """kd3_ck: kinds 'abs', 'le', 'info'; need -> SKIP"""
    got_a = np.atleast_1d(np.asarray(got, float)) if got is not None else np.zeros(0)
    e = 1e-9
    if need:
        st = 'SKIP'
    elif kind == 'info':
        st = 'INFO'
    elif got_a.size == 0 or np.any(np.isnan(got_a)):
        st = 'FAIL'; note = '; '.join(v for v in (note, 'not computed (NaN)') if v)
    elif kind == 'abs':
        ex = np.atleast_1d(np.asarray(expected, float))
        st = 'PASS' if got_a.size == ex.size and np.all(np.abs(got_a - ex) <= np.asarray(tol, float) + e) else 'FAIL'
    elif kind == 'le':
        st = 'PASS' if np.all(got_a <= expected + e) else 'FAIL'
    else:
        st = 'FAIL'
    num = lambda v: ' '.join('%.5g' % x for x in np.atleast_1d(np.asarray(v, float))) if v is not None and np.size(v) else ''
    exp_txt = ('<= ' + num(expected)) if kind == 'le' else (('range ' + num(expected)) if kind == 'info' else
                                                           '%s +- %s' % (num(expected), num(tol)))
    K.append(dict(check=cid, status=st, got=num(got), expected=exp_txt, what=what, source='A10',
                  note='; '.join(v for v in (need, note) if v)))
    return K


def checks(A, cfg, Z, prm):
    K = []
    ck(K, 'A10-zero-kick', 'every kick zero for 10 cycles: max over %s rays and cycles 0-10 of |S_N - S_drift(N)|'
       % big(Z['zero_n']), 0, Z['zero'], 1e-12, 'abs')
    ck(K, 'A10-drift3', 'free-flight stretch S_drift(3) at Tau = 0.5', 2, Z['sd3'], 0, 'abs',
       '' if abs(prm.Tau - 0.5) < 1e-12 else 'needs Tau = 0.5 (this run: %g)' % prm.Tau)
    for i, (c, v) in enumerate([(10, 0.08816), (20, 0.01819)]):
        need = Z['share_why'] or ('' if cfg.cycles >= c else 'needs --cycles >= %d' % c)
        ck(K, 'A10-share%d' % c, 'A10 tracer rays (%s): share with S <= 2 at cycle %d, annealed seed 0 (= CR-share%d)'
           % (Z['share_how'], c, c), v, Z['share'][i], 1e-5, 'abs', need)
    ck(K, 'A10-loader', 'annealed seed 0: max |ln S difference| between the loaded tr.lnS and 20 cycles simulated '
       'now (single precision)', 1e-4, Z['loader'], None, 'le', Z['loader_why'])
    ck(K, 'A10-classifier', 'made-up rays y = 0.15 N, y = ln S_drift(N), y = 0.1 sin N, cycles 20-60, p_max %g: '
       'classes 3 (exponential), 2 (free-flight-like), 1 (bounded)' % cfg.p_max, [3, 2, 1], Z['cls'], [0, 0, 0], 'abs')
    default = (list(cfg.fit) == [20, 60] and cfg.p_flat == 0.3 and cfg.p_max == 2 and cfg.lam_min == 0.02
               and cfg.bounded_s == 4)
    ck(K, 'A10-classifier-noise', '20,000 random walks (ln S_0 = 0, normal steps, mean 0.15, variance 0.164) and '
       '20,000 rays ln(N/4 + 1) + 0.15 sin(1.3 N + random phase), cycles %d-%d: share of the walks called exponential '
       '(>= 0.85) and of the second set called free-flight-like (>= 0.95); shares are <= 1, so this is '
       '|share - 1| <= 0.15 / 0.05' % (cfg.fit[0], cfg.fit[1]), [1, 1], Z['noise'], [0.15, 0.05], 'abs', '',
       '' if default else 'the bounds 0.85 / 0.95 are for the default classifier (fit 20-60, p_flat 0.3, p_max 2, '
       'lam_min 0.02, bounded_s 4)')
    for mo in ('quenched', 'cosine'):
        if mo not in A:
            continue
        a = A[mo]; ok = np.isfinite(a['n_total'])
        bad = a['seeds'][ok & (a['n_ell'] + a['n_hyp'] != a['n_total'])]
        note = ('elliptic + hyperbolic = all sign changes in every seed' if bad.size == 0 else
                'elliptic + hyperbolic DIFFERS from the sign changes in seeds %s' % list(bad))
        ck(K, 'A10-fixed-points-' + mo, '%s: zero crossings of the frozen kick at y = row0, summed over %s: elliptic, '
           'hyperbolic, all sign changes' % (mo, seeds_text(a['seeds'][ok])), None,
           [a['n_ell'][ok].sum(), a['n_hyp'][ok].sum(), a['n_total'][ok].sum()], None, 'info', '', note)
    for mo in MODES_ALL:
        if mo not in A:
            continue
        a = A[mo]; j1 = one(a); v = a['win_rm'][:, j1]
        ck(K, 'A10-chance-' + mo, '%s: share of rays with S_N <= %g S_drift(N) over the same share for independent '
           'random matrices, cycles %d-%d: mean, smallest and largest seed' % (mo, a['mult'][j1], *a['rate_win']), None,
           [v.mean(), v.min(), v.max()], None, 'info', '',
           'near 1 is expected: a fresh kick every cycle has no memory' if mo == 'annealed' else
           'a value away from 1 comes from repeating the same kick')
    return K


def print_checks(K):
    print('\n------------------------------- A10 checks -------------------------------')
    for k in K:
        print('%-5s %-24s got %s | expected %s' % (k['status'], k['check'], k['got'], k['expected']))
        print('      %s  [A10]' % k['what'])
        if k['note']:
            print('      note: %s' % k['note'])
    st = [k['status'] for k in K]
    print('PASS %d   FAIL %d   SKIP %d   INFO %d' % tuple(st.count(s) for s in ('PASS', 'FAIL', 'SKIP', 'INFO')))
    print('---------------------------------------------------------------------------')


def write_csv(fn, head, rows):
    os.makedirs(os.path.dirname(fn) or '.', exist_ok=True)

    def cell(v):
        if isinstance(v, str):
            return v
        if v is None:
            return ''
        v = float(v)
        return '' if np.isnan(v) else '%.6g' % v
    with open(fn, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(head)
        for r in rows:
            w.writerow([cell(v) for v in r])


# ------------------------------------------------------------------------- figures
def _plt():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 10.5, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                         'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False,
                         'legend.frameon': False, 'legend.fontsize': 8.5})
    return plt


def steps(n):
    """kd3_steps: n ordered colours, light -> dark"""
    from matplotlib.colors import to_rgb
    P = np.array([to_rgb(c) for c in STEPS])
    if n == 1:
        return [tuple(P[-1])]
    s = np.linspace(0, 1, n); k = np.linspace(0, 1, len(STEPS))
    return [tuple(np.interp(v, k, P[:, j]) for j in range(3)) for v in s]


def tint(col, k):
    from matplotlib.colors import to_rgb
    return tuple(1 - k * (1 - np.array(to_rgb(col))))


def pos(y):
    y = np.asarray(y, float).copy(); y[~(y > 0)] = np.nan
    return y


FIG_W, FIG_H = 7.6, 5.2                 # inches (MATLAB: 760 x 520 px at 100 dpi)
TITLE_CHARS, SUB_CHARS = 80, 110         # characters per line that fit FIG_W at 11 pt bold / 8.5 pt


def _wrap(text, width):
    """wrap to width characters; an explicit newline in text starts a new line"""
    out = []
    for part in str(text).split('\n'):
        out += textwrap.wrap(part, width) or ['']
    return out


def _fig(plt, ttl, sub, right=0.97):
    """one panel: the bold title (the finding) and the grey subtitle, each wrapped to the figure
    width, stacked from the top; the axes start below the last subtitle line, so a long title never
    runs into the subtitle"""
    f, ax = plt.subplots(figsize=(FIG_W, FIG_H))
    tl = _wrap(ttl, TITLE_CHARS); sl = _wrap(sub, SUB_CHARS)
    hpt = FIG_H * 72.0                                   # figure height in points
    y = 1 - 8 / hpt
    f.text(0.015, y, '\n'.join(tl), fontsize=11, fontweight='bold', color=INK, va='top', linespacing=1.25)
    y -= (len(tl) * 11 * 1.25 + 5) / hpt
    f.text(0.015, y, '\n'.join(sl), fontsize=8.5, color=INK2, va='top', linespacing=1.25)
    y -= (len(sl) * 8.5 * 1.25 + 16) / hpt
    f.subplots_adjust(left=0.11, right=right, bottom=0.11, top=y)
    ax.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    return f, ax


def _spread(ax, x, lo, hi, col, log=False):
    x = np.asarray(x, float); lo = np.asarray(lo, float); hi = np.asarray(hi, float)
    ok = np.isfinite(x) & np.isfinite(lo) & np.isfinite(hi)
    if log:
        ok &= (lo > 0) & (hi > 0)
    if ok.sum() >= 2:
        ax.fill_between(x[ok], lo[ok], hi[ok], color=col, alpha=SPREAD_ALPHA, lw=0)


def _sub(a):
    sp = ('one run (the kick does not depend on the seed): no spread' if a['one_run'] else
          'shading: min-max over seeds')
    return '%s, %s, cycles 0-%d, %s rays per run; %s' % (a['mode'], seeds_text(a['seeds']), a['C'], big(a['n']), sp)


def _medname(a):
    return 'median' if a['pct'][a['i_med']] == 50 else '%g%%' % a['pct'][a['i_med']]


def fig_a(plt, A, cfg, prm, mode):
    a = A[mode]; N = a['N']; sd = sdrift(N, prm.Tau); im = a['i_med']; w = a['fit_win']
    ttl = ('%s: %s S at cycle %d is %.3g, free flight %.3g; exponential rate fitted over cycles %d-%d: %.3f per cycle'
           % (mode.capitalize(), _medname(a), a['C'], np.exp(a['pct_mean'][im, -1]), sd[-1], w[0], w[1], a['med_lam']))
    f, ax = _fig(plt, ttl, _sub(a)); ax.set_yscale('log')
    cols = steps(a['pct'].size); ef = np.exp(a['med_lam_c'] + a['med_lam'] * N)
    if not a['one_run']:
        for i in range(a['pct'].size):
            _spread(ax, N, np.exp(a['pct_lo'][i]), np.exp(a['pct_hi'][i]), cols[i], True)
    for i in range(a['pct'].size - 1, -1, -1):
        ax.plot(N, np.exp(a['pct_mean'][i]), '-', color=cols[i], lw=1.8, label='%g%% of rays below' % a['pct'][i])
    ax.plot(N, sd, ':', color=GRAY, lw=2.2, label='free flight S_drift(N)')
    ax.plot(N, ef, '--', color=INK, lw=1.4, label='e^(%.3f N), fitted to the %s over cycles %d-%d'
            % (a['med_lam'], _medname(a), w[0], w[1]))
    ax.set_xlim(0, a['C']); ax.set_xlabel('cycle N'); ax.set_ylabel('S (largest singular value of the stability matrix)')
    ax.legend(loc='upper left')
    head = ['cycle', 'S free flight', 'S exponential fit']
    X = [N, sd, ef]
    for i, p in enumerate(a['pct']):
        head += ['S %g%% mean over seeds' % p, 'S %g%% min' % p, 'S %g%% max' % p]
        X += [np.exp(a['pct_mean'][i]), np.exp(a['pct_lo'][i]), np.exp(a['pct_hi'][i])]
    return f, head, np.column_stack(X)


def fig_b(plt, A, cfg, prm, mode):
    a = A[mode]; N = a['N'][1:]; sd = sdrift(N, prm.Tau); im = a['i_med']; w = a['fit_win']
    ttl = ('%s on log-log axes: the %s S rises with slope %.2f over cycles %d-%d (free flight: slope 1)'
           % (mode.capitalize(), _medname(a), a['med_p'], w[0], w[1]))
    if np.isfinite(a.get('med_ratio', np.nan)):            # only when --cycles >= 60
        ttl += ('\ngrowth ratio of the %s [ln S(60) - ln S(30)] / [ln S(30) - ln S(15)] = %.2f (2 exponential, 1 algebraic)'
                % (_medname(a), a['med_ratio']))
    f, ax = _fig(plt, ttl, _sub(a)); ax.set_xscale('log'); ax.set_yscale('log')
    cols = steps(a['pct'].size)
    if not a['one_run']:
        for i in range(a['pct'].size):
            _spread(ax, N, np.exp(a['pct_lo'][i, 1:]), np.exp(a['pct_hi'][i, 1:]), cols[i], True)
    for i in range(a['pct'].size - 1, -1, -1):
        ax.plot(N, np.exp(a['pct_mean'][i, 1:]), '-', color=cols[i], lw=1.8, label='%g%% of rays below' % a['pct'][i])
    ax.plot(N, sd, ':', color=GRAY, lw=2.2, label='free flight S_drift(N)')
    g1 = np.exp(a['pct_mean'][im, w[0]]) * N / w[0]
    ax.plot(N, g1, '-.', color=INK2, lw=1.2, label='slope 1 (S ~ N), through the %s at N = %d' % (_medname(a), w[0]))
    ax.set_xlim(1, a['C']); ax.set_xlabel('cycle N'); ax.set_ylabel('S (largest singular value of the stability matrix)')
    ax.legend(loc='upper left')
    head = ['cycle', 'S free flight', 'slope-1 guide'] + ['S %g%% mean over seeds' % p for p in a['pct']]
    return f, head, np.column_stack([N, sd, g1, np.exp(a['pct_mean'][:, 1:]).T])


def fig_c(plt, A, cfg, prm):
    md = [m for m in MODES_ALL if m in A]; a1 = A[md[0]]; w = a1['rate_win']
    j1 = np.flatnonzero(np.abs(a1['mult'] - 1) < 1e-12); j1 = int(j1[0]) if j1.size else 0
    parts = ', '.join('%.3f (%s)' % (A[m]['rate_drift_m'][j1], m) for m in md)
    ttl = 'Share with S_N <= %sS_drift(N) falls by %s per cycle (cycles %d-%d)' % (
        '' if a1['mult'][j1] == 1 else '%g ' % a1['mult'][j1], parts, w[0], w[1])
    sub = ('%s; solid: S_N <= %g S_drift(N) (shading: min-max over seeds); dashed: other multiples; thin: S <= 2'
           % (seeds_text(a1['seeds']), a1['mult'][j1]))
    f, ax = _fig(plt, ttl, sub); ax.set_yscale('log')
    rt = lambda m, s: ('%.3f +- %.3f' % (m, s)) if np.isfinite(s) else '%.3f' % m
    head = ['cycle']; X = [a1['N']]
    for mo in md:
        a = A[mo]; col = MODE_COL[mo]; N = a['N']
        if not a['one_run']:
            _spread(ax, N, pos(a['share_drift_lo'][j1]), pos(a['share_drift_hi'][j1]), col, True)
        for m in range(a['mult'].size):
            ax.plot(N, pos(a['share_drift_mean'][m]), '-' if m == j1 else '--', color=col, lw=2 if m == j1 else 1.6,
                    label='%s: S_N <= %g S_drift, rate %s' % (mo, a['mult'][m], rt(a['rate_drift_m'][m], a['rate_drift_sd'][m])))
            head += ['%s share S <= %g S_drift mean' % (mo, a['mult'][m]), '%s min' % mo, '%s max' % mo]
            X += [a['share_drift_mean'][m], a['share_drift_lo'][m], a['share_drift_hi'][m]]
        ax.plot(N, pos(a['share2_mean']), '-', color=tint(col, 0.6), lw=0.9,
                label='%s: S <= 2, rate %s' % (mo, rt(a['rate2_m'], a['rate2_sd'])))
        head += ['%s share S <= 2 mean' % mo, '%s min' % mo, '%s max' % mo]
        X += [a['share2_mean'], a['share2_lo'], a['share2_hi']]
    ax.set_xlim(0, a1['C']); ax.set_xlabel('cycle N'); ax.set_ylabel('share of rays'); ax.legend(loc='lower left')
    return f, head, np.column_stack(X)


def one(a):
    """index of the multiple 1 of S_drift (the first when 1 is not in --drift-mult)"""
    j = np.flatnonzero(np.abs(a['mult'] - 1) < 1e-12)
    return int(j[0]) if j.size else 0


def fig_h(plt, A, cfg, prm):
    """A10h: the share of A10c with S_N <= S_drift(N) divided by the same share by chance"""
    md = [m for m in MODES_ALL if m in A]; a1 = A[md[0]]; w = a1['rate_win']; j1 = one(a1)
    W = {m: A[m]['win_rm'][:, j1] for m in md}
    ttl = 'Share with S_N <= %sS_drift(N) over chance: %s' % (
        '' if a1['mult'][j1] == 1 else '%g ' % a1['mult'][j1], ', '.join('%.3g (%s)' % (W[m].mean(), m) for m in md))
    sub = ('%s; title: cycles %d-%d; shading: min-max over seeds; chance: independent random matrices, same slopes\n'
           '1 is expected for annealed (no memory, a check); away from 1 in the others: the repeated kick'
           % (seeds_text(a1['seeds']), w[0], w[1]))
    f, ax = _fig(plt, ttl, sub); ax.set_yscale('log')
    ax.plot([0, a1['C']], [1, 1], '--', color=INK2, lw=1.2, label='chance')
    head = ['cycle']; X = [a1['N']]
    for mo in md:
        a = A[mo]; col = MODE_COL[mo]
        if not a['one_run']:
            _spread(ax, a['N'], pos(a['vs_rm_lo'][j1]), pos(a['vs_rm_hi'][j1]), col, True)
        ax.plot(a['N'], pos(a['vs_rm'][j1]), '-', color=col, lw=2, label=mo)
        head += ['%s share' % mo, '%s share by chance' % mo, '%s ratio' % mo, '%s ratio min' % mo, '%s ratio max' % mo]
        X += [a['share_drift_mean'][j1], a['share_rm_mean'][j1], a['vs_rm'][j1], a['vs_rm_lo'][j1], a['vs_rm_hi'][j1]]
    ax.set_xlim(0, a1['C']); ax.set_xlabel('cycle N'); ax.set_ylabel('share of rays / share by chance')
    ax.legend(loc='upper left')
    return f, head, np.column_stack(X)


def fig_d(plt, A, cfg, prm, mode):
    a = A[mode]; HN = a['hist_N']; e = a['edges']; cen = 0.5 * (e[:-1] + e[1:])
    sh = np.log(sdrift(HN, prm.Tau)) / HN
    ttl = ('%s: median finite-time exponent %.3f at N = %d, %.3f at N = %d; pure shear would give %.3f'
           % (mode.capitalize(), a['med_ftle_m'][0], HN[0], a['med_ftle_m'][-1], HN[-1], sh[-1]))
    f, ax = _fig(plt, ttl, _sub(a) + '; density over all rays and seeds; ticks: shear (grey, below 0) and median (coloured)')
    cols = steps(HN.size); ym = max(np.max(a['dens']), 1)
    for i, h in enumerate(HN):
        ax.plot(cen, a['dens'][i], '-', color=cols[i], lw=1.8,
                label='N = %d (%.1f%% outside the axis)' % (h, 100 * a['out_share'][i].sum()))
    for i in range(HN.size):
        ax.plot([sh[i]] * 2, [-0.07 * ym, 0], '-', color=GRAY, lw=2.2)
        ax.plot([a['med_ftle_m'][i]] * 2, [0, 0.09 * ym], '-', color=cols[i], lw=2.2)
    ax.plot([], [], '-', color=GRAY, lw=2.2, label='pure shear ln S_drift(N) / N')
    ax.plot([], [], '-', color=INK2, lw=2.2, label='median (tick in the colour of N)')
    ax.set_xlim(e[0], e[-1]); ax.set_ylim(-0.08 * ym, 1.05 * ym)
    ax.set_xlabel('finite-time exponent lambda_N = ln S_N / N'); ax.set_ylabel('density'); ax.legend(loc='upper right')
    rows = [list(r) for r in np.column_stack([e[:-1], e[1:], a['dens'].T])]
    rows.append(['median (mean over seeds)', None] + list(a['med_ftle_m']))
    rows.append(['pure shear ln S_drift(N)/N', None] + list(sh))
    rows.append(['share below the first edge', None] + list(a['out_share'][:, 0]))
    rows.append(['share above the last edge', None] + list(a['out_share'][:, 1]))
    return f, ['lambda from', 'lambda to'] + ['density N = %d' % h for h in HN], rows


def fig_e(plt, A, cfg, prm):
    """stacked class shares per mode for p_max = 1.5, 2, 3 (three bars per mode); error bars: sd over seeds"""
    md = [m for m in MODES_ALL if m in A]; a1 = A[md[0]]; w = a1['fit_win']; j = a1['pmax_main']; pmv = a1['pmax']
    ttl = ('Growth law per ray, cycles %d-%d, p_max = %g: exponential %s\nunclear %s; bars: p_max = %s'
           % (w[0], w[1], pmv[j], ', '.join('%.0f%% (%s)' % (100 * A[m]['class_m'][2, j], m) for m in md),
              ', '.join('%.0f%%' % (100 * A[m]['class_m'][3, j]) for m in md), ', '.join('%g' % v for v in pmv)))
    sub = ('p: slope of ln S against ln N; bounded: p < %g and S < %g throughout; free-flight-like: %g <= p <= p_max; '
           'exponential: p > p_max and lambda > %g; error bars: sd over seeds'
           % (cfg.p_flat, cfg.bounded_s, cfg.p_flat, cfg.lam_min))
    f, ax = _fig(plt, ttl, sub, right=0.78)
    nm, npm = len(md), pmv.size
    off = (np.arange(npm) - (npm - 1) / 2) * (0.8 / npm); bw = 0.85 * 0.8 / npm
    xs, Y, Er, lab = [], [], [], []
    for i, mo in enumerate(md):
        a = A[mo]
        for jj in range(npm):
            xs.append(i + 1 + off[jj]); Y.append(100 * a['class_m'][:, jj]); Er.append(100 * a['class_sd'][:, jj])
            lab.append('%g' % a['pmax'][jj])
    xs = np.array(xs); Y = np.array(Y); Er = np.array(Er)
    bottom = np.zeros(xs.size)
    for k in range(4):
        ax.bar(xs, Y[:, k], bw, bottom=bottom, color=CLASS_COL[k], label=CLASS_NAMES[k], lw=0)
        top = bottom + Y[:, k]
        ok = np.isfinite(Er[:, k])
        if ok.any():
            ax.errorbar(xs[ok], top[ok], yerr=Er[ok, k], fmt='none', ecolor=INK, elinewidth=1, capsize=2)
        bottom = top
    for i, mo in enumerate(md):
        ax.text(i + 1, 104, mo, ha='center', va='bottom', color=INK)
    ax.set_xticks(xs); ax.set_xticklabels(lab); ax.set_xlim(0.5, nm + 0.5); ax.set_ylim(0, 112)
    ax.set_xlabel('p_max: fitted p above it is exponential'); ax.set_ylabel('% of rays')
    ax.legend(loc='center left', bbox_to_anchor=(1.0, 0.5))
    rows = []
    for mo in md:
        a = A[mo]
        for jm, m in enumerate(a['pmax']):
            main = jm == a['pmax_main']
            for k in range(4):
                rows.append([mo, m, CLASS_NAMES[k], 100 * a['class_m'][k, jm], 100 * a['class_sd'][k, jm]] +
                            [a[c][k] if main else None for c in ('class_lam_med', 'class_p_med', 'class_rssE_med',
                                                                  'class_rssA_med', 'class_E_better')])
    head = ['mode', 'p_max', 'class', 'share % (mean over seeds)', 'sd % over seeds',
            'median fitted lambda (--p-max only)', 'median fitted p (--p-max only)', 'median rssE (--p-max only)',
            'median rssA (--p-max only)', 'share with rssE < rssA (--p-max only)']
    return f, head, rows


def fig_f(plt, A, cfg, prm, mode):
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch
    a = A[mode]
    if a['map'] is None:
        return None, None, None
    sh = np.bincount(a['map'] - 1, minlength=4) / a['map'].size
    i0 = [i for i, s in enumerate(a['seeds']) if s == a['map_seed']][0]
    fp = a['fp'][i0] if a['fp'] else None
    ttl = ('%s, seed %d: exponential %.0f%%, free-flight-like %.0f%%, bounded %.0f%%, unclear %.0f%% of launch positions'
           % (mode.capitalize(), a['map_seed'], 100 * sh[2], 100 * sh[1], 100 * sh[0], 100 * sh[3]))
    if fp:
        ttl += '\n%d elliptic, %d hyperbolic fixed points of the frozen kick' % (fp['n_ell'], fp['n_hyp'])
    sub = ('%s, seed %d, fit over cycles %d-%d, p_max %g; %s rays every %d px; y grows down the page'
           % (mode, a['map_seed'], a['fit_win'][0], a['fit_win'][1], a['pmax'][a['pmax_main']], big(a['map'].size),
              cfg.tracer_dx))
    f, ax = _fig(plt, ttl, sub); ax.grid(False)
    g0 = a['g0']; ng = g0.size; hdx = cfg.tracer_dx / 2
    img = a['map'].reshape(ng, ng)                  # rays are x fastest: rows = launch y
    ax.imshow(img, cmap=ListedColormap(CLASS_COL), vmin=0.5, vmax=4.5, interpolation='nearest', origin='upper',
              extent=[g0[0] - hdx, g0[-1] + hdx, g0[-1] + hdx, g0[0] - hdx])
    hs = [Patch(color=CLASS_COL[k], label=CLASS_NAMES[k]) for k in range(4)]
    if fp:
        e = fp['elliptic']
        hs.append(ax.plot(fp['x'][e], np.full(e.sum(), fp['row0']), 'x', color=INK, mew=1.8, ms=10,
                          label='elliptic fixed point')[0])
        hs.append(ax.plot(fp['x'][~e], np.full((~e).sum(), fp['row0']), 'o', mfc='none', color=INK, mew=1.5, ms=8,
                          label='hyperbolic fixed point')[0])
    ax.set_xlabel('launch x (px)'); ax.set_ylabel('launch y (px)')
    ax.legend(handles=hs, loc='center left', bbox_to_anchor=(1.0, 0.5)); f.subplots_adjust(right=0.74)
    xs, ys = np.meshgrid(g0, g0)
    mf = (a['map_fit'].astype(float) if a.get('map_fit') is not None else np.full((a['map'].size, 4), np.nan))
    X = np.column_stack([xs.ravel(), ys.ravel(), a['map'].astype(float), mf])
    if fp:
        nf = fp['x'].size
        X = np.vstack([X, np.column_stack([fp['x'], np.full(nf, fp['row0']), 5 + (~fp['elliptic']).astype(float),
                                           np.full((nf, 4), np.nan)])])
    head = ['launch x (px)', 'launch y (px)',
            'class: 1 bounded, 2 free-flight-like, 3 exponential, 4 unclear; rows with 5 / 6 are elliptic / hyperbolic '
            'fixed points', 'fitted lambda', 'fitted p', 'rssE', 'rssA']
    return f, head, X


def fig_g(plt, A, cfg, prm):
    a = A.get('annealed')
    g = a['f'] if a else None
    if not g or g['why']:
        return None, None, None
    nW = g['W'].shape[0]; nd = len(g['keys'])
    d1 = g['keys'].index('band_thr20_w4') if 'band_thr20_w4' in g['keys'] else 0
    pu = ', '.join('%.2f (cycles %g-%g)' % (g['half_u'][d1, j], g['W'][j, 0], g['W'][j, 1]) for j in range(nW))
    pl = ', '.join('%.2f' % g['half_lnS'][d1, j] for j in range(nW))
    ttl = 'Halfway u = %s against halfway ln S = %s (%s)' % (pu, pl, g['keys'][d1])
    sub = ('annealed, %s, %s caustic records (t <= %g); u = ln S - ln S_drift(t); halfway u from halfway() on u + c0, '
           'c0 = mean ln S_drift(12..24) = %.2f; bins with < %d caustics left out'
           % (seeds_text(g['seeds']), big(g['n_caustics']), g['Cf'], g['c0'], cfg.p7_min))
    f, ax = _fig(plt, ttl, sub)
    cols = steps(nW); rows = []
    for d, key in enumerate(g['keys']):
        band = key.startswith('band')
        for j in range(nW):
            p = g['pu'][d, j]
            ax.plot(g['ucen'], p, '-o' if band else '--s', color=cols[j], lw=1.8, ms=4,
                    label='%s, cycles %g-%g: halfway u %.2f' % ('thick band' if band else 'single line', g['W'][j, 0],
                                                                g['W'][j, 1], g['half_u'][d, j]))
            for b in range(g['ucen'].size):
                rows.append([key, g['W'][j, 0], g['W'][j, 1], g['uedges'][b], g['uedges'][b + 1], g['nu'][j, b],
                             g['hu'][d, j, b], p[b], g['half_u'][d, j], g['half_ratio'][d, j], g['half_lnS'][d, j],
                             g['half_S'][d, j], g['c0']])
    yl = ax.get_ylim()
    ax.plot([0, 0], yl, ':', color=GRAY, lw=1.2, label='S = S_drift(t)'); ax.set_ylim(yl)
    ax.set_xlim(g['uedges'][0], g['uedges'][-1])
    ax.set_xlabel('u = ln(S / S_drift(t)) at the caustic'); ax.set_ylabel('chance the caustic is inside a branch')
    ax.legend(loc='upper right')
    head = ['definition', 'window from', 'window to', 'u from', 'u to', 'caustics', 'inside a branch', 'chance',
            'halfway u (window)', 'halfway S / S_drift (window)', 'halfway ln S (window)', 'halfway S (window)',
            'c0 = mean ln S_drift(12..24) (u shift for halfway)']
    return f, head, rows


def figures(A, cfg, prm):
    plt = _plt()
    md = [m for m in MODES_ALL if m in A]
    L = []
    L += [('A10a_%s_semilog' % m, lambda m=m: fig_a(plt, A, cfg, prm, m)) for m in md]
    L += [('A10b_%s_loglog' % m, lambda m=m: fig_b(plt, A, cfg, prm, m)) for m in md]
    L += [('A10c_below_free_flight', lambda: fig_c(plt, A, cfg, prm))]
    L += [('A10d_%s_ftle' % m, lambda m=m: fig_d(plt, A, cfg, prm, m)) for m in md]
    L += [('A10e_class_shares', lambda: fig_e(plt, A, cfg, prm))]
    L += [('A10f_%s_class_map' % m, lambda m=m: fig_f(plt, A, cfg, prm, m)) for m in md]
    L += [('A10g_branch_chance_vs_free_flight', lambda: fig_g(plt, A, cfg, prm))]
    L += [('A10h_below_free_flight_vs_chance', lambda: fig_h(plt, A, cfg, prm))]
    pre = [p for p in cfg.figs if p.startswith('A10')]
    if pre:
        L = [(n, fn) for n, fn in L if any(n.startswith(p) for p in pre)]
    os.makedirs(cfg.out, exist_ok=True)
    print('Drawing %d A10 figures ...' % len(L))
    nbad = 0
    for name, fn in L:
        try:
            f, head, rows = fn()
            if f is None:
                print('  %s: not drawn (its data are missing in this run)' % name)
                continue
            write_csv(os.path.join(cfg.out, name + '.csv'), head, rows)
            f.savefig(os.path.join(cfg.out, name + '.png'), dpi=cfg.dpi)
            plt.close(f)
        except Exception as err:                       # one figure must not stop the others
            nbad += 1
            print('  figure %s failed: %s' % (name, err))
    print('A10 figures done (%d failed); PNG and CSV in %s' % (nbad, cfg.out))


def save_results(fn, A, Z, K):
    flat = {}

    def walk(prefix, obj):
        if obj is None:
            return
        if isinstance(obj, dict):
            for k, v in obj.items():
                walk('%s/%s' % (prefix, k) if prefix else str(k), v)
        elif isinstance(obj, (list, tuple)) and obj and all(isinstance(v, dict) or v is None for v in obj):
            for i, v in enumerate(obj):
                walk('%s/%d' % (prefix, i), v)
        else:
            flat[prefix] = np.asarray(obj)
    walk('', {'a10': A, 'checks_input': Z})
    flat['checks/table'] = np.array([[k[c] for c in ('check', 'status', 'got', 'expected', 'what', 'note')] for k in K])
    np.savez_compressed(fn, **flat)


# ------------------------------------------------------------------------- main
def main(argv=None):
    cfg = parse_args(argv)
    t_all = time.time()
    prm0 = params(cfg)
    C = cfg.cycles
    print('A10 (algebraic or exponential stretching): %s; %s (cosine: seed %d only); %d cycles; nJit %d.'
          % (', '.join(cfg.modes), seeds_text(cfg.seeds), cfg.seeds[0], C, prm0.njit))
    if _h5py() is None:
        print('h5py is not installed: every run is simulated and (f) is skipped (pip install h5py).')
    Z = dict(share=[np.nan, np.nan], share_how='', share_why='needs annealed seed 0 in --modes and --seeds',
             loader=np.nan, loader_why='needs annealed seed 0 in --modes and --seeds')
    Z['zero'], Z['zero_n'] = zero_kick(cfg, prm0)
    Z['sd3'] = float(sdrift(3, prm0.Tau))
    Nc = np.arange(20, 61)
    Z['cls'] = classify(np.vstack([0.15 * Nc, np.log(sdrift(Nc, prm0.Tau)), 0.1 * np.sin(Nc)]), Nc, cfg).astype(float)
    Z['noise'] = noise_check(cfg)
    A = {}
    for mode in cfg.modes:
        sd = cfg.seeds[:1] if mode == 'cosine' else cfg.seeds
        Ps = []
        for seed in sd:
            t1 = time.time()
            prm = params(cfg, mode, seed)
            fn = os.path.join(cfg.runs, '%s_seed%d.mat' % (mode, seed))
            print('\n--- A10 %s, seed %d ---' % (mode, seed))
            lnS, how, loaded = get_lnS(fn, mode, seed, cfg, prm)
            print('    ln S of %s rays, cycles 0-%d: %s' % (big(lnS.shape[0]), C, how))
            if mode == 'annealed' and seed == 0:
                if loaded:
                    Z['loader'] = loader_check(lnS, cfg, prm); Z['loader_why'] = ''
                else:
                    Z['loader_why'] = 'annealed seed 0 was simulated, not loaded from a run file'
            P = seed_a10(lnS, mode, seed, cfg, prm)
            del lnS
            P['how'] = how; P['loaded'] = loaded
            if mode == 'annealed' and seed == 0:
                Z['share_how'] = 'loaded tr.lnS' if loaded else 'simulated'
                Z['share_why'] = '' if cfg.tracer_dx == 4 else 'needs --tracer-dx 4 (rays every 4 px)'
                Z['share'] = [P['share2'][c] if c < P['share2'].size else np.nan for c in (10, 20)]
            if mode == 'annealed':
                P['f'] = branch_seed(fn, cfg, prm)
                if P['f']['why']:
                    print('    branch chance against u: not available (%s)' % P['f']['why'])
                else:
                    print('    branch chance against u: %d caustic records (t <= %g)' % (P['f']['n_caustics'], P['f']['Cf']))
            Ps.append(P)
            print('    A10 %s seed %d: %.1f s' % (mode, seed, time.time() - t1))
        A[mode] = summarize(Ps, cfg, prm0.Tau)
    K = checks(A, cfg, Z, prm0)
    os.makedirs(cfg.out, exist_ok=True)
    save_results(os.path.join(cfg.out, 'a10_results.npz'), A, Z, K)
    print_checks(K)
    write_csv(os.path.join(cfg.out, 'checks_a10.csv'), ['check', 'status', 'got', 'expected', 'what', 'source', 'note'],
              [[k[c] for c in ('check', 'status', 'got', 'expected', 'what', 'source', 'note')] for k in K])
    if not cfg.no_figures:
        figures(A, cfg, prm0)
    print('A10 finished in %.1f min; results in %s' % ((time.time() - t_all) / 60, cfg.out))
    return A, K


if __name__ == '__main__':
    main()
