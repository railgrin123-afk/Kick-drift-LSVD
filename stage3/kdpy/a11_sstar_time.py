"""
a11_sstar_time -- A11: does the branch-formation stretch S* move with birth time?
(CLAUDE_CODE_A11_PROMPT_1.md)

The Python twin of the kd3_a11_* block of stage3/matlab/kick_drift_stage3.m: the same model, fits,
seed bootstrap, alignment score, figures (one panel each, PNG + CSV) and checks 1-4.
Status: untested; only static checks were run (python -m py_compile).

A record (MATLAB: the caustic records P7 uses; kdpy: the cusps of A3) born at time t with stretch S
is "in a branch" or not. Per birth window j (a < t <= b) and definition:

    P = f_j + (h_j - f_j) / (1 + exp(k (ln S - s0 - gamma ln S_drift(t)))),
    S_drift(t) = (sqrt(4 + (t Tau)^2) + t Tau) / 2,

f_j = logistic(a_j), h_j = f_j + (1 - f_j) logistic(b_j), k = exp(c). H_raw: gamma = 0 (S* fixed);
H_drift: gamma = 1 (S* moves like free flight). Fits: free, raw (gamma = 0), drift (gamma = 1),
linear-t (ln S* = s0 + eta t / 10) and per-window (one s*_j per window, shared k). Uncertainty only
from the seeds: seed bootstrap (--boot resamples of the seed list with replacement; a seed drawn
twice counts twice) and leave-one-seed-out. Log-likelihood differences are descriptive (no p-values).
Model-light check: alignment score = mean over ln S bins filled in >= 3 windows of the variance
across windows of q = (p - f_j) / (h_j - f_j), on raw ln S and on u = ln S - ln S_drift(t).

Optimiser (as in MATLAB): Levenberg-Marquardt (Fisher scoring) from every start of the prompt's grid
(s0 in {2, 2.8, 3.5}, c in {0, 0.7}, gamma0 = 0.3, a_j = -2.5, b_j = 0.5), the best kept, then for
the fits --polish names a scipy Powell polish (maxfev 2e4, xtol 1e-6); the polish gain is a check.
Bootstrap and leave-one-seed-out refits start from the full-data optimum. Fit cells: records of one
seed, one record moment (round(t nsub)) and ln S equal to --lns-round are one binomial count
(--lns-round 0: every record alone). The bootstrap draws use MATLAB's twister seed (--boot-rng); that
they equal MATLAB's randi draws is not verified.

Sources:
  --source matlab --runs <folder>   the MATLAB run files <mode>_seed<k>.mat (-v7.3, h5py): every
                                    region definition band_thrXX_wY / line_thrXX_wY, continuous t
  --source kdpy --raw <folder>      kdpy's A3 raw files <mode>_seed<k>.npz with t, lnS and
                                    became_w{w}_thr{xx} (band definitions only; the records are cusps,
                                    not caustics). The per-cusp format is that of
                                    kdpy.a3_cusp_to_branch.per_seed (commit 417314f); the current A3
                                    saves aggregated counts only, and such files are refused.

Run from stage3/ (the folder that holds kdpy/):

    python -m kdpy.a11_sstar_time --source kdpy --raw out/a3_cusp_to_branch --windows 5-10,10-15,15-20,20-25
    python -m kdpy.a11_sstar_time --source matlab --runs ../figures_stage3/runs
"""
import argparse
import os
import re
import time
import warnings

import numpy as np

from .a10_growth import (GRAY, INK, MODE_COL, _fig, _floats, _h5py, _ints, _plt, big, h5_read,
                         h5_scalar, in_branch, sdrift, seeds_text, steps, tkey, write_csv)
from .engine import matlab_stream

MODES_ALL = ('annealed', 'quenched', 'cosine')
FIT_KINDS = ('free', 'raw', 'drift', 'lint', 'pw')


# ------------------------------------------------------------------------- settings
def _windows(s):
    """'4-8,8-12' -> [[4, 8], [8, 12]]"""
    W = []
    for part in str(s).split(','):
        part = part.strip()
        if not part:
            continue
        a, b = part.split('-', 1)
        W.append((float(a), float(b)))
    return np.array(W, float).reshape(-1, 2)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description='A11: does S* move with birth time? (Stage 3)')
    p.add_argument('--source', choices=('matlab', 'kdpy'), required=True)
    p.add_argument('--runs', default=os.path.join('..', 'figures_stage3', 'runs'),
                   help='--source matlab: folder of <mode>_seed<k>.mat')
    p.add_argument('--raw', default=os.path.join('out', 'a3_cusp_to_branch'),
                   help='--source kdpy: folder of <mode>_seed<k>.npz')
    p.add_argument('--modes', default='annealed,quenched')
    p.add_argument('--seeds', default='0-4')
    p.add_argument('--windows', default='4-8,8-12,12-16,16-20', help='birth windows a-b (a < t <= b)')
    p.add_argument('--primary', default='', help='default band_thr20_w4 (matlab) / became_w4_thr20 (kdpy)')
    p.add_argument('--defs', default='all', help="'all' or comma-separated definition keys")
    p.add_argument('--bin', type=float, default=0.75, help='S3.A11_BIN')
    p.add_argument('--min-bin', type=int, default=40, help='S3.A11_MIN_BIN')
    p.add_argument('--boot', type=int, default=2000, help='S3.A11_BOOT')
    p.add_argument('--boot-rng', type=int, default=11, help='S3.A11_BOOT_RNG')
    p.add_argument('--lns-round', type=float, default=0.01, help='S3.A11_LNS_ROUND (0 = every record alone)')
    p.add_argument('--polish', choices=('primary', 'all', 'none'), default='primary', help='S3.A11_POLISH')
    p.add_argument('--minlife', type=float, default=1, help='S3.MINLIFE (windows end <= Cf - MINLIFE - 1)')
    p.add_argument('--tau', type=float, default=0.5)
    p.add_argument('--thresholds', default='1.5,2,3', help='S3.THRESHOLDS of the run files (matlab)')
    p.add_argument('--widths', default='2,4,8', help='S3.WIDTHS of the run files (matlab)')
    p.add_argument('--band-rows', default='1,5,15,47', help='S3.BAND_ROWS (line definitions need 1)')
    p.add_argument('--nsub', type=int, default=20, help='S3.NSUB')
    p.add_argument('--out', default='', help='default figures_stage3/python_a11_<source>')
    p.add_argument('--dpi', type=int, default=200)
    p.add_argument('--figs', default='', help='comma-separated name prefixes (default: every A11 figure)')
    p.add_argument('--no-figures', action='store_true')
    a = p.parse_args(argv)
    primary = a.primary or ('band_thr20_w4' if a.source == 'matlab' else 'became_w4_thr20')
    cfg = argparse.Namespace(
        source=a.source, runs=a.runs, raw=a.raw, modes=[m.strip() for m in a.modes.split(',') if m.strip()],
        seeds=_ints(a.seeds), windows=_windows(a.windows), primary=primary,
        defs='all' if a.defs.strip().lower() == 'all' else [d.strip() for d in a.defs.split(',') if d.strip()],
        bin=a.bin, min_bin=a.min_bin, boot=a.boot, boot_rng=a.boot_rng, lns_round=a.lns_round, polish=a.polish,
        minlife=a.minlife, tau=a.tau, thresholds=_floats(a.thresholds), widths=[int(v) for v in _floats(a.widths)],
        band_rows=_ints(a.band_rows), nsub=a.nsub,
        out=a.out or os.path.join('figures_stage3', 'python_a11_' + a.source), dpi=a.dpi,
        figs=[f.strip() for f in a.figs.split(',') if f.strip()], no_figures=a.no_figures)
    cfg.unit = 'caustic records' if cfg.source == 'matlab' else 'cusps'
    cfg.unit_note = '' if cfg.source == 'matlab' else ' The records are cusps (kdpy A3), not caustics.'
    validate(cfg)
    return cfg


def validate(cfg):
    """the checks of kd3_a11_validate (the windows against Cf come once the files are read)"""
    if not cfg.modes:
        raise SystemExit('A11: --modes is empty')
    for m in cfg.modes:
        if m not in MODES_ALL:
            raise SystemExit('A11: unknown mode %r (annealed, quenched, cosine)' % m)
    if not cfg.seeds:
        raise SystemExit('A11: --seeds is empty')
    W = cfg.windows
    if W.shape[0] < 2:
        raise SystemExit('A11: --windows needs at least 2 windows a-b')
    if np.any(W[:, 1] <= W[:, 0]):
        raise SystemExit('A11: every window a-b needs a < b')
    if np.any(np.diff(W[:, 0]) <= 0) or np.any(W[1:, 0] < W[:-1, 1]):
        raise SystemExit('A11: --windows must be increasing and must not overlap')
    if not cfg.bin > 0:
        raise SystemExit('A11: --bin must be positive')
    if cfg.min_bin < 1 or cfg.boot < 1:
        raise SystemExit('A11: --min-bin and --boot must be at least 1')
    if cfg.lns_round < 0:
        raise SystemExit('A11: --lns-round must be >= 0')
    if cfg.source == 'matlab':
        if cfg.primary not in all_matlab_keys(cfg):
            raise SystemExit('A11: --primary %s is not a band_thrXX_wY / line_thrXX_wY definition of these '
                             '--thresholds / --widths' % cfg.primary)
    elif not re.match(r'^became_w\d+_thr\d+$', cfg.primary):
        raise SystemExit('A11: --primary must look like became_w4_thr20 for --source kdpy')


def all_matlab_keys(cfg):
    """the region definitions of kd3_a3_defs, in its order (src, width, threshold)"""
    keys = []
    for src in ('band', 'line'):
        if src == 'line' and 1 not in cfg.band_rows:
            continue
        for w in cfg.widths:
            for thr in cfg.thresholds:
                keys.append('%s_%s_w%d' % (src, tkey(thr), w))
    return keys


def want_keys(cfg, available=None):
    """the definitions A11 fits, primary first"""
    if cfg.defs == 'all':
        keys = all_matlab_keys(cfg) if cfg.source == 'matlab' else list(available or [])
    else:
        keys = list(cfg.defs)
    return [cfg.primary] + [k for k in keys if k != cfg.primary]


def _mround(v):
    """MATLAB round: half away from zero"""
    v = np.asarray(v, float)
    return np.sign(v) * np.floor(np.abs(v) + 0.5)


# ------------------------------------------------------------------------- loading
def load_matlab_seed(fn, cfg, want):
    """one MATLAB run file, read as kd3_a10_branch_seed / a10_growth.branch_seed read it, for every
    definition in want: each caustic record's continuous t, ln S and hit (in_branch on its label map)"""
    L = dict(why='', keys=[], missing=[], Cf=np.nan, nsub=np.nan, t=None, lnS=None, hit=None)
    h5py = _h5py()
    if not os.path.isfile(fn):
        L['why'] = 'no run file'; return L
    if h5py is None:
        L['why'] = 'h5py not installed (pip install h5py)'; return L
    try:
        with h5py.File(fn, 'r') as F:
            if not all(v in F for v in ('ex', 'br', 'Cf', 'nsub')):
                L['why'] = 'the run file holds no A3 data (ex, br, Cf, nsub)'; return L
            Cf = h5_scalar(F, 'Cf'); nsub = h5_scalar(F, 'nsub')
            if nsub != cfg.nsub:
                L['why'] = 'the run file was made with another NSUB (%g)' % nsub; return L
            refs = {src: F['br'][src][()].T for src in ('band', 'line') if src in F['br']}
            shape = (len(cfg.thresholds), len(cfg.widths), 3)
            if 'band' not in refs or refs['band'].shape != shape:
                L['why'] = 'the run file was made with other thresholds / widths'; return L
            labs = {}
            for key in want:
                m = re.match(r'^(band|line)_thr(\d+)_w(\d+)$', key)
                if not m or m.group(1) not in refs:
                    L['missing'].append(key); continue
                thr = int(m.group(2)) / 10.0; w = int(m.group(3))
                ti = [i for i, t in enumerate(cfg.thresholds) if abs(t - thr) < 1e-9]
                if not ti or w not in cfg.widths:
                    L['missing'].append(key); continue
                ref = refs[m.group(1)]
                labs[key] = (w, [])
                for k in range(3):
                    g = F[ref[ti[0], cfg.widths.index(w), k]]
                    has = isinstance(g, h5py.Group) and 'lab' in g
                    labs[key][1].append(np.atleast_2d(h5_read(F, g['lab'])) if has else np.zeros((0, 0)))
            if not labs:
                L['why'] = 'none of the wanted definitions is in the run file'; return L
            rec = h5_read(F, F['ex']['rec'])
            recs = list(rec.ravel(order='F')) if rec.dtype == object else [rec]
    except OSError as err:
        L['why'] = 'not readable as MATLAB -v7.3 (%s)' % err; return L
    t, x, l, bd = [], [], [], []
    for k, r in enumerate(recs):                       # kd3_caustics: every record with t <= Cf
        r = np.atleast_2d(np.asarray(r, np.float64))
        if r.size == 0:
            continue
        m = r[:, 0] <= Cf + 1e-9
        t.append(r[m, 0]); x.append(r[m, 1]); l.append(r[m, 2]); bd.append(np.full(m.sum(), k))
    t = np.concatenate(t) if t else np.zeros(0); x = np.concatenate(x) if x else np.zeros(0)
    l = np.concatenate(l) if l else np.zeros(0); bd = np.concatenate(bd) if bd else np.zeros(0, int)
    keys = [k for k in want if k in labs]
    hit = np.zeros((t.size, len(keys)), bool)
    for di, key in enumerate(keys):
        w, lab = labs[key]
        for k in range(3):
            m = bd == k
            if np.any(m):
                hit[m, di] = in_branch(lab[k], t[m], x[m], w, cfg.nsub)
    L.update(keys=keys, Cf=Cf, nsub=nsub, t=t, lnS=l, hit=hit)
    return L


def kdpy_keys(names):
    """became_w{w}_thr{xx} fields, ordered by width, then threshold"""
    ks = [n for n in names if re.match(r'^became_w\d+_thr\d+$', n)]
    return sorted(ks, key=lambda n: tuple(int(v) for v in re.findall(r'\d+', n)))


def load_kdpy_seed(fn, cfg, want):
    """one kdpy A3 raw file: t, lnS and became_* per cusp"""
    L = dict(why='', keys=[], missing=[], Cf=np.nan, nsub=np.nan, t=None, lnS=None, hit=None)
    if not os.path.isfile(fn):
        L['why'] = 'no raw file'; return L
    with np.load(fn, allow_pickle=False) as Z:
        names = list(Z.files)
        if 't' not in names or 'lnS' not in names or not kdpy_keys(names):
            raise SystemExit(
                'A11: %s has no per-cusp fields t, lnS and became_w{w}_thr{xx} (it holds %s). The current kdpy '
                'A3 saves aggregated counts only; A11 needs the per-cusp raw files of '
                'kdpy.a3_cusp_to_branch.per_seed (commit 417314f).' % (fn, ', '.join(names[:12])))
        avail = kdpy_keys(names)
        keys = [k for k in (want if want is not None else want_keys(cfg, avail)) if k in avail]
        L['missing'] = [k for k in (want or []) if k not in avail]
        t = np.asarray(Z['t'], float).ravel(); l = np.asarray(Z['lnS'], float).ravel()
        hit = np.column_stack([np.asarray(Z[k]).ravel().astype(bool) for k in keys]) if keys else \
            np.zeros((t.size, 0), bool)
        Cf = float(np.asarray(Z['cycles']).ravel()[0]) if 'cycles' in names else np.nan
        nsub = float(np.asarray(Z['nsub']).ravel()[0]) if 'nsub' in names else float(cfg.nsub)
    if not np.isfinite(Cf):
        Cf = float(np.ceil(np.nanmax(t))) if t.size else np.nan
        print('    A11: %s has no "cycles"; Cf taken as ceil(max t) = %g' % (fn, Cf))
    if not keys:
        L['why'] = 'none of the wanted definitions is in the raw file'; return L
    L.update(keys=keys, Cf=Cf, nsub=nsub, t=t, lnS=l, hit=hit)
    return L


def load_mode(mode, cfg, want):
    """every seed of one mode stacked: t, lnS, seed index (0-based into seeds), hit (definitions present
    in every seed's file, in the order of want)"""
    M = dict(mode=mode, why='', seeds=[], keys=[], missing=[], Cf=np.nan, nsub=np.nan, skipped=[])
    P, sd = [], []
    for seed in cfg.seeds:
        t1 = time.time()
        if cfg.source == 'matlab':
            L = load_matlab_seed(os.path.join(cfg.runs, '%s_seed%d.mat' % (mode, seed)), cfg, want)
        else:
            L = load_kdpy_seed(os.path.join(cfg.raw, '%s_seed%d.npz' % (mode, seed)), cfg, want)
        if L['why']:
            print('    A11 %s seed %d: skipped (%s).' % (mode, seed, L['why']))
            M['skipped'].append('seed %d: %s' % (seed, L['why']))
            continue
        print('    A11 %s seed %d: %s %s (t <= %g), %d definitions, %.1f s'
              % (mode, seed, big(L['t'].size), cfg.unit, L['Cf'], len(L['keys']), time.time() - t1))
        P.append(L); sd.append(seed)
        if want is None:
            want = L['keys']
    if not P:
        M['why'] = 'no file with the data A11 needs for any seed'; return M
    ks = [k for k in want if all(k in L['keys'] for L in P)]
    M['missing'] = [k for k in want if k not in ks]
    if not ks:
        M['why'] = 'no definition is present in every file'; return M
    Cfs = np.array([L['Cf'] for L in P]); M['Cf'] = float(Cfs.min()); M['nsub'] = float(P[0]['nsub'])
    if np.any(Cfs != M['Cf']):
        print('    A11 %s: the files differ in Cf; every seed is cut at the smallest, %g.' % (mode, M['Cf']))
    t, l, s, h = [], [], [], []
    nbad = 0
    for i, L in enumerate(P):
        ok = (L['t'] <= M['Cf'] + 1e-9)
        good = ok & np.isfinite(L['t']) & np.isfinite(L['lnS'])
        nbad += int(np.sum(ok & ~good))
        ic = [L['keys'].index(k) for k in ks]
        t.append(L['t'][good]); l.append(L['lnS'][good]); s.append(np.full(good.sum(), i)); h.append(L['hit'][good][:, ic])
    if nbad:
        print('    A11 %s: %d records with a non-finite t or ln S left out.' % (mode, nbad))
    M.update(t=np.concatenate(t), lnS=np.concatenate(l), sid=np.concatenate(s), hit=np.vstack(h), keys=ks, seeds=sd)
    return M


def use_windows(cfg, Cf):
    """kd3_a11_windows: windows inside [1, Cf - MINLIFE - 1]; the rest dropped with a note"""
    lim = Cf - cfg.minlife - 1
    W0 = cfg.windows
    keep = (W0[:, 0] >= 1) & (W0[:, 1] <= lim + 1e-9)
    for a, b in W0[~keep]:
        print('    A11: window %g-%g dropped (windows must lie inside [1, Cf - MINLIFE - 1] = [1, %g]).' % (a, b, lim))
    if keep.sum() < 2:
        raise SystemExit('A11: at least 2 windows must lie inside [1, %g] (Cf = %g, --minlife %g); --windows leaves %d'
                         % (lim, Cf, cfg.minlife, keep.sum()))
    return W0[keep], W0[~keep], lim


# ------------------------------------------------------------------------- data for the fits
def cells(M, W, cfg):
    """kd3_a11_cells: records inside the windows, grouped by seed, record moment and ln S rounded to
    --lns-round (0: every record its own cell). Windows a < t <= b; j is 0-based."""
    nW = W.shape[0]
    j = np.full(M['t'].size, -1)
    for q in range(nW):
        j[(M['t'] > W[q, 0]) & (M['t'] <= W[q, 1])] = q
    inn = np.flatnonzero(j >= 0)
    if cfg.lns_round > 0:
        mo = _mround(M['t'][inn] * M['nsub'])
        lb = _mround(M['lnS'][inn] / cfg.lns_round)
        _, ic = np.unique(np.column_stack([M['sid'][inn], mo, lb]), axis=0, return_inverse=True)
        ic = np.asarray(ic).ravel()
    else:
        ic = np.arange(inn.size)
    nc = int(ic.max()) + 1 if ic.size else 0
    C = dict(inn=inn, ic=ic, nW=nW, ncaus=inn.size)
    C['n'] = np.bincount(ic, minlength=nc).astype(float)
    nn = np.maximum(C['n'], 1)
    C['x'] = np.bincount(ic, weights=M['lnS'][inn], minlength=nc) / nn
    C['t'] = np.bincount(ic, weights=M['t'][inn], minlength=nc) / nn
    C['z'] = np.log(sdrift(C['t'], cfg.tau))
    C['tt'] = C['t'] / 10
    C['j'] = np.zeros(nc, int); C['j'][ic] = j[inn]
    C['sid'] = np.zeros(nc, int); C['sid'][ic] = M['sid'][inn]
    C['zmid'] = np.log(sdrift(W.mean(axis=1), cfg.tau))
    C['nj'] = np.bincount(j[inn], minlength=nW).astype(float)
    ns = len(M['seeds'])
    C['njs'] = np.bincount(j[inn] * ns + M['sid'][inn], minlength=nW * ns).reshape(nW, ns).astype(float)
    return C


def data(C, y):
    return dict(x=C['x'], z=C['z'], tt=C['tt'], j=C['j'], sid=C['sid'], n=C['n'], y=np.asarray(y, float),
                nW=C['nW'], zmid=C['zmid'])


def bins(M, C, cfg):
    """counts and hits per seed, window and bin of width --bin from every record's own ln S, on raw ln S
    and on u = ln S - ln S_drift(t); bin k covers [k, k + 1) * bin"""
    inn = C['inn']; j = C['j'][C['ic']]; s = M['sid'][inn]
    ns, nW, nd = len(M['seeds']), C['nW'], len(M['keys'])
    x = M['lnS'][inn]; u = x - np.log(sdrift(M['t'][inn], cfg.tau))
    B = dict(bin=cfg.bin)
    for name, v in (('raw', x), ('u', u)):
        k = np.floor(v / cfg.bin).astype(np.int64)
        k0 = int(k.min()); nb = int(k.max()) - k0 + 1
        idx = (s * nW + j) * nb + (k - k0)
        N = np.bincount(idx, minlength=ns * nW * nb).reshape(ns, nW, nb).astype(float)
        H = np.zeros((ns, nW, nb, nd))
        for di in range(nd):
            H[..., di] = np.bincount(idx, weights=M['hit'][inn, di].astype(float),
                                     minlength=ns * nW * nb).reshape(ns, nW, nb)
        B[name] = dict(lo=(k0 + np.arange(nb)) * cfg.bin, N=N, H=H)
    return B


# ------------------------------------------------------------------------- the model and its fit
def design(E, kind, nW):
    """ln S* of each cell = off + X phi"""
    n = E['x'].size; off = np.zeros(n); one = np.ones((n, 1))
    if kind == 'free':
        X = np.column_stack([np.ones(n), E['z']])
    elif kind == 'raw':
        X = one
    elif kind == 'drift':
        X = one; off = E['z']
    elif kind == 'lint':
        X = np.column_stack([np.ones(n), E['tt']])
    elif kind == 'pw':
        X = np.zeros((n, nW)); X[np.arange(n), E['j']] = 1
    else:
        raise ValueError(kind)
    return X, off


def model_eval(th, E, X, off, nW, grad=False):
    """log-likelihood (binomial cells n, y), P per cell and, if grad, dP / d theta (kd3_a11_eval)"""
    npar = X.shape[1]
    c = th[0]; phi = th[1:1 + npar]; a = th[1 + npar:1 + npar + nW]; b = th[1 + npar + nW:1 + npar + 2 * nW]
    with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
        k = np.exp(c)
        v = np.clip(k * (E['x'] - off - X @ phi), -700, 700)
        g = 1 / (1 + np.exp(v))
        f = 1 / (1 + np.exp(-a)); be = 1 / (1 + np.exp(-b))
        fj = f[E['j']]; bj = be[E['j']]
        P = np.clip(fj + (1 - fj) * bj * g, 1e-12, 1 - 1e-12)
        LL = float(np.sum(E['y'] * np.log(P) + (E['n'] - E['y']) * np.log(1 - P)))
        G = None
        if grad:
            n = E['x'].size
            Dj = (1 - fj) * bj; gg = g * (1 - g)
            G = np.zeros((n, 1 + npar + 2 * nW))
            G[:, 0] = -Dj * gg * v
            G[:, 1:1 + npar] = (Dj * gg * k)[:, None] * X
            r = np.arange(n)
            G[r, 1 + npar + E['j']] = fj * (1 - fj) * (1 - bj * g)
            G[r, 1 + npar + nW + E['j']] = (1 - fj) * bj * (1 - bj) * g
    return LL, P, G


def lm(th, E, X, off, nW):
    """kd3_a11_lm: Levenberg-Marquardt on the Fisher information; a step is kept only if it raises the
    log-likelihood; converged when the predicted Newton gain < 1e-6 (or < 1e-4 when no step helps)"""
    th = np.asarray(th, float).copy(); lam = 1e-3
    LL, P, G = model_eval(th, E, X, off, nW, True)
    if not np.isfinite(LL):
        return th, LL, False
    for _ in range(500):
        q = P * (1 - P)
        s = G.T @ ((E['y'] - E['n'] * P) / q)
        I = G.T @ (G * (E['n'] / q)[:, None])
        dI = np.maximum(np.diag(I), 1e-12)
        try:
            gain = float(s @ np.linalg.solve(I + 1e-9 * np.diag(dI), s)) / 2
        except np.linalg.LinAlgError:
            return th, LL, False
        if not np.isfinite(gain):
            return th, LL, False
        if gain < 1e-6:
            return th, LL, True
        moved = False
        while lam <= 1e10:
            try:
                th2 = th + np.linalg.solve(I + lam * np.diag(dI), s)
            except np.linalg.LinAlgError:
                lam *= 10; continue
            LL2 = model_eval(th2, E, X, off, nW)[0]
            if np.isfinite(LL2) and LL2 > LL:
                th = th2; LL = LL2
                _, P, G = model_eval(th, E, X, off, nW, True)
                lam = max(lam / 10, 1e-9); moved = True
                break
            lam *= 10
        if not moved:
            return th, LL, gain < 1e-4
    return th, LL, False


def starts(kind, nW, zmid):
    """s0 in {2, 2.8, 3.5} x c in {0, 0.7}; gamma0 = eta0 = 0.3; per window s*_j0 = s0 + 0.3 zmid_j;
    a_j = -2.5, b_j = 0.5"""
    S = []
    for s0 in (2, 2.8, 3.5):
        for c in (0, 0.7):
            if kind in ('free', 'lint'):
                ph = [s0, 0.3]
            elif kind in ('raw', 'drift'):
                ph = [s0]
            else:
                ph = list(s0 + 0.3 * np.asarray(zmid, float))
            S.append(np.array([c] + ph + [-2.5] * nW + [0.5] * nW, float))
    return S


def sane(th, kind, nW):
    """kd3_a11_sane: runaway fits count as failed"""
    if not np.all(np.isfinite(th)) or abs(th[0]) > 6:
        return False
    ph = th[1:th.size - 2 * nW]
    if kind in ('free', 'lint'):
        return abs(ph[0]) <= 30 and abs(ph[1]) <= 20
    return bool(np.all(np.abs(ph) <= 30))


def pack(F, th, LL, kind, nW):
    npar = th.size - 1 - 2 * nW
    ph = th[1:1 + npar]; a = th[1 + npar:1 + npar + nW]; b = th[1 + npar + nW:]
    with np.errstate(over='ignore'):
        f = 1 / (1 + np.exp(-a)); be = 1 / (1 + np.exp(-b))
    F.update(th=th, LL=LL, k=float(np.exp(th[0])), f=f, h=f + (1 - f) * be)
    if kind == 'free':
        F.update(s0=ph[0], gamma=ph[1])
    elif kind == 'raw':
        F.update(s0=ph[0], gamma=0.0)
    elif kind == 'drift':
        F.update(s0=ph[0], gamma=1.0)
    elif kind == 'lint':
        F.update(s0=ph[0], eta=ph[1])
    else:
        F['sstar'] = np.exp(ph)
    return F


_POLISH_NOTE = []


def fit(D, w, kind, th0=None, polish=False):
    """kd3_a11_fit: Bernoulli maximum likelihood, seed s weighted by w[s] (0 leaves it out). th0 None:
    every start of the grid, best kept, then the Powell polish if asked; th0 given: from th0, the grid
    only if that fails. F['ok'] False = failed (counted, never used)."""
    nW = D['nW']
    ww = np.asarray(w, float)[D['sid']]
    keep = ww > 0
    E = dict(x=D['x'][keep], z=D['z'][keep], tt=D['tt'][keep], j=D['j'][keep], n=D['n'][keep] * ww[keep],
             y=D['y'][keep] * ww[keep])
    F = dict(kind=kind, ok=False, LL=-np.inf, th=None, nstart_ok=0, nstart_best=0, polish_gain=np.nan, k=np.nan,
             s0=np.nan, gamma=np.nan, eta=np.nan, sstar=np.full(nW, np.nan), f=np.full(nW, np.nan),
             h=np.full(nW, np.nan), n=float(E['n'].sum()), ncells=int(E['x'].size))
    if E['x'].size == 0 or np.any(np.bincount(E['j'], weights=E['n'], minlength=nW) == 0):
        return F
    X, off = design(E, kind, nW)
    if th0 is not None:
        th, LL, ok = lm(th0, E, X, off, nW)
        if ok and sane(th, kind, nW):
            F = pack(F, th, LL, kind, nW); F.update(ok=True, nstart_ok=1, nstart_best=1)
            return F
    LLs = np.full(6, np.nan); best = -np.inf; thb = None
    for i, s in enumerate(starts(kind, nW, D['zmid'])):
        th, LL, ok = lm(s, E, X, off, nW)
        if ok and sane(th, kind, nW):
            LLs[i] = LL
            if LL > best:
                best, thb = LL, th
    if thb is None:
        return F
    F['nstart_ok'] = int(np.isfinite(LLs).sum()); F['nstart_best'] = int(np.sum(LLs >= best - 0.01))
    if polish:
        try:
            from scipy.optimize import minimize
        except ImportError:
            minimize = None
            if not _POLISH_NOTE:
                print('    A11: scipy not installed, so no Powell polish (pip install scipy).')
                _POLISH_NOTE.append(1)
        if minimize is not None:
            ntot = E['n'].sum()
            res = minimize(lambda t: -model_eval(t, E, X, off, nW)[0] / ntot, thb, method='Powell',
                           options=dict(maxfev=20000, maxiter=20000, xtol=1e-6, ftol=1e-12))
            LLp = -float(res.fun) * ntot
            F['polish_gain'] = LLp - best
            if LLp > best and sane(res.x, kind, nW):
                thb, best = np.asarray(res.x, float), LLp
    F = pack(F, thb, best, kind, nW); F['ok'] = True
    return F


def score(B, w, f, h, minb, di):
    """kd3_a11_score: alignment score on raw ln S and on u (lower = the windows line up better)"""
    out = [np.nan, np.nan]; nb = [0, 0]
    if np.any(np.isnan(f)) or np.any(np.isnan(h)):
        return out[0], out[1], nb
    w = np.asarray(w, float)
    for a, name in enumerate(('raw', 'u')):
        Bx = B[name]
        N = np.tensordot(w, Bx['N'], axes=(0, 0))
        H = np.tensordot(w, Bx['H'][..., di], axes=(0, 0))
        ok = N >= minb
        with np.errstate(invalid='ignore', divide='ignore'):
            q = (H / N - f[:, None]) / (h - f)[:, None]
        q[~ok] = np.nan
        full = ok.sum(axis=0) >= 3
        if np.any(full):
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                out[a] = float(np.mean(np.nanvar(q[:, full], axis=0, ddof=1)))
            nb[a] = int(full.sum())
    return out[0], out[1], nb


def quantile(v, p):
    """kd3_quantile: numpy linear, NaN dropped"""
    v = np.asarray(v, float).ravel(); v = v[~np.isnan(v)]
    if v.size == 0:
        return np.full(np.size(p), np.nan)
    return np.quantile(v, p)


def verdict(g, ci):
    """Section 9 wording"""
    if np.isnan(g):
        return 'the free fit failed'
    if np.any(np.isnan(ci)):
        return 'gamma = %.2f, no bootstrap interval' % g
    lo, hi = ci
    if hi < 0:
        return 'S* falls with birth time: gamma = %.2f [%.2f, %.2f], below both hypotheses' % (g, lo, hi)
    if lo > 1:
        return 'S* rises faster than S_drift: gamma = %.2f [%.2f, %.2f], above both hypotheses' % (g, lo, hi)
    in0 = lo <= 0 <= hi; in1 = lo <= 1 <= hi
    if in0 and not in1:
        return 'consistent with H_raw (S* fixed): gamma = %.2f [%.2f, %.2f]' % (g, lo, hi)
    if in1 and not in0:
        return 'consistent with H_drift (S* moves like S_drift): gamma = %.2f [%.2f, %.2f]' % (g, lo, hi)
    return 'undecided: gamma = %.2f [%.2f, %.2f]' % (g, lo, hi)


def vclass(g, ci):
    if np.isnan(g) or np.any(np.isnan(ci)):
        return 'none'
    lo, hi = ci
    in0 = lo <= 0 <= hi; in1 = lo <= 1 <= hi
    if hi < 0:
        return 'falls'
    if lo > 1:
        return 'rises'
    if in0 and not in1:
        return 'raw'
    if in1 and not in0:
        return 'drift'
    return 'undecided'


def agree(g, ci, dci):
    """kd3_a11_agree: does the model-light alignment score agree with the model?"""
    m = vclass(g, ci)
    if np.any(np.isnan(dci)):
        return 'alignment score: no interval'
    a = 'raw' if dci[0] > 0 else ('drift' if dci[1] < 0 else 'none')
    at = dict(raw='favours raw ln S (H_raw)', drift='favours u (H_drift)', none='favours neither axis')
    if m == a and a != 'none':
        return 'alignment score agrees with the model: both favour H_%s' % a
    if m == 'undecided' and a == 'none':
        return 'alignment score agrees with the model: neither decides'
    if m == 'falls' and a == 'raw':
        return ('alignment score favours raw ln S and the model finds S* falling with birth time: both reject '
                'H_drift (the score compares only raw ln S and u, so it cannot show the fall)')
    if m == 'rises' and a == 'drift':
        return ('alignment score favours u and the model finds S* rising faster than S_drift: both reject H_raw '
                '(the score compares only raw ln S and u)')
    if m == 'none':
        return 'alignment score %s; the model has no gamma interval' % at[a]
    if a == 'none' or m == 'undecided':
        return ('alignment score %s, the model says %s: one of them is inconclusive, no contradiction'
                % (at[a], m))
    return 'alignment score DISAGREES with the model: the score %s, the model says %s' % (at[a], m)


# ------------------------------------------------------------------------- one mode
def one_definition(D, B, di, U, iu, cfg, pol):
    """kd3_a11_def: the five fits, bootstrap (each distinct seed multiset once), leave-one-seed-out,
    alignment scores"""
    ns = U.shape[1]; nW = D['nW']
    w1 = np.ones(ns)
    F = {k: fit(D, w1, k, None, pol) for k in FIT_KINDS}
    r = dict(fit=F, dLL_raw=F['raw']['LL'] - F['free']['LL'], dLL_drift=F['drift']['LL'] - F['free']['LL'],
             dLL_lint=F['lint']['LL'] - F['free']['LL'])
    r['score_raw'], r['score_u'], r['score_nbins'] = score(B, w1, F['pw']['f'], F['pw']['h'], cfg.min_bin, di)
    nu = U.shape[0]
    gU = np.full(nu, np.nan); sU = np.full((nu, nW), np.nan); scU = np.full((nu, 2), np.nan)
    okF = np.zeros(nu, bool); okP = np.zeros(nu, bool)
    for b in range(nu):
        fb = fit(D, U[b], 'free', F['free']['th'])
        pb = fit(D, U[b], 'pw', F['pw']['th'])
        okF[b] = fb['ok']; okP[b] = pb['ok']
        if fb['ok']:
            gU[b] = fb['gamma']
        if pb['ok']:
            sU[b] = pb['sstar']
            scU[b, 0], scU[b, 1], _ = score(B, U[b], pb['f'], pb['h'], cfg.min_bin, di)
    r['boot_gamma'] = gU[iu]; r['boot_sstar'] = sU[iu]; r['boot_score'] = scU[iu]
    r['boot_fail_free'] = float(np.mean(~okF[iu])); r['boot_fail_pw'] = float(np.mean(~okP[iu]))
    r['gamma_ci'] = quantile(r['boot_gamma'], [0.025, 0.975])
    r['sstar_ci'] = np.vstack([quantile(r['boot_sstar'][:, j], [0.025, 0.975]) for j in range(nW)]).T
    r['score_raw_ci'] = quantile(r['boot_score'][:, 0], [0.025, 0.975])
    r['score_u_ci'] = quantile(r['boot_score'][:, 1], [0.025, 0.975])
    r['score_diff'] = r['score_u'] - r['score_raw']
    r['score_diff_ci'] = quantile(r['boot_score'][:, 1] - r['boot_score'][:, 0], [0.025, 0.975])
    r['loso_gamma'] = np.full(ns, np.nan)
    if ns >= 2:
        for s in range(ns):
            w = w1.copy(); w[s] = 0
            fl = fit(D, w, 'free', F['free']['th'])
            if fl['ok']:
                r['loso_gamma'][s] = fl['gamma']
    r['verdict'] = verdict(F['free']['gamma'], r['gamma_ci'])
    r['agree'] = agree(F['free']['gamma'], r['gamma_ci'], r['score_diff_ci'])
    return r


def one_mode(M, W, cfg):
    """kd3_a11_mode"""
    nW = W.shape[0]; ns = len(M['seeds']); nd = len(M['keys'])
    C = cells(M, W, cfg)
    if C['ncaus'] == 0:
        raise SystemExit('A11 %s: no record lies in any window' % M['mode'])
    o = dict(mode=M['mode'], seeds=list(M['seeds']), keys=list(M['keys']), missing=M['missing'], primary=cfg.primary,
             W=W, Cf=M['Cf'], mid=W.mean(axis=1), nj=C['nj'], njs=C['njs'], ncaus=C['ncaus'], ncells=C['n'].size,
             boot=cfg.boot, boot_rng=cfg.boot_rng, skipped=M['skipped'])
    jc = C['j'][C['ic']]
    o['zbar'] = np.bincount(jc, weights=np.log(sdrift(M['t'][C['inn']], cfg.tau)), minlength=nW) / np.maximum(C['nj'], 1)
    o['bins'] = bins(M, C, cfg)
    # the resamples: MATLAB rng(A11_BOOT_RNG, 'twister'); randi(ns, ns, B), column b = resample b
    rs = matlab_stream(cfg.boot_rng)
    dr = np.minimum(np.floor(rs.random_sample(ns * cfg.boot) * ns).astype(int), ns - 1).reshape(cfg.boot, ns)
    cnt = np.zeros((cfg.boot, ns))
    np.add.at(cnt, (np.repeat(np.arange(cfg.boot), ns), dr.ravel()), 1)
    U, iu = np.unique(cnt, axis=0, return_inverse=True)
    iu = np.asarray(iu).ravel()
    o['n_multisets'] = U.shape[0]
    print('  A11 %s: %s %s in %d windows (%s fit cells), %s; %d resamples = %d distinct seed multisets'
          % (M['mode'], big(C['ncaus']), cfg.unit, nW, big(C['n'].size), seeds_text(M['seeds']), cfg.boot, U.shape[0]))
    if ns < 2:
        print('  A11 %s: one seed only, so the bootstrap has no spread and there is no leave-one-out.' % M['mode'])
    o['d'] = []
    for di, key in enumerate(M['keys']):
        t1 = time.time()
        y = np.bincount(C['ic'], weights=M['hit'][C['inn'], di].astype(float), minlength=C['n'].size)
        pol = cfg.polish == 'all' or (cfg.polish == 'primary' and key == cfg.primary)
        r = one_definition(data(C, y), o['bins'], di, U, iu, cfg, pol)
        r['key'] = key; r['nhit'] = float(y.sum())
        o['d'].append(r)
        print('    %-16s gamma %6.2f [%6.2f, %6.2f]  dlogL raw %8.1f drift %8.1f  score raw %.4f u %.4f  (%.0f s)'
              % (key, r['fit']['free']['gamma'], r['gamma_ci'][0], r['gamma_ci'][1], r['dLL_raw'], r['dLL_drift'],
                 r['score_raw'], r['score_u'], time.time() - t1))
    return o


def synthetic(M, W, cfg):
    """A11-synthetic / A11-power: the real (t, ln S) of every annealed seed in the used windows; 20 sets of
    outcomes drawn from the model with k 1.5, s0 3.3, f_j 0.07, h_j 0.45 and gamma 0, then gamma 1 (MATLAB
    rng(12, 'twister')); the free fit of each (no polish). Returns 2 x 20 recovered gammas (one draw on one
    seed scatters too much to be held to a narrow tolerance)."""
    nrep = 20; nW = W.shape[0]
    C = cells(M, W, cfg)
    x = M['lnS'][C['inn']]; z = np.log(sdrift(M['t'][C['inn']], cfg.tau))
    rs = matlab_stream(12)
    g = np.full((2, nrep), np.nan)
    lgt = lambda p: np.log(p / (1 - p))
    for q, gt in enumerate((0.0, 1.0)):
        P = 0.07 + (0.45 - 0.07) / (1 + np.exp(1.5 * (x - 3.3 - gt * z)))
        th0 = np.array([np.log(1.5), 3.3, gt] + [lgt(0.07)] * nW + [lgt(0.38 / 0.93)] * nW, float)
        for i in range(nrep):
            y = np.bincount(C['ic'], weights=(rs.random_sample(x.size) < P).astype(float), minlength=C['n'].size)
            F = fit(data(C, y), np.ones(len(M['seeds'])), 'free', th0)
            if F['ok']:
                g[q, i] = float(F['gamma'])
    return g


def print_results(A, cfg):
    print('\n==================== A11 results ====================')
    if 'annealed' in A:
        o = A['annealed']; r = o['d'][o['keys'].index(o['primary'])]
        print('PRIMARY (annealed, %s): %s' % (o['primary'], r['verdict']))
        print('  logL raw - free %.1f, drift - free %.1f, linear-t - free %.1f (descriptive; no p-values)'
              % (r['dLL_raw'], r['dLL_drift'], r['dLL_lint']))
        print('  leave-one-seed-out gamma: %s' % np.array2string(r['loso_gamma'], precision=3))
        print('  alignment score: raw ln S %.4f [%.4f, %.4f], u %.4f [%.4f, %.4f] (lower = windows line up)'
              % (r['score_raw'], r['score_raw_ci'][0], r['score_raw_ci'][1], r['score_u'], r['score_u_ci'][0],
                 r['score_u_ci'][1]))
        print('  u - raw %.4f [%.4f, %.4f]; %s' % (r['score_diff'], r['score_diff_ci'][0], r['score_diff_ci'][1],
                                                 r['agree']))
        print('  S*_j (per-window fit) with seed-bootstrap 95%:')
        for j in range(o['W'].shape[0]):
            print('    cycles %4g-%-4g  S* %8.2f [%8.2f, %8.2f]  (%s %s)'
                  % (o['W'][j, 0], o['W'][j, 1], r['fit']['pw']['sstar'][j], r['sstar_ci'][0, j], r['sstar_ci'][1, j],
                     big(o['nj'][j]), cfg.unit))
        print('  failed bootstrap fits: free %.1f%%, per-window %.1f%%'
              % (100 * r['boot_fail_free'], 100 * r['boot_fail_pw']))
    else:
        print('PRIMARY (annealed, %s): not computed (no annealed files).' % cfg.primary)
    for mode, o in A.items():
        print('\n%s (%s; windows %s):' % (mode, seeds_text(o['seeds']), o['W'].tolist()))
        for key, r in zip(o['keys'], o['d']):
            print('  %-16s %s; %s' % (key, r['verdict'], r['agree']))
    print('=====================================================')


# ------------------------------------------------------------------------- checks
def ck(K, cid, what, expected, got, tol, kind, need='', note=''):
    """kd3_ck for A11: kinds 'abs', 'le', 'ge', 'info'; need -> SKIP"""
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
    elif kind == 'ge':
        st = 'PASS' if np.all(got_a >= expected - e) else 'FAIL'
    else:
        st = 'FAIL'
    num = lambda v: ' '.join('%.5g' % x for x in np.atleast_1d(np.asarray(v, float))) if v is not None and np.size(v) else ''
    exp_txt = {'le': '<= ' + num(expected), 'ge': '>= ' + num(expected), 'info': ''}.get(
        kind, '%s +- %s' % (num(expected), num(tol)))
    K.append(dict(check=cid, status=st, got=num(got), expected=exp_txt, what=what, source='A11',
                  note='; '.join(v for v in (need, note) if v)))
    return K


def checks(A, cfg, Z):
    K = []
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')                    # all NaN when annealed was not read
        sm = np.nanmean(Z['syn'], axis=1); ss = np.nanstd(Z['syn'], axis=1, ddof=1)
        apart = np.nanmax(Z['syn'][0]) < np.nanmin(Z['syn'][1])
    with np.errstate(invalid='ignore', divide='ignore'):
        ck(K, 'A11-synthetic', 'free fit on 20 sets of outcomes drawn from the model (k 1.5, s0 3.3, f 0.07, h 0.45) at '
           'the real (t, ln S) of every annealed seed: |mean recovered gamma - truth| in units of the scatter, truth 0 '
           'and 1', 1, np.abs(sm - [0, 1]) / ss, 0, 'le', Z['syn_why'],
           'mean gamma %.2f (truth 0) and %.2f (truth 1)' % (sm[0], sm[1]))
    ck(K, 'A11-power', 'scatter (sd) of the recovered gamma for truth 0 and 1 if records were independent (they are '
       'not: the real scatter over seeds is larger)', None, ss, 0, 'info', Z['syn_why'],
       'these windows and seeds %s tell gamma = 0 from gamma = 1' % ('can at best' if apart else 'can NOT reliably')
       if not Z['syn_why'] else '')
    dn = ', '.join('%g-%g' % (a, b) for a, b in Z['drop'])
    ck(K, 'A11-windows', 'every window used ends at or before Cf - MINLIFE - 1', Z['lim'], Z['wmax'], 0, 'le',
       'no mode was read' if np.isnan(Z['lim']) else '', ('dropped: ' + dn) if dn else '')
    ck(K, 'A11-windows-dropped', 'windows of --windows dropped (outside [1, Cf - MINLIFE - 1])', None,
       len(Z['drop']), 0, 'info', '', dn or 'none dropped')
    fb = []; fbP = np.nan; pg = []
    for mode in MODES_ALL:
        if mode not in A:
            continue
        o = A[mode]
        cn = ', '.join('%g-%g: %d' % (o['W'][j, 0], o['W'][j, 1], o['nj'][j]) for j in range(o['W'].shape[0]))
        ck(K, 'A11-counts', '%s: fewest %s in a used window (all seeds; >= 300)' % (mode, cfg.unit), 300,
           float(np.min(o['nj'])), 0, 'ge', '', cn)
        for key, r in zip(o['keys'], o['d']):
            fb += [r['boot_fail_free'], r['boot_fail_pw']]
            if mode == 'annealed' and key == o['primary']:
                fbP = max(r['boot_fail_free'], r['boot_fail_pw'])
            pg += [r['fit'][k]['polish_gain'] for k in FIT_KINDS if np.isfinite(r['fit'][k]['polish_gain'])]
    ck(K, 'A11-bootstrap', 'share of bootstrap fits (free and per-window, every mode and definition) that failed',
       0.05, float(np.mean(fb)) if fb else np.nan, 0, 'le', '' if fb else 'no A11 results',
       'primary (annealed): %.3f' % fbP)
    ck(K, 'A11-optimiser', 'largest log-likelihood gain of the Powell polish over the Levenberg-Marquardt optimum '
       '(--polish fits)', 0.01, max(pg) if pg else np.nan, 0, 'le',
       '' if pg else 'no polished fit (--polish none, or scipy missing)')
    return K


def print_checks(K):
    print('\n------------------------------- A11 checks -------------------------------')
    for k in K:
        print('%-5s %-22s got %s | expected %s' % (k['status'], k['check'], k['got'], k['expected']))
        print('      %s  [A11]' % k['what'])
        if k['note']:
            print('      note: %s' % k['note'])
    st = [k['status'] for k in K]
    print('PASS %d   FAIL %d   SKIP %d   INFO %d' % tuple(st.count(s) for s in ('PASS', 'FAIL', 'SKIP', 'INFO')))
    print('---------------------------------------------------------------------------')


# ------------------------------------------------------------------------- tables
def tables(A, cfg):
    """A11_fits.csv (every fit's parameters and logL, bootstrap and scores) and A11_table.csv (binned
    counts and hits per seed and pooled)"""
    md = [m for m in MODES_ALL if m in A]
    if not md:
        return
    nWm = max(A[m]['W'].shape[0] for m in md)
    jw = lambda p: ['%s %d' % (p, j + 1) for j in range(nWm)]
    pad = lambda v: list(np.asarray(v, float).ravel()) + [np.nan] * (nWm - np.size(v))
    head = (['mode', 'definition', 'primary', 'fit', 'records', 'fit cells', 'seeds', 'windows', 'logL', 'logL - free',
             'k', 's0', 'gamma', 'eta'] + jw('f window') + jw('h window') + jw('S* window') + jw('S* 2.5% window')
            + jw('S* 97.5% window') + ['gamma boot 2.5%', 'gamma boot 97.5%', 'failed bootstrap fits',
                                       'leave-one-seed-out gamma', 'score raw lnS', 'score raw 2.5%', 'score raw 97.5%',
                                       'score u', 'score u 2.5%', 'score u 97.5%', 'score u - raw',
                                       'score u - raw 2.5%', 'score u - raw 97.5%', 'starts converged',
                                       'starts within 0.01 of the best', 'polish gain', 'verdict',
                                       'alignment score vs model'])
    rows = []
    for mode in md:
        o = A[mode]
        wt = ' '.join('%g-%g' % (a, b) for a, b in o['W'])
        for key, r in zip(o['keys'], o['d']):
            for q in FIT_KINDS:
                F = r['fit'][q]; isF = q == 'free'; isP = q == 'pw'
                sc = [np.nan] * 9; gci = [np.nan, np.nan]; fail = np.nan; lo = ''; sci = np.full((2, nWm), np.nan)
                if isF:
                    gci = list(r['gamma_ci']); fail = r['boot_fail_free']
                    lo = ' '.join('%.4g' % v for v in r['loso_gamma'])
                if isP:
                    sci[:, :r['sstar_ci'].shape[1]] = r['sstar_ci']; fail = r['boot_fail_pw']
                    sc = ([r['score_raw']] + list(r['score_raw_ci']) + [r['score_u']] + list(r['score_u_ci'])
                          + [r['score_diff']] + list(r['score_diff_ci']))
                rows.append([mode, key, int(key == o['primary']), q, F['n'], F['ncells'], seeds_text(o['seeds']), wt,
                             F['LL'], F['LL'] - r['fit']['free']['LL'], F['k'], F['s0'], F['gamma'], F['eta']]
                            + pad(F['f']) + pad(F['h']) + pad(F['sstar']) + list(sci[0]) + list(sci[1])
                            + [gci[0], gci[1], fail, lo] + sc
                            + [F['nstart_ok'], F['nstart_best'], F['polish_gain'], r['verdict'] if isF else '',
                               r['agree'] if isF else ''])
    write_csv(os.path.join(cfg.out, 'A11_fits.csv'), head, rows)
    head = ['mode', 'definition', 'axis', 'seed', 'window from', 'window to', 'bin from', 'bin to', 'records',
            'inside a branch', 'chance']
    rows = []
    for mode in md:
        o = A[mode]
        for di, key in enumerate(o['keys']):
            for name in ('raw', 'u'):
                Bx = o['bins'][name]
                for s in [None] + list(range(len(o['seeds']))):
                    if s is None:
                        N = Bx['N'].sum(axis=0); H = Bx['H'][..., di].sum(axis=0); sl = 'all'
                    else:
                        N = Bx['N'][s]; H = Bx['H'][s, :, :, di]; sl = o['seeds'][s]
                    for j in range(N.shape[0]):
                        for b in np.flatnonzero(N[j] > 0):
                            rows.append([mode, key, 'ln S' if name == 'raw' else 'u = ln S - ln S_drift(t)', sl,
                                         o['W'][j, 0], o['W'][j, 1], Bx['lo'][b], Bx['lo'][b] + o['bins']['bin'],
                                         N[j, b], H[j, b], H[j, b] / N[j, b]])
    write_csv(os.path.join(cfg.out, 'A11_table.csv'), head, rows)
    print('A11 tables: A11_fits.csv and A11_table.csv in %s' % cfg.out)


# ------------------------------------------------------------------------- figures
def _ci(v, ci):
    return '%.3g [%.3g, %.3g]' % (v, ci[0], ci[1])


def wilson(h, n):
    """binomial 95% interval (Wilson); treats the trials as independent"""
    z = 1.959964
    with np.errstate(invalid='ignore', divide='ignore'):
        p = h / n
        den = 1 + z ** 2 / n; cen = (p + z ** 2 / (2 * n)) / den
        hw = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / den
    return cen - hw, cen + hw


def fig_ab(plt, A, cfg, mode, which):
    """A11a (raw ln S) / A11b (u): chance per bin and window, primary definition, with each window's
    curve from the free fit at that window's mean ln S_drift(t)"""
    if mode not in A:
        return None, None, None
    o = A[mode]; dp = o['keys'].index(o['primary']); r = o['d'][dp]; F = r['fit']['free']; nW = o['W'].shape[0]
    dci = r['score_diff_ci']
    if np.isnan(r['score_diff']) or np.any(np.isnan(dci)):
        lowr = 'alignment score not computed for both axes'
    elif dci[0] > 0:
        lowr = 'windows line up better on raw ln S (as H_raw predicts)'
    elif dci[1] < 0:
        lowr = 'windows line up better on u (as H_drift predicts)'
    else:
        lowr = 'no clear difference in how the windows line up'
    ttl = '%s: %s; score raw %s, u %s, u - raw %s' % (mode, lowr, _ci(r['score_raw'], r['score_raw_ci']),
                                                      _ci(r['score_u'], r['score_u_ci']), _ci(r['score_diff'], dci))
    sub = ('%s, %s, %s %s, %s. Points: bins of %.2f with >= %d records (all seeds); bars: binomial 95%% (%s treated '
           'as independent; see A11c for the seed bootstrap); lines: free fit (gamma = %.2f) at each window\'s mean '
           'ln S_drift(t), dotted where the window has no drawn bin. Score: variance of (p - f_j)/(h_j - f_j) across '
           'windows (per-window fit), mean over bins in >= 3 windows; '
           '[seed bootstrap 95%%]. %s.%s'
           % (mode, seeds_text(o['seeds']), big(o['ncaus']), cfg.unit, o['primary'], cfg.bin, cfg.min_bin, cfg.unit,
              F['gamma'], r['agree'], cfg.unit_note))
    Bx = o['bins'][which]
    N = Bx['N'].sum(axis=0); H = Bx['H'][..., dp].sum(axis=0)
    xc = Bx['lo'] + cfg.bin / 2
    okA = N >= cfg.min_bin
    if not okA.any() or not F['ok']:
        return None, None, None
    f, ax = _fig(plt, ttl, sub)
    filled = np.flatnonzero(okA.any(axis=0))
    xr = (Bx['lo'][filled.min()], Bx['lo'][filled.max()] + cfg.bin)
    xs = np.linspace(xr[0], xr[1], 200)
    cols = steps(nW); rows = []
    shift = lambda j: 0.0 if which == 'raw' else o['zbar'][j]
    for j in range(nW):
        ok = okA[j]
        with np.errstate(invalid='ignore', divide='ignore'):
            p = H[j] / N[j]
        lo, hi = wilson(H[j], N[j])
        ax.vlines(xc[ok], lo[ok], hi[ok], color=cols[j], lw=1)
        ax.plot(xc[ok], p[ok], 'o', color=cols[j], ms=4,
                label='cycles %g-%g (%s %s)' % (o['W'][j, 0], o['W'][j, 1], big(o['nj'][j]), cfg.unit))
        Pc = F['f'][j] + (F['h'][j] - F['f'][j]) / (1 + np.exp(F['k'] * (xs + shift(j) - F['s0'] - F['gamma'] * o['zbar'][j])))
        ins = np.zeros(xs.size, bool)
        if ok.any():
            ins = (xs >= Bx['lo'][ok].min()) & (xs <= Bx['lo'][ok].max() + cfg.bin)
        ax.plot(xs, np.where(ins, Pc, np.nan), '-', color=cols[j], lw=1.8)
        ax.plot(xs, np.where(ins, np.nan, Pc), ':', color=cols[j], lw=1.0)    # beyond the window's data
        Pb = F['f'][j] + (F['h'][j] - F['f'][j]) / (1 + np.exp(F['k'] * (xc + shift(j) - F['s0'] - F['gamma'] * o['zbar'][j])))
        for b in np.flatnonzero(N[j] > 0):
            rows.append([o['W'][j, 0], o['W'][j, 1], Bx['lo'][b], Bx['lo'][b] + cfg.bin, N[j, b], H[j, b], p[b], lo[b],
                         hi[b], int(ok[b]), Pb[b], o['zbar'][j]])
    ax.set_xlim(*xr); ax.set_ylim(0, 1)
    ax.set_xlabel('ln S at the record' if which == 'raw' else 'u = ln(S / S_drift(t)) at the record')
    ax.set_ylabel('chance the record is inside a branch')
    ax.legend(loc='upper right')
    head = ['window from', 'window to', 'bin from', 'bin to', 'records', 'inside a branch', 'chance', 'binomial 95% low',
            'binomial 95% high', 'drawn (>= min-bin)', 'free fit at bin centre', 'window mean ln S_drift(t)']
    return f, head, rows


def fig_c(plt, A, cfg, mode):
    """A11c: S*_j (per-window fit) with seed-bootstrap 95% intervals against the window middle, log y;
    H_raw flat at the record-weighted geometric mean, H_drift proportional to S_drift(t) through it"""
    if mode not in A:
        return None, None, None
    o = A[mode]; r = o['d'][o['keys'].index(o['primary'])]; pw = r['fit']['pw']; F = r['fit']['free']
    if not pw['ok']:
        return None, None, None
    nW = o['W'].shape[0]; nj = o['nj']; mid = o['mid']
    gm = float(np.exp(np.sum(nj * np.log(pw['sstar'])) / np.sum(nj)))
    tb = float(np.sum(nj * mid) / np.sum(nj))
    ttl = '%s: %s; logL raw - free %.1f, drift - free %.1f' % (mode, r['verdict'], r['dLL_raw'], r['dLL_drift'])
    sub = ('%s, %s, %s %s, %s. S*_j: per-window fit (shared k, own floor and plateau); bars: seed bootstrap 95%% '
           '(%d resamples, %d distinct seed multisets); leave-one-seed-out gamma %s; linear-t logL - free %.1f. The test '
           'separates "S* fixed" from "S* moves like S_drift", not cause; logL differences are descriptive (no '
           'p-values).%s'
           % (mode, seeds_text(o['seeds']), big(o['ncaus']), cfg.unit, o['primary'], o['boot'], o['n_multisets'],
              ' '.join('%.2g' % v for v in r['loso_gamma']), r['dLL_lint'], cfg.unit_note))
    f, ax = _fig(plt, ttl, sub)
    cols = steps(nW)
    tt = np.linspace(o['W'][0, 0], o['W'][-1, 1], 200)
    ax.plot([o['W'][0, 0], o['W'][-1, 1]], [gm, gm], '--', color=INK, lw=1.4, label='H_raw: S* fixed at %.3g' % gm)
    ax.plot(tt, gm * sdrift(tt, cfg.tau) / sdrift(tb, cfg.tau), ':', color=INK, lw=1.8,
            label='H_drift: S* proportional to S_drift(t)')
    ax.plot(tt, np.exp(F['s0'] + F['gamma'] * np.log(sdrift(tt, cfg.tau))), '-', color=GRAY, lw=1.4,
            label='free fit: ln S* = %.2f + %.2f ln S_drift(t)' % (F['s0'], F['gamma']))
    rows = []
    for j in range(nW):
        ax.vlines(mid[j], r['sstar_ci'][0, j], r['sstar_ci'][1, j], color=cols[j], lw=1.4)
        ax.plot(mid[j], pw['sstar'][j], 'o', color=cols[j], ms=6,
                label='cycles %g-%g: S* %.3g [%.3g, %.3g]' % (o['W'][j, 0], o['W'][j, 1], pw['sstar'][j],
                                                              r['sstar_ci'][0, j], r['sstar_ci'][1, j]))
        rows.append([o['W'][j, 0], o['W'][j, 1], mid[j], nj[j], pw['sstar'][j], r['sstar_ci'][0, j], r['sstar_ci'][1, j],
                     float(sdrift(mid[j], cfg.tau))])
    ax.set_yscale('log'); ax.set_xlim(o['W'][0, 0], o['W'][-1, 1])
    ax.set_xlabel('birth time t (cycles); points at the window middle')
    ax.set_ylabel('S* (where the chance has fallen halfway)')
    ax.legend(loc='upper left')
    head = ['window from', 'window to', 'window middle', 'records', 'S* (per-window fit)', 'S* 2.5%', 'S* 97.5%',
            'S_drift(middle)']
    return f, head, rows


def fig_d(plt, A, cfg):
    """A11d: gamma (free fit) with its seed-bootstrap interval for every definition and mode"""
    md = [m for m in MODES_ALL if m in A]
    if not md:
        return None, None, None
    lab, g, lo, hi, pri, mc, rows = [], [], [], [], [], [], []
    for mode in md:
        o = A[mode]
        for key, r in zip(o['keys'], o['d']):
            isP = mode == 'annealed' and key == o['primary']
            lab.append('%s %s%s' % (mode, key, '  (PRIMARY)' if isP else ''))
            g.append(r['fit']['free']['gamma']); lo.append(r['gamma_ci'][0]); hi.append(r['gamma_ci'][1])
            pri.append(isP); mc.append(MODE_COL[mode])
            rows.append([mode, key, int(isP), r['fit']['free']['gamma'], r['gamma_ci'][0], r['gamma_ci'][1],
                         ' '.join('%.4g' % v for v in r['loso_gamma']), r['dLL_raw'], r['dLL_drift'], r['dLL_lint'],
                         r['verdict']])
    ip = [i for i, p in enumerate(pri) if p]
    ttl = ('Primary (annealed, %s): %s' % (A['annealed']['primary'], rows[ip[0]][10]) if ip else
           'gamma per definition and mode (the primary, annealed, was not computed)')
    sub = ('gamma of the free fit, ln S* = s0 + gamma ln S_drift(t); bars: seed bootstrap 95%%; gamma = 0: S* fixed '
           '(H_raw); gamma = 1: S* moves like S_drift (H_drift); %d rows (every definition and mode, none selected); the '
           'primary row is marked.%s' % (len(g), cfg.unit_note))
    f, ax = _fig(plt, ttl, sub)
    f.subplots_adjust(left=0.36)
    n = len(g); y = np.arange(1, n + 1)
    for i in range(n):
        ax.plot([lo[i], hi[i]], [y[i], y[i]], '-', color=mc[i], lw=2.6 if pri[i] else 1.4)
        ax.plot(g[i], y[i], 'D' if pri[i] else 'o', color=mc[i], ms=8 if pri[i] else 4)
    for mode in md:
        ax.plot([], [], 'o', color=MODE_COL[mode], ms=4, label=mode)
    ax.plot([0, 0], [0, n + 1], '--', color=INK, lw=1.2, label='H_raw: gamma = 0')
    ax.plot([1, 1], [0, n + 1], ':', color=INK, lw=1.6, label='H_drift: gamma = 1')
    ax.set_yticks(y); ax.set_yticklabels(lab, fontsize=7); ax.set_ylim(n + 1, 0)
    ax.set_xlabel('gamma (free fit) with seed-bootstrap 95% interval')
    ax.legend(loc='lower right')
    head = ['mode', 'definition', 'primary', 'gamma', 'gamma boot 2.5%', 'gamma boot 97.5%', 'leave-one-seed-out gamma',
            'logL raw - free', 'logL drift - free', 'logL linear-t - free', 'verdict']
    return f, head, rows


def figures(A, cfg):
    plt = _plt()
    md = [m for m in MODES_ALL if m in A]
    L = []
    L += [('A11a_%s_raw' % m, lambda m=m: fig_ab(plt, A, cfg, m, 'raw')) for m in md]
    L += [('A11b_%s_drift' % m, lambda m=m: fig_ab(plt, A, cfg, m, 'u')) for m in md]
    L += [('A11c_%s_Sstar' % m, lambda m=m: fig_c(plt, A, cfg, m)) for m in md]
    L += [('A11d_gamma_by_definition', lambda: fig_d(plt, A, cfg))]
    pre = [p for p in cfg.figs if p.startswith('A11')]
    if pre:
        L = [(n, fn) for n, fn in L if any(n.startswith(p) for p in pre)]
    os.makedirs(cfg.out, exist_ok=True)
    print('Drawing %d A11 figures ...' % len(L))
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
    print('A11 figures done (%d failed); PNG and CSV in %s' % (nbad, cfg.out))


# ------------------------------------------------------------------------- main
def main(argv=None):
    cfg = parse_args(argv)
    t_all = time.time()
    want = want_keys(cfg) if (cfg.source == 'matlab' or cfg.defs != 'all') else None
    print('A11 (does S* move with birth time?), source %s: %s; %s; windows %s; primary %s; %d resamples (rng %d).'
          % (cfg.source, ', '.join(cfg.modes), seeds_text(cfg.seeds), cfg.windows.tolist(), cfg.primary, cfg.boot,
             cfg.boot_rng))
    if cfg.source == 'matlab' and _h5py() is None:
        raise SystemExit('A11: --source matlab needs h5py (pip install h5py)')
    Z = dict(syn=np.full((2, 1), np.nan), syn_why='needs annealed in --modes', drop=[], lim=np.nan,
             wmax=np.nan)
    A = {}
    for mode in cfg.modes:
        print('\n--- A11 %s ---' % mode)
        M = load_mode(mode, cfg, want)
        if not M['seeds']:
            print('A11 %s: skipped (%s).' % (mode, M['why']))
            continue
        if cfg.primary not in M['keys']:
            raise SystemExit('A11 %s: the primary definition %s is not in the files (--primary)' % (mode, cfg.primary))
        W, drop, lim = use_windows(cfg, M['Cf'])
        Z['drop'] = sorted(set(Z['drop']) | {tuple(v) for v in drop})
        Z['lim'] = lim if np.isnan(Z['lim']) else min(Z['lim'], lim)
        Z['wmax'] = W[-1, 1] if np.isnan(Z['wmax']) else max(Z['wmax'], W[-1, 1])
        if mode == 'annealed':
            Z['syn'] = synthetic(M, W, cfg); Z['syn_why'] = ''
            print('  A11-synthetic: mean recovered gamma %.3f (truth 0) and %.3f (truth 1)'
                  % tuple(np.nanmean(Z['syn'], axis=1)))
        A[mode] = one_mode(M, W, cfg)
        del M
    if not A:
        raise SystemExit('A11: no files with the data A11 needs for %s' % ', '.join(cfg.modes))
    print_results(A, cfg)
    K = checks(A, cfg, Z)
    os.makedirs(cfg.out, exist_ok=True)
    print_checks(K)
    write_csv(os.path.join(cfg.out, 'checks_a11.csv'), ['check', 'status', 'got', 'expected', 'what', 'source', 'note'],
              [[k[c] for c in ('check', 'status', 'got', 'expected', 'what', 'source', 'note')] for k in K])
    tables(A, cfg)
    if not cfg.no_figures:
        figures(A, cfg)
    print('A11 finished in %.1f min; results in %s' % ((time.time() - t_all) / 60, cfg.out))
    return A, K


if __name__ == '__main__':
    main()
