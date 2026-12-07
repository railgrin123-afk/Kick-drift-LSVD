"""
Analysis 4: where and when do folds form, and how fast do caustics multiply?

Caustics (the robust unit, Fix 1):
  * exact caustic count of each centre line per cycle, raw and cleaned (folds wider than MINPX);
    growth per (band, seed) over CAUSTIC_FIT_SHORT (10-24) and CAUSTIC_FIT (10-30; only where every
    cycle of the window is within the piece budget). P4: against Kaplan's lambda + D/2 and lambda.
  * lambda, D: slopes of the mean and the variance of ln S over the tracer lattice, cycles LAMD_FIT
    (20-60) of a LAMD_CYCLES-cycle tracer run; also over CAUSTIC_FIT (the old comparison).
  * red centre line: raw counts, and raw caustics at every moment of cycles <= FINE_UNTIL (checks).
Weak stretch (P1): the share of tracers with S <= c (c in P1_CUTS) per cycle and its decay over
  LAMD_FIT; the log-normal curve Phi((ln 2 - lambda n) / sqrt(D n)) with the measured lambda, D
  (mean over seeds); the long-time log-normal rate lambda^2 / 2D; a product of independent random
  Jacobians, slopes drawn from the seed's own kicks (tracers.random_matrix_shares,
  np.random.default_rng(RM_SEED)).
Kicks before folds (P3): the kick slope met by every point of each sampled centre line, the exact
  Lagrangian fold map (cycles <= LAG_UNTIL); for every cycle, the mean slope at the last kick (and
  the mean of the last two) over the points that fold during that cycle, against all points.
Cusp births (secondary output; exact_line.exact_cusps, MINPX cleaning) at every isolation in
  CUSP_ISOLATIONS (0, 2, 5, 10 px): births per cycle, first birth, single lens (n_lens =
  1 / (Tau |f1|), f1 the slope the birth's launch point met at kick 1, births of cycles 1-4 with
  f1 < 0), kick slope over the last 1, 2, 3 kicks against all points, births per 1000 px of
  current line length. Every cusp number is reported at every isolation; none is singled out.
kappa = Tau * rms(kick slope) over the first KAPPA_KICKS kicks (and over the run's own kicks).
"""
import warnings
import numpy as np
from scipy.stats import norm
from . import bands as B
from . import engine as E
from . import exact_line as XL
from . import stats as st
from . import tracers as TR

NAME = '4'
EARLY = 4.0
R = B.R
P1_REF_SEEDS = (0, 1, 2, 3, 4)            # drafts/tracers.py
P4_REF_SEEDS = (0, 1, 2)                  # drafts/sim3.py


def requirements(cfg):
    C = int(cfg.cycles)
    return dict(modes=cfg.modes, seeds=cfg.seeds, cycles=C, lines=C, exact=min(C, int(cfg.caustic_nmax)),
                lag=int(cfg.lag_until), cusps=int(cfg.cusp_cycles), tracers=max(C, int(cfg.lamD_cycles)))


def per_seed(sim, cfg):
    prm = sim['prm']
    Tau = prm.Tau
    C = int(cfg.cycles)
    lines, tr, ex = sim['lines'], sim['tracers'], sim['exact']
    nb = len(lines['names'])
    out = dict(Tau=Tau, nsub=int(cfg.nsub), names=lines['names'])
    # ---- kappa
    kk = E.make_kicks(E.Params(cycles=int(cfg.kappa_kicks), mode=sim['mode'], seed=sim['seed']))
    f_k = np.concatenate([E.kick_slopes(k) for k in kk])
    out['kappa'] = float(Tau * np.sqrt(np.mean(f_k ** 2)))
    f_r = np.concatenate([E.kick_slopes(k) for k in sim['kicks'][:C]])
    out['kappa_run'] = float(Tau * np.sqrt(np.mean(f_r ** 2)))
    # ---- tracers: weak stretch, lambda, D
    S = tr['S']
    Ct = S.shape[0] - 1
    cuts = np.array(cfg.p1_cuts, float)
    out['cuts'] = cuts
    out['share'] = np.array([(S <= c).mean(1) for c in cuts])               # cut, cycle
    out['mean_lnS'] = tr['mean_lnS']
    out['var_lnS'] = tr['var_lnS']
    a, b = (int(v) for v in cfg.lamD_fit)
    out['lamD_fit'] = np.array([a, b])
    if Ct >= b:
        Ns = np.arange(a, b + 1)
        out['lam'] = float(np.polyfit(Ns, tr['mean_lnS'][Ns], 1)[0])
        out['D'] = float(np.polyfit(Ns, tr['var_lnS'][Ns], 1)[0])
    else:
        out['lam'] = out['D'] = np.nan
    a2, b2 = (int(v) for v in cfg.caustic_fit)
    N2 = np.arange(a2, b2 + 1)
    N2 = N2[N2 <= Ct]
    out['lam_cf'] = st.slope(N2, tr['mean_lnS'][N2])
    out['D_cf'] = st.slope(N2, tr['var_lnS'][N2])
    # ---- random matrices (P1)
    Crm = min(int(cfg.lamD_cycles), len(sim['kicks']))
    slopes = np.concatenate([E.kick_slopes(k) for k in sim['kicks'][:Crm]])
    out['rm_share'] = TR.random_matrix_shares(slopes, Crm, int(cfg.rm_samples),
                                              np.random.default_rng(int(cfg.rm_seed)), Tau, cuts)
    # ---- exact caustics (P4, checks)
    Ce = min(C, int(cfg.caustic_nmax))
    out['caus_raw'] = np.array([e['raw'][:Ce + 1] for e in ex])
    out['caus_cln'] = np.array([e['cln'][:Ce + 1] for e in ex])
    out['caus_sampled'] = lines['caus_sampled'][:, :Ce + 1]
    out['fine_t'] = ex[0]['fine'][:, 0]
    out['fine_x'] = ex[0]['fine'][:, 1]
    # ---- kicks before folds (P3)
    nk = min(int(cfg.lag_until), C, Ce)
    F = lines['F']
    lt = ex[0]['lag_t']
    keep = lt <= nk + 1e-9
    lt = lt[keep]
    lag = np.array([e['lag_fold'][keep] for e in ex])                     # band, snapshot, launch grid
    out['F_early'] = F[:, :nk]
    out['lag_t'] = lt
    out['lag_fold'] = lag
    grid = np.arange(0, R, 1.0 / cfg.lag_dens)
    gi = np.mod(np.rint(grid * cfg.line_dens).astype(np.int64), R * int(cfg.line_dens))
    mf = np.full((nb, nk), np.nan)
    mf2 = np.full((nb, nk), np.nan)
    ma = np.full((nb, nk), np.nan)
    for k in range(nb):
        lf = lag[k]
        for N in range(1, nk + 1):
            newly = np.zeros(lf.shape[1], bool)
            for i in np.nonzero((lt > N - 1) & (lt <= N))[0]:
                prevf = lf[i - 1] if i > 0 else np.zeros(lf.shape[1], bool)
                newly |= lf[i] & ~prevf
            fN = F[k, N - 1].astype(float)
            fk = fN[gi]
            fk2 = (0.5 * (fN + F[k, max(N - 2, 0)].astype(float)))[gi]
            if newly.any():
                mf[k, N - 1] = fk[newly].mean()
                mf2[k, N - 1] = fk2[newly].mean()
            ma[k, N - 1] = fk.mean()
    out['p3_new_last'] = mf
    out['p3_new_last2'] = mf2
    out['p3_all'] = ma
    # ---- kick slopes of all centre-line points (for the cusp comparison)
    Fd = F[:, :C].astype(float)
    cs = np.concatenate([np.zeros((nb, 1, Fd.shape[2])), np.cumsum(Fd, 1)], 1)
    for m in (1, 2, 3):
        out['all_mean_last%d' % m] = float(((cs[:, m:] - cs[:, :-m]) / m).mean()) if C >= m else np.nan
    out['all_share_neg'] = float((Fd < 0).mean())
    out['line_len'] = lines['line_len']
    # ---- cusp births (secondary)
    isos = np.array(cfg.cusp_isolations, float)
    Cc = int(cfg.cusp_cycles)
    cus = sim['cusps']
    out['isos'] = isos
    out['cusp_cycles'] = Cc
    out['births'] = np.array([XL.births_by_isolation(cu, isos, Cc) for cu in cus]).transpose(1, 0, 2)
    allc = np.vstack([np.c_[np.full(cu.shape[0], k), cu] for k, cu in enumerate(cus)])
    out['cusp'] = {c: allc[:, i] for i, c in enumerate(('band',) + XL.CUSP_COLS)}
    out['cusp']['f_kick1'] = E.slope_at(out['cusp']['launch_x'], sim['kicks'][0]) if allc.shape[0] else np.zeros(0)
    # ---- legacy sampled cusp finder (comparison only)
    lc = lines['legacy_cusps']
    out['legacy'] = bool(cfg.legacy_cusps)
    if cfg.legacy_cusps:
        cyc = np.ceil(lc[:, B.CU['t']] - 1e-9).astype(int) if lc.shape[0] else np.zeros(0, int)
        bd = lc[:, B.CU['band']].astype(int) if lc.shape[0] else np.zeros(0, int)
        out['legacy_births'] = np.array([np.bincount(cyc[bd == k], minlength=C + 1)[:C + 1] for k in range(nb)])
    return out


# ------------------------------------------------------------------ summary helpers
def _rate(Ns, y):
    """-slope of ln y over the cycles Ns (drafts/p1_decay.rate); NaN unless every y > 0"""
    y = np.asarray(y, float)
    if Ns[-1] >= y.size or not np.all(np.isfinite(y[Ns])) or np.any(y[Ns] <= 0):
        return np.nan
    return float(-np.polyfit(Ns, np.log(y[Ns]), 1)[0])


def p1_numbers(R_, cfg):
    """P1: decay of the weak-stretch share and its two comparisons (drafts/p1_decay.py)"""
    a, b = (int(v) for v in cfg.lamD_fit)
    sh = np.array([r['share'] for r in R_])                       # seed, cut, cycle
    rm = np.array([r['rm_share'] for r in R_])
    Ct = sh.shape[2] - 1
    if Ct < b:
        return None
    cuts = [float(c) for c in R_[0]['cuts']]
    Ns = np.arange(a, b + 1)
    lam = float(np.nanmean([r['lam'] for r in R_]))
    D = float(np.nanmean([r['D'] for r in R_]))
    N = np.arange(Ct + 1)
    out = dict(cuts=cuts, N=N, share=sh, rm=rm, lam=lam, D=D, window=(a, b), seeds=[int(r['seed']) for r in R_])
    out['rates'] = np.array([[_rate(Ns, sh[i, j]) for j in range(len(cuts))] for i in range(sh.shape[0])])
    out['rm_rates'] = np.array([[_rate(Ns, rm[i, j]) if rm.shape[2] > b else np.nan for j in range(len(cuts))]
                                for i in range(rm.shape[0])])
    with np.errstate(divide='ignore', invalid='ignore'):
        out['logn'] = {c: np.r_[1.0, norm.cdf((np.log(c) - lam * N[1:]) / np.sqrt(D * N[1:]))] for c in cuts}
    out['logn_rate'] = {c: _rate(Ns, out['logn'][c]) for c in cuts}
    out['longtime'] = lam ** 2 / (2 * D) if D > 0 else np.nan
    if 2.0 in cuts:
        j = cuts.index(2.0)
        out['meas'] = st.mean_sd(out['rates'][:, j])
        out['x_curve'] = out['meas'][0] / out['logn_rate'][2.0]
        out['x_long'] = out['meas'][0] / out['longtime']
        out['rm_rate'] = st.mean_sd(out['rm_rates'][:, j])
        s0 = [i for i, r in enumerate(R_) if int(r['seed']) == 0]
        out['rm_rate_seed0'] = out['rm_rates'][s0[0], j] if s0 else np.nan
    return out


def _growth(y, a, b):
    Ns = np.arange(a, b + 1)
    y = np.asarray(y, float)
    if y.size <= b or not np.all(np.isfinite(y[Ns])) or np.any(y[Ns] <= 0):
        return np.nan
    return float(np.polyfit(Ns, np.log(y[Ns]), 1)[0])


def p4_numbers(R_, cfg, lam, D):
    """P4: exact caustic growth per (band, seed) (drafts/p4_p5.py, first half)"""
    raw = np.concatenate([r['caus_raw'] for r in R_], 0)            # unit, cycle
    cln = np.concatenate([r['caus_cln'] for r in R_], 0)
    out = dict(raw=raw, cln=cln, lam=lam, D=D, kaplan=lam + D / 2, units=raw.shape[0],
               seeds=[int(r['seed']) for r in R_])
    for nm, (a, b) in (('short', cfg.caustic_fit_short), ('long', cfg.caustic_fit)):
        out['g_raw_' + nm] = np.array([_growth(y, int(a), int(b)) for y in raw])
        out['g_cln_' + nm] = np.array([_growth(y, int(a), int(b)) for y in cln])
        out['win_' + nm] = (int(a), int(b))
    with np.errstate(divide='ignore', invalid='ignore'):
        out['geo_raw'] = np.exp(np.log(np.maximum(raw, 1)).mean(0))
        out['geo_cln'] = np.exp(np.log(np.maximum(cln, 1)).mean(0))
    return out


def cusp_numbers(R_, cfg):
    """the cusp births at every isolation"""
    isos = [float(v) for v in R_[0]['isos']]
    Cc = int(R_[0]['cusp_cycles'])
    births = np.array([r['births'] for r in R_])                    # seed, iso, band, cycle
    out = dict(isos=isos, cycles=Cc, births=births, per_iso={})
    for ii, iso in enumerate(isos):
        d = dict(first_t=[], first_x=[], pearson=[], spearman=[], median_ratio=[], lens_points=[],
                 slope_last={1: [], 2: [], 3: []}, share_neg=[], rate=[])
        for r in R_:
            c = r['cusp']
            nb = len(r['names'])
            ok = c['dist'] >= iso
            ft, fx = np.full(nb, np.nan), np.full(nb, np.nan)
            for k in range(nb):
                m = ok & (c['band'] == k)
                if m.any():
                    j = np.nonzero(m)[0][np.argmin(c['t'][m])]
                    ft[k], fx[k] = c['t'][j], c['x'][j]
            d['first_t'].append(ft)
            d['first_x'].append(fx)
            m = ok & (c['t'] < EARLY) & (c['f_kick1'] < 0)
            nl = 1.0 / (r['Tau'] * np.abs(c['f_kick1'][m]))
            tc = c['t'][m]
            d['pearson'].append(st.pearson(tc, nl) if m.sum() > 2 else np.nan)
            d['spearman'].append(st.spearman(tc, nl) if m.sum() > 2 else np.nan)
            d['median_ratio'].append(float(np.median(tc / nl)) if m.sum() else np.nan)
            d['lens_points'].append((nl, tc))
            Nc = np.ceil(c['t'] - 1e-9).astype(int)
            fl = np.column_stack([c['f_last'], c['f_prev'], c['f_prev2']]) if c['t'].size else np.zeros((0, 3))
            for mm in (1, 2, 3):
                sel = ok & (Nc >= mm)
                d['slope_last'][mm].append(float(fl[sel, :mm].mean()) if sel.any() else np.nan)
            d['share_neg'].append(float(np.mean(c['f_last'][ok] < 0)) if ok.any() else np.nan)
            ll = r['line_len']                                       # band, cycle (start of cycle N is N-1)
            Cr = min(Cc, ll.shape[1] - 1)
            bt = r['births'][ii].sum(0)[1:Cr + 1]
            d['rate'].append(1000 * bt / ll[:, :Cr].sum(0))
        for k in ('first_t', 'first_x'):
            d[k] = np.array(d[k])
        for k in ('pearson', 'spearman', 'median_ratio', 'share_neg'):
            d[k] = np.array(d[k], float)
        d['rate'] = np.array(d['rate'])
        out['per_iso'][iso] = d
    return out


def summarize(raws, cfg):
    rows, summ = [], dict(modes={})
    modes = [m for m in ('annealed', 'quenched', 'cosine') if any(r['mode'] == m for r in raws)]
    for mode in modes:
        R_ = sorted([r for r in raws if r['mode'] == mode], key=lambda r: r['seed'])
        seeds = [int(r['seed']) for r in R_]
        sm = dict(seeds=seeds, ref={})

        def add(q, v, ref='', **kw):
            mm, ss = st.mean_sd(v)
            row = dict(mode=mode, quantity=q, mean=mm, spread_over_seeds=ss, seeds=len(R_), reference=ref)
            row.update(kw)
            rows.append(row)
        # kappa
        kap = np.array([r['kappa'] for r in R_])
        sm.update(kappa=kap, kappa_run=np.array([r['kappa_run'] for r in R_]), n0=kap ** (-2.0 / 3.0),
                  kappa_seed={s: float(r['kappa']) for s, r in zip(seeds, R_)})
        add('kappa = Tau * rms(kick slope), first %d kicks' % cfg.kappa_kicks, kap, '0.3704 (annealed, seed 0)')
        add('kappa over the run\'s own kicks', sm['kappa_run'])
        add('n0 = kappa^(-2/3) (cycles)', sm['n0'])
        # tracers
        sh = np.array([r['share'] for r in R_])
        cuts = [float(c) for c in R_[0]['cuts']]
        sm['share_seed'] = {s: r['share'] for s, r in zip(seeds, R_)}
        sm['cuts'] = cuts
        if 2.0 in cuts:
            j = cuts.index(2.0)
            for N in (10, 20, 30, 40, 60):
                if N < sh.shape[2]:
                    add('share of tracers with S <= 2 at cycle %d' % N, sh[:, j, N])
        sm['lam_seed'] = {s: float(r['lam']) for s, r in zip(seeds, R_)}
        sm['D_seed'] = {s: float(r['D']) for s, r in zip(seeds, R_)}
        a, b = (int(v) for v in cfg.lamD_fit)
        add('lambda (slope of mean ln S), cycles %d-%d' % (a, b), [r['lam'] for r in R_])
        add('D (slope of variance of ln S), cycles %d-%d' % (a, b), [r['D'] for r in R_])
        add('lambda, cycles %d-%d' % tuple(cfg.caustic_fit), [r['lam_cf'] for r in R_])
        add('D, cycles %d-%d' % tuple(cfg.caustic_fit), [r['D_cf'] for r in R_])
        # P1
        p1 = p1_numbers(R_, cfg)
        sm['p1'] = p1
        if p1 is not None:
            for j, c in enumerate(p1['cuts']):
                add('P1 share with S <= %g: decay per cycle, cycles %d-%d' % ((c,) + p1['window']), p1['rates'][:, j])
                add('P1 log-normal curve, S <= %g: decay per cycle' % c, [p1['logn_rate'][c]])
                add('P1 random matrices, S <= %g: decay per cycle' % c, p1['rm_rates'][:, j])
            add('P1 long-time log-normal rate lambda^2 / 2D', [p1['longtime']])
            if 'x_curve' in p1:
                add('P1 measured / log-normal curve (S <= 2)', [p1['x_curve']])
                add('P1 measured / long-time log-normal rate (S <= 2)', [p1['x_long']])
            if set(P1_REF_SEEDS) <= set(seeds):
                sm['ref']['p1'] = p1_numbers([r for r in R_ if int(r['seed']) in P1_REF_SEEDS], cfg)
        # P4
        lam = float(np.nanmean([r['lam'] for r in R_]))
        D = float(np.nanmean([r['D'] for r in R_]))
        p4 = p4_numbers(R_, cfg, lam, D)
        sm['p4'] = p4
        for nm in ('short', 'long'):
            w = '%d-%d' % p4['win_' + nm]
            add('P4 exact caustic growth per cycle, raw, cycles ' + w, p4['g_raw_' + nm],
                spread='over band x seed', units=p4['units'])
            add('P4 exact caustic growth per cycle, folds > %g px, cycles %s' % (cfg.minpx, w), p4['g_cln_' + nm],
                spread='over band x seed', units=p4['units'])
        add('P4 Kaplan lambda + D/2 (lambda, D over cycles %d-%d)' % (a, b), [p4['kaplan']])
        if set(P4_REF_SEEDS) <= set(seeds):
            ref = [r for r in R_ if int(r['seed']) in P4_REF_SEEDS]
            r1 = [r for r in R_ if int(r['seed']) in P1_REF_SEEDS] if set(P1_REF_SEEDS) <= set(seeds) else None
            lr = float(np.nanmean([r['lam'] for r in r1])) if r1 else np.nan
            Dr = float(np.nanmean([r['D'] for r in r1])) if r1 else np.nan
            sm['ref']['p4'] = p4_numbers(ref, cfg, lr, Dr)
        # old comparison: mean count over bands, then the growth (stage-3 checks)
        a3, b3 = (int(v) for v in cfg.caustic_fit)
        g_old = np.array([_growth(np.nanmean(r['caus_raw'], 0), a3, b3) for r in R_])
        sm['growth_old'] = dict(g=g_old, pred=np.array([r['lam_cf'] + r['D_cf'] / 2 for r in R_]))
        add('caustic growth, mean over bands then fit, cycles %d-%d' % (a3, b3), g_old)
        add('lambda + D/2 over cycles %d-%d' % (a3, b3), sm['growth_old']['pred'])
        # red line, exact counts and the early caustic
        sm['red_raw'] = {s: r['caus_raw'][0] for s, r in zip(seeds, R_)}
        sm['caus_sampled_seed'] = {s: r['caus_sampled'][0] for s, r in zip(seeds, R_)}
        sm['red_fine'] = {s: (r['fine_t'], r['fine_x']) for s, r in zip(seeds, R_)}
        for N in (2, 4, 10, 20, 30):
            add('red centre line: exact raw caustics at cycle %d' % N,
                [r['caus_raw'][0, N] if N < r['caus_raw'].shape[1] else np.nan for r in R_])
            add('red centre line: sampled caustics (%d points per px) at cycle %d' % (cfg.line_dens, N),
                [r['caus_sampled'][0, N] if N < r['caus_sampled'].shape[1] else np.nan for r in R_])
        # P3
        nf = np.concatenate([r['p3_new_last'] for r in R_], 0)
        nf2 = np.concatenate([r['p3_new_last2'] for r in R_], 0)
        na = np.concatenate([r['p3_all'] for r in R_], 0)
        sm['p3'] = dict(new_last=nf, new_last2=nf2, all=na,
                        seed_band={(s, k): (r['p3_new_last'][k], r['p3_all'][k]) for s, r in zip(seeds, R_)
                                   for k in range(r['p3_new_last'].shape[0])})
        ex = [r for r in R_ if int(r['seed']) == 0] or R_[:1]
        sm['p3']['example'] = dict(seed=int(ex[0]['seed']), F=ex[0]['F_early'][0], lag_t=ex[0]['lag_t'],
                                   lag_fold=ex[0]['lag_fold'][0])
        for N in range(1, nf.shape[1] + 1):
            add('P3 mean kick slope at the last kick, points that fold during cycle %d' % N, nf[:, N - 1],
                spread='over band x seed')
            add('P3 same, mean of the last two kicks, cycle %d' % N, nf2[:, N - 1], spread='over band x seed')
            add('P3 all points, cycle %d' % N, na[:, N - 1], spread='over band x seed')
        # cusp births at every isolation (secondary)
        cn = cusp_numbers(R_, cfg)
        sm['cusps'] = cn
        sm['slopes_all'] = {m: np.array([r['all_mean_last%d' % m] for r in R_]) for m in (1, 2, 3)}
        sm['share_neg_all'] = np.array([r['all_share_neg'] for r in R_])
        for iso in cn['isos']:
            d = cn['per_iso'][iso]
            tag = 'cusp births, isolation %g px: ' % iso
            for N in range(1, cn['cycles'] + 1):
                add(tag + 'births per cycle (all bands), cycle %d' % N, cn['births'][:, cn['isos'].index(iso), :, N].sum(1))
            add(tag + 'first birth, mean over bands (cycles)', np.nanmean(d['first_t'], 1))
            add(tag + 'first birth / n0', np.nanmean(d['first_t'], 1) / sm['n0'])
            add(tag + 'single lens: Pearson of t with n_lens (cycles 1-4, f1 < 0)', d['pearson'])
            add(tag + 'single lens: Spearman', d['spearman'])
            add(tag + 'single lens: median t / n_lens', d['median_ratio'])
            for m in (1, 2, 3):
                add(tag + 'mean kick slope over the last %d kick(s)' % m, d['slope_last'][m])
            add(tag + 'share with f < 0 at the last kick', d['share_neg'])
        for m in (1, 2, 3):
            add('all centre-line points: mean kick slope over the last %d kick(s)' % m, sm['slopes_all'][m])
        add('all centre-line points: share with f < 0', sm['share_neg_all'])
        if all(bool(r['legacy']) and 'legacy_births' in r for r in R_):
            sm['legacy_births'] = np.array([r['legacy_births'] for r in R_])    # seed, band, cycle
        summ['modes'][mode] = sm
    return rows, summ
