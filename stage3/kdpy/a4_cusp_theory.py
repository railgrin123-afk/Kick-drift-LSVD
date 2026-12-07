"""
Analysis 4: where and when do cusps form?

  * kick strength kappa = Tau * rms(f) (f = slope of every cell of every kick used);
    first-cusp time per band and seed against n0 ~ kappa^(-2/3).
  * the seed-0 annealed red-band first cusp (x, t): a check that the cusp finder
    matches the reference.
  * single lens: a point that met slope f1 < 0 at the first kick focuses after
    n_lens = 1 / (Tau |f1|) cycles of drift. For cusps born in cycles 1-4 whose
    point met f1 < 0: Pearson and Spearman of t_cusp with n_lens, median t / n_lens.
  * kick slope at cusps: the mean slope the cusp's point met over its last 1, 2, 3
    kicks against all centre-line points (all cycles), and the share with f < 0.
  * detector: at the recorded moment a = 0 so e^r = |c|; |a| at the detection moment
    is at most Tau |c| / NSUB.
  * caustic count growth (exact, piecewise-affine centre lines) against lambda + D/2,
    lambda and D the slopes of the mean and variance of ln S over the tracer lattice,
    all fitted over cycles 10-30.
  * cusps per cycle per 1000 px of current centre-line length.
"""
import numpy as np
from . import bands as B
from . import stats as st

NAME = '4'
EARLY = 4.0


def requirements(cfg):
    return dict(modes=cfg.modes, seeds=cfg.seeds, cycles=cfg.cycles, bands=True, tracers=True,
                caustics=min(cfg.cycles, cfg.caustic_nmax))


def per_seed(sim, cfg):
    bp, tr = sim['bands'], sim['tracers']
    C = cfg.cycles
    Tau = sim['prm'].Tau
    sel = bp['cusps'][:, B.CU['t']] <= C if bp['cusps'].shape[0] else np.zeros(0, bool)
    cu = bp['cusps'][sel]
    cf = bp['cusp_f'][sel][:, :C]
    nb = len(bp['names'])
    f_all = np.concatenate([np.roll(k, -1) - k for k in sim['kicks'][:C]])
    out = dict(kappa=Tau * np.sqrt(np.mean(f_all ** 2)), Tau=Tau, names=bp['names'],
               t=cu[:, B.CU['t']], x=cu[:, B.CU['x']], band=cu[:, B.CU['band']], lnS=cu[:, B.CU['lnS']],
               r=cu[:, B.CU['r']], c=cu[:, B.CU['c']], a_detect_rel=cu[:, B.CU['a_detect_rel']],
               f1=cf[:, 0] if cf.shape[0] else np.zeros(0), nsub=bp['nsub'])
    first_t = np.full(nb, np.nan)
    first_x = np.full(nb, np.nan)
    for k in range(nb):
        m = out['band'] == k
        if m.any():
            j = np.nonzero(m)[0][np.argmin(out['t'][m])]
            first_t[k], first_x[k] = out['t'][j], out['x'][j]
    out['first_t'], out['first_x'] = first_t, first_x
    # kick slopes over the last 1, 2, 3 kicks: cusps and all centre-line points
    ncy = np.sum(np.isfinite(cf), 1)
    F = bp['F'][:, :C].astype(float)                     # band, cycle, point
    cs = np.concatenate([np.zeros((nb, 1, F.shape[2])), np.cumsum(F, 1)], 1)
    for m in (1, 2, 3):
        v = np.full(cf.shape[0], np.nan)
        for i in range(cf.shape[0]):
            if ncy[i] >= m:
                v[i] = cf[i, ncy[i] - m:ncy[i]].mean()
        out['cusp_mean_last%d' % m] = v
        if C >= m:
            allm = (cs[:, m:] - cs[:, :-m]) / m          # band, N = m..C, point
            out['all_mean_last%d' % m] = allm.mean()
        else:
            out['all_mean_last%d' % m] = np.nan
    out['cusp_last'] = np.array([cf[i, ncy[i] - 1] if ncy[i] else np.nan for i in range(cf.shape[0])])
    out['all_share_neg'] = float((F < 0).mean())
    # caustics (exact) and stretch moments of the tracer lattice
    out['caustics'] = sim['caustics'][:, :min(C, cfg.caustic_nmax) + 1]
    out['caus_sampled'] = bp['caus_sampled'][:, :C + 1]
    out['mean_lnS'] = tr['mean_lnS'][:C + 1]
    out['var_lnS'] = tr['var_lnS'][:C + 1]
    # cusps per cycle and line length at the start of each cycle
    cyc = np.ceil(out['t'] - 1e-12).astype(int)
    out['cusps_per_cycle'] = np.array([np.bincount(cyc[out['band'] == k], minlength=C + 1)[:C + 1] for k in range(nb)])
    out['line_len'] = bp['line_len'][:, :C + 1]
    return out


def summarize(raws, cfg):
    rows, summ = [], dict(modes={})
    a, b = cfg.caustic_fit
    modes = [m for m in ('annealed', 'quenched', 'cosine') if any(r['mode'] == m for r in raws)]
    for mode in modes:
        R_ = sorted([r for r in raws if r['mode'] == mode], key=lambda r: r['seed'])
        sm = dict(seeds=[int(r['seed']) for r in R_])
        kap = np.array([r['kappa'] for r in R_])
        n0 = kap ** (-2.0 / 3.0)
        ft = np.array([r['first_t'] for r in R_])          # seed, band
        sm.update(kappa=kap, n0=n0, first_t=ft)
        rows.append(dict(mode=mode, quantity='kappa = Tau * rms(kick slope)', mean=st.mean_sd(kap)[0],
                         spread_over_seeds=st.mean_sd(kap)[1], reference='about 0.37'))
        rows.append(dict(mode=mode, quantity='n0 = kappa^(-2/3) (cycles)', mean=st.mean_sd(n0)[0],
                         spread_over_seeds=st.mean_sd(n0)[1]))
        rows.append(dict(mode=mode, quantity='first cusp time, mean over bands (cycles)',
                         mean=st.mean_sd(np.nanmean(ft, 1))[0], spread_over_seeds=st.mean_sd(np.nanmean(ft, 1))[1]))
        rows.append(dict(mode=mode, quantity='first cusp time / n0', mean=st.mean_sd(np.nanmean(ft, 1) / n0)[0],
                         spread_over_seeds=st.mean_sd(np.nanmean(ft, 1) / n0)[1]))
        s0 = [r for r in R_ if int(r['seed']) == 0]
        if s0:
            sm['red_first'] = (float(s0[0]['first_x'][0]), float(s0[0]['first_t'][0]))
            rows.append(dict(mode=mode, quantity='seed 0, red band, first cusp: x (px)', mean=sm['red_first'][0]))
            rows.append(dict(mode=mode, quantity='seed 0, red band, first cusp: t (cycles)', mean=sm['red_first'][1]))
        # single lens
        per_p, per_s, per_m, pts = [], [], [], []
        for r in R_:
            m = (r['t'] < EARLY) & (r['f1'] < 0)
            nl = 1.0 / (r['Tau'] * np.abs(r['f1'][m]))
            tc = r['t'][m]
            per_p.append(st.pearson(tc, nl) if m.sum() > 2 else np.nan)
            per_s.append(st.spearman(tc, nl) if m.sum() > 2 else np.nan)
            per_m.append(np.median(tc / nl) if m.sum() else np.nan)
            pts.append((nl, tc))
        sm['lens'] = dict(points=pts, pearson=np.array(per_p), spearman=np.array(per_s), median_ratio=np.array(per_m))
        for nm, v in (('single lens: Pearson of t_cusp with n_lens (cycles 1-4, f1 < 0)', per_p),
                      ('single lens: Spearman of t_cusp with n_lens', per_s),
                      ('single lens: median t_cusp / n_lens', per_m)):
            mm, ss = st.mean_sd(v)
            rows.append(dict(mode=mode, quantity=nm, mean=mm, spread_over_seeds=ss))
        # kick slope at cusps
        sm['slopes'] = {}
        for m in (1, 2, 3):
            cv = [np.nanmean(r['cusp_mean_last%d' % m]) for r in R_]
            av = [r['all_mean_last%d' % m] for r in R_]
            sm['slopes'][m] = (np.array(cv), np.array(av))
            rows.append(dict(mode=mode, quantity='mean kick slope over the last %d kick(s): cusps' % m,
                             mean=st.mean_sd(cv)[0], spread_over_seeds=st.mean_sd(cv)[1]))
            rows.append(dict(mode=mode, quantity='mean kick slope over the last %d kick(s): all points' % m,
                             mean=st.mean_sd(av)[0], spread_over_seeds=st.mean_sd(av)[1]))
        sh_c = [np.nanmean(r['cusp_last'] < 0) for r in R_]
        sh_a = [r['all_share_neg'] for r in R_]
        sm['share_neg'] = (np.array(sh_c), np.array(sh_a))
        rows.append(dict(mode=mode, quantity='share with f < 0 at the last kick: cusps', mean=st.mean_sd(sh_c)[0],
                         spread_over_seeds=st.mean_sd(sh_c)[1]))
        rows.append(dict(mode=mode, quantity='share with f < 0 at the last kick: all points', mean=st.mean_sd(sh_a)[0],
                         spread_over_seeds=st.mean_sd(sh_a)[1]))
        # detector
        adr = max([np.max(r['a_detect_rel']) if r['a_detect_rel'].size else 0 for r in R_])
        er = max([np.max(np.abs(r['r'] - np.log(np.abs(r['c'])))) if r['c'].size else 0 for r in R_])
        sm['detector'] = (adr, er, R_[0]['Tau'] / R_[0]['nsub'])
        rows.append(dict(mode=mode, quantity='detector: largest |a| / |c| at the detection moment', mean=adr,
                         reference='at most Tau/NSUB = %.4f' % sm['detector'][2]))
        rows.append(dict(mode=mode, quantity='detector: largest |r - ln|c|| at the recorded moment', mean=er,
                         reference='0 (e^r = |c| when a = 0)'))
        # caustic growth against lambda + D/2
        g, lam, D = [], [], []
        Ns = np.arange(a, b + 1)
        for r in R_:
            cc = np.nanmean(r['caustics'], 0)
            okN = Ns[Ns < cc.size]
            g.append(st.growth_rate(okN, cc[okN]) if okN.size >= 3 else np.nan)
            lam.append(st.slope(Ns[Ns < r['mean_lnS'].size], r['mean_lnS'][Ns[Ns < r['mean_lnS'].size]]))
            D.append(st.slope(Ns[Ns < r['var_lnS'].size], r['var_lnS'][Ns[Ns < r['var_lnS'].size]]))
        g, lam, D = np.array(g), np.array(lam), np.array(D)
        sm['growth'] = dict(g=g, lam=lam, D=D, pred=lam + D / 2,
                            counts=np.array([np.nanmean(r['caustics'], 0) for r in R_]))
        for nm, v in (('caustic count growth per cycle (exact, cycles %d-%d)' % (a, b), g),
                      ('lambda (slope of mean ln S)', lam), ('D (slope of variance of ln S)', D),
                      ('lambda + D/2', lam + D / 2)):
            mm, ss = st.mean_sd(v)
            rows.append(dict(mode=mode, quantity=nm, mean=mm, spread_over_seeds=ss))
        # cusps per cycle per 1000 px of current line length
        C = R_[0]['line_len'].shape[1] - 1
        rate = np.array([1000 * r['cusps_per_cycle'][:, 1:].sum(0) / r['line_len'][:, :-1].sum(0) for r in R_])
        sm['cusp_rate'] = rate
        for N in range(1, C + 1):
            mm, ss = st.mean_sd(rate[:, N - 1])
            rows.append(dict(mode=mode, quantity='cusps per cycle per 1000 px of current line length', cycle=N,
                             mean=mm, spread_over_seeds=ss))
        summ['modes'][mode] = sm
    return rows, summ
