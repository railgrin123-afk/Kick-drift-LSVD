"""
run_all -- one simulation pass per (mode, seed) feeds every requested analysis.

    python -m kdpy.run_all --check-run --workers 2
    python -m kdpy.run_all --analyses 1,2,3,4,6a,6b --modes annealed,quenched --seeds 0-4 \
        --cycles 40 --dy 2 --workers 4
    python -m kdpy.run_all --analyses 5 --workers 4                 # annealed seeds 0-19, 60 cycles

For each (mode, seed): the kicks (MATLAB stream), then -- only if some analysis
needs them, and for the longest run any of them needs -- the bands, the tracer
lattice and the exact centre-line caustic counts. Each analysis cuts what it
needs from that pass and saves its raw numbers to out/<analysis>/<mode>_seed<k>.npz.
Then every analysis is summarised from those files into results/<analysis>_summary.csv
and figures/<analysis>_*.png, and the checks are printed and saved to results/checks.csv.
"""
import json
import os
import sys
import time
import traceback
import numpy as np
from multiprocessing import Pool

from . import config as CF
from . import engine as E
from . import bands as B
from . import tracers as TR
from . import stats as st
from . import plots
from . import checks
from . import (a1_brightness, a2_stripwidth, a3_cusp_to_branch, a4_cusp_theory, a5_branch_decay,
               a6_dependence, a6_reentry)

MODULES = {'1': a1_brightness, '2': a2_stripwidth, '3': a3_cusp_to_branch, '4': a4_cusp_theory,
           '5': a5_branch_decay, '6a': a6_dependence, '6b': a6_reentry}


def plan(cfg):
    """the simulation each (mode, seed) needs: the union of the analyses' requirements"""
    req = {an: MODULES[an].requirements(cfg) for an in cfg.analyses}
    jobs = {}
    for an, r in req.items():
        for mode in r['modes']:
            for seed in r['seeds']:
                j = jobs.setdefault((mode, seed), dict(mode=mode, seed=int(seed), analyses=[], an_cycles={}, cycles=0,
                                                       bands=0, tracers=0, caustics=0, dependence=0,
                                                       theta=False, place=False))
                j['analyses'].append(an)
                j['an_cycles'][an] = r['cycles']
                j['cycles'] = max(j['cycles'], r['cycles'])
                if r.get('bands'):
                    j['bands'] = max(j['bands'], r['cycles'])
                if r.get('tracers'):
                    j['tracers'] = max(j['tracers'], r['cycles'])
                j['caustics'] = max(j['caustics'], int(r.get('caustics', 0)))
                j['dependence'] = max(j['dependence'], int(r.get('dependence', 0)))
                j['theta'] |= bool(r.get('theta'))
                j['place'] |= bool(r.get('place'))
    order = {'annealed': 0, 'quenched': 1, 'cosine': 2}
    return req, sorted(jobs.values(), key=lambda j: (order.get(j['mode'], 9), j['seed']))


def simulate(job, cfg):
    prm = E.Params(cycles=job['cycles'], mode=job['mode'], seed=job['seed'])
    kicks = E.make_kicks(prm)
    sim = dict(mode=job['mode'], seed=job['seed'], prm=prm, kicks=kicks)
    if job['bands']:
        sim['bands'] = B.run_bands(kicks, prm, cfg, job['bands'])
    if job['tracers']:
        dep_rng = np.random.default_rng(100 + job['seed']) if job['dependence'] else None
        sim['tracers'] = TR.run_tracers(kicks, prm, cfg, job['tracers'], dep_cycles=job['dependence'],
                                        dep_rng=dep_rng, need_theta=job['theta'], need_place=job['place'])
    if job['caustics']:
        sim['caustics'] = np.array([E.caustics_exact(prm, kicks, bd['yc'], job['caustics'], cfg.caustic_max_pieces)[0]
                                    for bd in B.band_defs(cfg)])
    return sim


def raw_path(cfg, an, mode, seed):
    return cfg.path(cfg.out_dir, CF.FOLDERS[an], '%s_seed%d.npz' % (mode, seed))


def work(args):
    job, cfg = args
    t0 = time.time()
    sim = simulate(job, cfg)
    t1 = time.time()
    saved = []
    for an in job['analyses']:
        raw = MODULES[an].per_seed(sim, cfg)
        raw.setdefault('cycles', job['an_cycles'][an])
        raw.update(mode=job['mode'], seed=job['seed'], dy=cfg.dy, line_dens=cfg.line_dens, nsub=cfg.nsub)
        p = raw_path(cfg, an, job['mode'], job['seed'])
        st.save_npz(p, raw)
        saved.append(p)
    return '%s seed %d: simulated %d cycles in %.0f s, analyses %s in %.0f s' % (
        job['mode'], job['seed'], job['cycles'], t1 - t0, ','.join(job['analyses']), time.time() - t1)


def load_raws(cfg, an, r):
    raws, missing = [], []
    for mode in r['modes']:
        for seed in r['seeds']:
            p = raw_path(cfg, an, mode, seed)
            if os.path.exists(p):
                raws.append(st.load_npz(p))
            else:
                missing.append(p)
    return raws, missing


def run_info(raws):
    seeds = {}
    for r in raws:
        seeds.setdefault(str(r['mode']), []).append(int(r['seed']))
    return dict(seeds={m: sorted(v) for m, v in seeds.items()}, cycles=int(raws[0]['cycles']),
                dy=float(raws[0]['dy']), line_dens=int(raws[0]['line_dens']))


def main(argv=None):
    cfg, summarize_only = CF.parse_args(argv)
    req, jobs = plan(cfg)
    os.makedirs(cfg.path(cfg.results_dir), exist_ok=True)
    with open(cfg.path(cfg.results_dir, 'config_used.json'), 'w') as f:
        json.dump(dict(cfg.asdict(), summarize_only=summarize_only), f, indent=1, default=str)
    if not summarize_only:
        print('%d simulation passes (mode, seed), %d worker(s)' % (len(jobs), cfg.workers), flush=True)
        for j in jobs:
            print('  %-9s seed %2d: %2d cycles; bands %d, tracers %d, caustics %d; analyses %s' % (
                j['mode'], j['seed'], j['cycles'], j['bands'], j['tracers'], j['caustics'], ','.join(j['analyses'])),
                flush=True)
        args = [(j, cfg) for j in jobs]
        if cfg.workers > 1:
            with Pool(cfg.workers) as pool:
                for msg in pool.imap_unordered(work, args):
                    print(msg, flush=True)
        else:
            for a in args:
                print(work(a), flush=True)
    summaries = {}
    for an in cfg.analyses:
        raws, missing = load_raws(cfg, an, req[an])
        if missing:
            print('analysis %s: %d raw file(s) missing, e.g. %s' % (an, len(missing), missing[0]), flush=True)
        if not raws:
            continue
        rows, summ = MODULES[an].summarize(raws, cfg)
        summ['info'] = run_info(raws)
        summ['rows'] = rows
        p = cfg.path(cfg.results_dir, '%s_summary.csv' % CF.FOLDERS[an])
        st.write_csv(p, rows)
        print('wrote', p, flush=True)
        for fig in plots.FIGURES[an]:
            try:
                for q in fig(summ, cfg):
                    print('wrote', q, flush=True)
            except Exception:
                print('figure %s failed:' % fig.__name__, flush=True)
                traceback.print_exc()
        summaries[an] = summ
    rows = checks.run_checks(summaries, cfg)
    checks.print_table(rows)
    p = cfg.path(cfg.results_dir, 'checks.csv')
    st.write_csv(p, rows)
    print('wrote', p)
    return 0


if __name__ == '__main__':
    sys.exit(main())
