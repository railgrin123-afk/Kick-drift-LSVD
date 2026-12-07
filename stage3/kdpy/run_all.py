"""
run_all -- one simulation pass per (mode, seed) feeds every requested analysis.

    python -m kdpy.run_all --check-run --root runs/check
    python -m kdpy.run_all --analyses 1,2,3,4,6a,6b --modes annealed,quenched --seeds 0-4 \
        --cycles 40 --dy 2 --workers 2
    python -m kdpy.run_all --analyses 5 --dy 2 --workers 2          # annealed seeds 0-19, 60 cycles

For each (mode, seed): the kicks (MATLAB stream), then -- only if some analysis needs them,
and for the longest run any of them needs -- the band material maps, the sampled centre lines,
the single-line / thin-band maps, the exact centre-line caustic tracks, the exact cusp births
and the tracer lattice. Each analysis cuts what it needs from that pass and saves its raw
numbers to out/<analysis>/<mode>_seed<k>.npz. Then every analysis is summarised from those files
into results/<analysis>_summary.csv and figures/*.png; the checks go to results/checks.csv.

Workers: concurrent.futures.ProcessPoolExecutor. While a pass runs, its marker file
out/_running/<mode>_seed<k>.txt exists; a worker killed by the system (out of memory) leaves its
marker behind, so the error can name the (mode, seed) it was running. Before starting, the
memory each pass needs is estimated and --workers above (available RAM / GB_PER_WORKER) is
refused unless --force.
"""
import json
import os
import sys
import time
import traceback
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool

from . import config as CF
from . import engine as E
from . import bands as B
from . import exact_line as XL
from . import tracers as TR
from . import stats as st
from . import plots
from . import checks
from . import (a1_brightness, a2_stripwidth, a3_cusp_to_branch, a4_cusp_theory, a5_branch_decay,
               a6_dependence, a6_reentry)

MODULES = {'1': a1_brightness, '2': a2_stripwidth, '3': a3_cusp_to_branch, '4': a4_cusp_theory,
           '5': a5_branch_decay, '6a': a6_dependence, '6b': a6_reentry}
# parts of a simulation pass; each value is the number of cycles needed (0 = not needed).
# 'lag' is the Lagrangian fold map of the exact tracks (cycles <= lag).
PARTS = ('bands', 'lines', 'thick', 'exact', 'cusps', 'tracers', 'dependence', 'lag')


def plan(cfg):
    """the simulation each (mode, seed) needs: the union of the analyses' requirements"""
    req = {an: MODULES[an].requirements(cfg) for an in cfg.analyses}
    jobs = {}
    for an, r in req.items():
        for mode in r['modes']:
            for seed in r['seeds']:
                j = jobs.setdefault((mode, int(seed)), dict(mode=mode, seed=int(seed), analyses=[], an_cycles={},
                                                            cycles=0, theta=False, place=False,
                                                            **{p: 0 for p in PARTS}))
                j['analyses'].append(an)
                j['an_cycles'][an] = int(r['cycles'])
                for p in PARTS:
                    j[p] = max(j[p], int(r.get(p, 0) or 0))
                j['theta'] |= bool(r.get('theta'))
                j['place'] |= bool(r.get('place'))
                j['cycles'] = max([j['cycles'], int(r['cycles'])] + [j[p] for p in PARTS if p != 'lag'])
    order = {'annealed': 0, 'quenched': 1, 'cosine': 2}
    return req, sorted(jobs.values(), key=lambda j: (order.get(j['mode'], 9), j['seed']))


def simulate(job, cfg):
    prm = E.Params(cycles=job['cycles'], mode=job['mode'], seed=job['seed'])
    kicks = E.make_kicks(prm)
    sim = dict(mode=job['mode'], seed=job['seed'], prm=prm, kicks=kicks)
    ycs = [bd['yc'] for bd in B.band_defs(cfg)]
    if job['bands']:
        sim['bands'] = B.run_bands(kicks, prm, cfg, job['bands'])
    if job['lines']:
        sim['lines'] = B.run_centre_lines(kicks, prm, cfg, job['lines'], legacy=cfg.legacy_cusps)
    if job['thick']:
        sim['thick'] = B.thickness_maps(kicks, prm, cfg, job['thick'])
    if job['exact']:
        sim['exact'] = [XL.track(kicks, prm, yc, cfg, job['exact'], lag_until=job['lag']) for yc in ycs]
    if job['cusps']:
        sim['cusps'] = [XL.exact_cusps(kicks, prm, yc, job['cusps'], NS=int(cfg.nsub), minpx=float(cfg.minpx),
                                       iso=0.0, max_pieces=float(cfg.max_pieces))[0] for yc in ycs]
    if job['tracers']:
        dep_rng = np.random.default_rng(100 + job['seed']) if job['dependence'] else None
        sim['tracers'] = TR.run_tracers(kicks, prm, cfg, job['tracers'], dep_cycles=job['dependence'],
                                        dep_rng=dep_rng, need_theta=job['theta'], need_place=job['place'])
    return sim


# ------------------------------------------------------------------ memory
BYTES_PER_PIECE = 300          # exact line: ~35 float64 arrays of the piece count at the peak of a kick
PIECE_GROWTH = 0.3             # pieces ~ 1920 exp(0.3 N): a rough guess, capped at MAX_PIECES


def estimate_gb(job, cfg):
    """rough peak memory of one pass (GB); see BYTES_PER_PIECE / PIECE_GROWTH"""
    R = B.R
    nbd = len(B.band_defs(cfg))
    NS = int(cfg.nsub)
    strips = sum(R // int(w) for w in cfg.strip_widths)
    gb = 0.3                                                  # interpreter, numpy, kicks, temporaries
    if job['bands']:
        gb += 3 * nbd * (job['bands'] * NS + 1) * strips * 4 / 1e9
    if job['thick']:
        gb += len(B.rows_series(cfg)) * nbd * (job['thick'] * NS + 1) * strips * 4 / 1e9
        gb += max(n * B.row_density(cfg, n) for n in B.rows_series(cfg)) * R * 8 * 6 / 1e9
    if job['lines']:
        gb += nbd * job['lines'] * R * int(cfg.line_dens) * 4 / 1e9 + R * int(cfg.line_dens) * 8 * 12 / 1e9
    if job['tracers']:
        n = (R // int(cfg.tracer_step)) ** 2
        per = 8 + (4 if job['theta'] else 0) + (2 if job['place'] else 0)
        gb += (job['tracers'] + 1) * n * per / 1e9 + 20 * n * 8 / 1e9
        if '4' in job['analyses']:
            gb += 12 * int(cfg.rm_samples) * 8 / 1e9
    nx = max(job['exact'], job['cusps'])
    if nx:
        pieces = min(float(cfg.max_pieces), R * np.exp(PIECE_GROWTH * nx))
        gb += pieces * BYTES_PER_PIECE / 1e9
    return gb


def available_gb():
    """available RAM in GB: /proc/meminfo, else psutil, else sysconf; None if unknown"""
    try:
        with open('/proc/meminfo') as f:
            for line in f:
                if line.startswith('MemAvailable:'):
                    return int(line.split()[1]) * 1024 / 1e9
    except (OSError, ValueError, IndexError):
        pass
    try:
        import psutil
        return psutil.virtual_memory().available / 1e9
    except Exception:
        pass
    try:
        return os.sysconf('SC_AVPHYS_PAGES') * os.sysconf('SC_PAGE_SIZE') / 1e9
    except (ValueError, OSError, AttributeError):
        return None


# ------------------------------------------------------------------ one pass
def raw_path(cfg, an, mode, seed):
    return cfg.path(cfg.out_dir, CF.FOLDERS[an], '%s_seed%d.npz' % (mode, seed))


def marker_dir(cfg):
    return cfg.path(cfg.out_dir, '_running')


def settings_of(cfg):
    """every numeric setting (numbers, and tuples / lists of numbers such as LAMD_FIT or P7_WINDOWS),
    saved with each raw file (the checks compare against these)"""
    out = {}
    for k, v in cfg.asdict().items():
        if isinstance(v, (bool, int, float)):
            out[k] = v
        elif isinstance(v, (tuple, list)) and len(v):
            try:
                a = np.asarray(v, float)
            except (TypeError, ValueError):
                continue
            out[k] = a
    return out


def work(args):
    job, cfg = args
    mk = os.path.join(marker_dir(cfg), '%s_seed%d.txt' % (job['mode'], job['seed']))
    os.makedirs(os.path.dirname(mk), exist_ok=True)
    with open(mk, 'w') as f:
        f.write('pid %d, started %s\n' % (os.getpid(), time.strftime('%Y-%m-%d %H:%M:%S')))
    try:
        t0 = time.time()
        sim = simulate(job, cfg)
        t1 = time.time()
        for an in job['analyses']:
            raw = MODULES[an].per_seed(sim, cfg)
            raw.setdefault('cycles', job['an_cycles'][an])
            raw.update(mode=job['mode'], seed=job['seed'], dy=cfg.dy, line_dens=cfg.line_dens, nsub=cfg.nsub,
                       settings=settings_of(cfg))
            st.save_npz(raw_path(cfg, an, job['mode'], job['seed']), raw)
        msg = '%s seed %d: simulated %d cycles in %.0f s, analyses %s in %.0f s' % (
            job['mode'], job['seed'], job['cycles'], t1 - t0, ','.join(job['analyses']), time.time() - t1)
    finally:
        try:
            os.remove(mk)
        except OSError:
            pass
    return msg


def run_jobs(jobs, cfg):
    mdir = marker_dir(cfg)
    os.makedirs(mdir, exist_ok=True)
    for fn in os.listdir(mdir):
        try:
            os.remove(os.path.join(mdir, fn))
        except OSError:
            pass
    args = [(j, cfg) for j in jobs]
    if cfg.workers <= 1:
        for a in args:
            try:
                print(work(a), flush=True)
            except Exception as e:
                raise RuntimeError('the pass (%s, seed %d) failed: %s: %s' % (
                    a[0]['mode'], a[0]['seed'], type(e).__name__, e)) from e
        return
    done = 0
    with ProcessPoolExecutor(max_workers=cfg.workers) as ex:
        futs = {ex.submit(work, a): a[0] for a in args}
        for f in as_completed(futs):
            j = futs[f]
            try:
                print(f.result(), flush=True)
                done += 1
            except BrokenProcessPool:
                for g in futs:
                    g.cancel()
                left = sorted(fn[:-4] for fn in os.listdir(mdir) if fn.endswith('.txt'))
                names = ['(%s, seed %s)' % tuple(s.split('_seed')) for s in left]
                if len(names) == 1:
                    who = 'while it was running the pass %s' % names[0]
                elif names:
                    who = 'while these passes were running (the dead worker had one of them): %s' % ', '.join(names)
                else:
                    who = 'while running one of the unfinished passes'
                raise RuntimeError(
                    'A worker process died without a Python error (killed by the system, most likely out of '
                    'memory) %s. %d of %d passes had finished; their raw files are in %s. Run again with fewer '
                    '--workers or a smaller --max-pieces, or run the missing passes alone.' % (
                        who, done, len(futs), cfg.path(cfg.out_dir))) from None
            except Exception as e:
                for g in futs:
                    g.cancel()
                print('the pass (%s, seed %d) failed; waiting for the passes already running to finish' % (
                    j['mode'], j['seed']), flush=True)
                raise RuntimeError('the pass (%s, seed %d) failed in its worker: %s: %s' % (
                    j['mode'], j['seed'], type(e).__name__, e)) from e


# ------------------------------------------------------------------ summaries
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
                dy=float(raws[0]['dy']), line_dens=int(raws[0]['line_dens']),
                settings=dict(raws[0].get('settings', {})))


def main(argv=None):
    cfg, summarize_only = CF.parse_args(argv)
    req, jobs = plan(cfg)
    os.makedirs(cfg.path(cfg.results_dir), exist_ok=True)
    with open(cfg.path(cfg.results_dir, 'config_used.json'), 'w') as f:
        json.dump(dict(cfg.asdict(), summarize_only=summarize_only), f, indent=1, default=str)
    if not summarize_only:
        print('%d simulation passes (mode, seed), %d worker(s)' % (len(jobs), cfg.workers), flush=True)
        est = []
        for j in jobs:
            est.append(estimate_gb(j, cfg))
            print('  %-9s seed %2d: %2d cycles; bands %d, lines %d, thin bands %d, exact %d, cusps %d, tracers %d; '
                  'analyses %s; memory about %.1f GB' % (
                      j['mode'], j['seed'], j['cycles'], j['bands'], j['lines'], j['thick'], j['exact'], j['cusps'],
                      j['tracers'], ','.join(j['analyses']), est[-1]), flush=True)
        avail = available_gb()
        peak = max(est) if est else 0.0
        print('estimated memory per worker: up to %.1f GB (rough: exact lines %d B per piece, budget %.3g pieces); '
              'refusal rule: %.1f GB per worker' % (peak, BYTES_PER_PIECE, cfg.max_pieces, cfg.gb_per_worker),
              flush=True)
        if avail is None:
            print('available RAM: unknown (no /proc/meminfo, psutil or sysconf); not checking --workers', flush=True)
        else:
            limit = avail / cfg.gb_per_worker
            print('available RAM: %.1f GB -> at most %d worker(s) at %.1f GB each' % (avail, int(limit),
                                                                                      cfg.gb_per_worker), flush=True)
            if cfg.workers > 1 and cfg.workers > limit and not cfg.force:
                print('refusing --workers %d: above available RAM / %.1f GB = %.1f. Use fewer workers, or --force.'
                      % (cfg.workers, cfg.gb_per_worker, limit), flush=True)
                return 2
            if cfg.workers <= 1 and peak > avail:
                print('warning: one pass may need more than the available RAM', flush=True)
        run_jobs(jobs, cfg)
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
