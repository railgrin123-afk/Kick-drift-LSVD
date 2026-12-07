"""
config -- every setting in one dataclass, with command-line overrides.

    python -m kdpy.run_all --check-run
    python -m kdpy.run_all --analyses 1,2,3,4,6a,6b --modes annealed,quenched \
        --seeds 0-4 --cycles 40 --dy 2 --workers 4
"""
import argparse
import os
from dataclasses import dataclass, field, asdict

ALL_ANALYSES = ('1', '2', '3', '4', '5', '6a', '6b')
FOLDERS = {'1': 'a1_brightness', '2': 'a2_stripwidth', '3': 'a3_cusp_to_branch', '4': 'a4_cusp_theory',
           '5': 'a5_branch_decay', '6a': 'a6_dependence', '6b': 'a6_reentry'}


@dataclass
class Config:
    # what to run
    analyses: list = field(default_factory=lambda: list(ALL_ANALYSES))
    modes: list = field(default_factory=lambda: ['annealed', 'quenched'])
    seeds: list = field(default_factory=lambda: [0, 1, 2, 3, 4])
    cycles: int = 40                    # Analyses 1, 2, 4 and 6A (1 and 2 also capped at caustic_nmax)
    workers: int = 1
    force: bool = False                 # allow more workers than available RAM / gb_per_worker
    gb_per_worker: float = 2.5
    check_run: bool = False
    # thick band material and amount maps
    dx: float = 0.5                     # material every DX px along the band
    dy: float = 1.0                     # ... and every DY px across it (MATLAB: 1; reference scripts: 2)
    nsub: int = 20                      # moments per cycle
    strip_widths: tuple = (2, 4, 8)     # px per strip of the amount maps
    thresholds: tuple = (1.5, 2.0, 3.0)  # branch: amount >= thr ...
    minlife: float = 1.0                # ... for at least this many cycles
    extra_bands: bool = False           # also rows 890-936 and 1030-1076
    line_dens: int = 4                  # sampled centre line: points per launch px (kick slopes, line length)
    legacy_cusps: bool = False          # also run the old sampled cusp finder (comparison only)
    # exact piecewise centre lines (exact_line.py)
    caustic_nmax: int = 30              # exact caustic track up to this cycle
    max_pieces: float = 8e6             # piece budget; counts are NaN after it is exceeded
    minpx: float = 1.0                  # sign islands narrower than this (px in x) are merged
    caustic_every: int = 5              # caustics recorded every this many moments (5 of 20 = 0.25 cycle)
    lag_until: int = 8                  # Lagrangian fold map up to this cycle
    lag_dens: int = 2                   # ... on a launch grid of this many points per px
    fine_until: int = 3                 # raw caustics at every moment up to this cycle (the red-caustic check)
    caustic_fit: tuple = (10, 30)       # caustic growth and lambda, D fitted over these cycles
    caustic_fit_short: tuple = (10, 24)  # ... and over these (the draft's window)
    cusp_cycles: int = 20               # exact cusp births (secondary output) up to this cycle
    cusp_isolations: tuple = (0, 2, 5, 10)  # px
    fold_cycles: int = 24               # "which folds become branches" (Analysis 3): maps and caustics cut here
    p6_width: int = 2                   # P6: caustics ranked by stretch within windows this many cycles wide
    p7_windows: tuple = ((6, 24), (6, 12), (12, 18), (18, 24))  # P7: first = pooled curves, rest = table
    # single launched lines and band thickness
    single_dens: int = 64               # points per px of a single launched line
    band_rows: tuple = (1, 5, 15, 47)   # thickness series: rows 1 px apart centred on the centre row; () = off
    rows_dens_min: int = 4              # thin bands: points per px per row = max(this, ceil(single_dens / rows))
    # tracers
    tracer_step: int = 4                # px: 480 x 480 = 230,400 parcels
    lamD_fit: tuple = (20, 60)          # lambda, D fitted over these cycles ...
    lamD_cycles: int = 60               # ... from a tracer run this long (Analysis 4)
    kappa_kicks: int = 60               # kappa = Tau * rms(kick slope) over the first this many kicks
    # Analysis 5
    a5_seeds: list = field(default_factory=lambda: list(range(20)))
    a5_cycles: int = 60
    a5_windows: tuple = ((10, 35), (15, 45), (20, 55))
    a5_check_windows: tuple = ((10, 35), (10, 30), (15, 35))
    a5_fit_from: int = 20               # log-normal lambda, D and whole-lattice decay: cycles a5_fit_from .. end
    n_boot: int = 2000
    p1_cuts: tuple = (1.25, 1.5, 2.0, 3.0, 5.0, 10.0)
    rm_samples: int = 400000            # random-matrix product: samples ...
    rm_seed: int = 7                    # ... and its own generator, np.random.default_rng(rm_seed)
    # Analysis 6B
    a6b_first: int = 3
    a6b_last: int = 30                  # outcome read at a6b_last + 1
    low_cuts: tuple = (1.5, 2.0, 3.0)   # the low set S <= cut, for the history ratios
    # P8 (one fold seen as a line and as the band; Analysis 2)
    p8_seed: int = 0
    p8_cycle: int = 5
    p8_line_y: float = 842.9            # the draft's single line (the red centre line, rounded)
    p8_band_dens: int = 4               # points per px per row of the 47-row band
    p8_row_dens: int = 16               # points per px of each row's own line (where its fold edge sits)
    # where things go (relative to root)
    root: str = '.'
    out_dir: str = 'out'
    results_dir: str = 'results'
    figures_dir: str = 'figures'
    dpi: int = 150

    def path(self, *p):
        return os.path.join(self.root, *p)

    def asdict(self):
        return asdict(self)

    def exact_cycles(self):
        """cycles of the exact caustic track used by Analyses 1 and 2"""
        return min(self.cycles, self.caustic_nmax)


def _int_list(s):
    out = []
    for part in s.split(','):
        part = part.strip()
        if not part:
            continue
        if '-' in part:
            a, b = part.split('-')
            out.extend(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return out


def _float_tuple(s):
    return tuple(float(v) for v in s.split(',') if v.strip())


def _int_tuple(s):
    return tuple(int(v) for v in s.split(',') if v.strip())


def _windows(s):
    """'6-24,6-12' -> ((6, 24), (6, 12))"""
    out = []
    for part in s.split(','):
        if part.strip():
            a, b = part.split('-')
            out.append((int(a), int(b)))
    return tuple(out)


def _window(s):
    """'10-24' -> (10, 24)"""
    a, b = s.split('-')
    return (int(a), int(b))


def check_run_config(cfg):
    """the smallest run that checks exact numbers: annealed seed 0, 20 cycles, Analyses 4 and 6A
    (kicks, tracer lattice, exact red centre line, exact cusp births); DY 2"""
    cfg.analyses = ['4', '6a']
    cfg.modes = ['annealed']
    cfg.seeds = [0]
    cfg.cycles = 20
    cfg.dy = 2.0
    cfg.lamD_cycles = 20
    cfg.cusp_cycles = min(cfg.cusp_cycles, 20)
    cfg.check_run = True
    return cfg


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description='kick-drift: six analyses and eight figures (see README.md)')
    ap.add_argument('--analyses', default=','.join(ALL_ANALYSES), help='e.g. 1,2,3,4,5,6a,6b')
    ap.add_argument('--modes', default='annealed,quenched')
    ap.add_argument('--seeds', default='0-4', help='e.g. 0-4 or 0,2,5')
    ap.add_argument('--cycles', type=int, default=40)
    ap.add_argument('--dy', type=float, default=1.0)
    ap.add_argument('--workers', type=int, default=1)
    ap.add_argument('--force', action='store_true', help='allow more workers than RAM / --gb-per-worker')
    ap.add_argument('--gb-per-worker', type=float, default=2.5)
    ap.add_argument('--extra-bands', action='store_true')
    ap.add_argument('--line-dens', type=int, default=4)
    ap.add_argument('--legacy-cusps', action='store_true', help='also the old sampled cusp finder')
    ap.add_argument('--caustic-nmax', type=int, default=30)
    ap.add_argument('--max-pieces', type=float, default=8e6)
    ap.add_argument('--minpx', type=float, default=1.0)
    ap.add_argument('--caustic-every', type=int, default=5)
    ap.add_argument('--lag-until', type=int, default=8)
    ap.add_argument('--lag-dens', type=int, default=2)
    ap.add_argument('--fine-until', type=int, default=3)
    ap.add_argument('--caustic-fit', default='10-30', help='caustic growth window, cycles a-b')
    ap.add_argument('--caustic-fit-short', default='10-24', help='second caustic growth window (P4 draft)')
    ap.add_argument('--lamD-fit', default='20-60', help='lambda, D fitted over cycles a-b')
    ap.add_argument('--cusp-cycles', type=int, default=20)
    ap.add_argument('--cusp-isolations', default='0,2,5,10')
    ap.add_argument('--fold-cycles', type=int, default=24)
    ap.add_argument('--p6-width', type=int, default=2)
    ap.add_argument('--p7-windows', default='6-24,6-12,12-18,18-24')
    ap.add_argument('--single-dens', type=int, default=64)
    ap.add_argument('--band-rows', default='1,5,15,47', help='thickness series; empty string = off')
    ap.add_argument('--rows-dens-min', type=int, default=4)
    ap.add_argument('--lamD-cycles', type=int, default=60)
    ap.add_argument('--kappa-kicks', type=int, default=60)
    ap.add_argument('--a5-seeds', default='0-19')
    ap.add_argument('--a5-cycles', type=int, default=60)
    ap.add_argument('--p1-cuts', default='1.25,1.5,2,3,5,10')
    ap.add_argument('--rm-samples', type=int, default=400000)
    ap.add_argument('--rm-seed', type=int, default=7)
    ap.add_argument('--low-cuts', default='1.5,2,3')
    ap.add_argument('--p8-seed', type=int, default=0)
    ap.add_argument('--p8-cycle', type=int, default=5)
    ap.add_argument('--p8-line-y', type=float, default=842.9)
    ap.add_argument('--p8-band-dens', type=int, default=4)
    ap.add_argument('--p8-row-dens', type=int, default=16)
    ap.add_argument('--root', default='.', help='folder for out/, results/, figures/')
    ap.add_argument('--check-run', action='store_true', help='the cheap check run (overrides the settings above)')
    ap.add_argument('--summarize-only', action='store_true', help='skip simulation; summarise out/ as it is')
    a = ap.parse_args(argv)
    cfg = Config()
    cfg.analyses = [x.strip().lower() for x in a.analyses.split(',') if x.strip()]
    bad = [x for x in cfg.analyses if x not in ALL_ANALYSES]
    if bad:
        ap.error('unknown analyses %s (choose from %s)' % (bad, ','.join(ALL_ANALYSES)))
    cfg.modes = [m.strip() for m in a.modes.split(',') if m.strip()]
    cfg.seeds = _int_list(a.seeds)
    cfg.cycles = a.cycles
    cfg.dy = a.dy
    cfg.workers = a.workers
    cfg.force = a.force
    cfg.gb_per_worker = a.gb_per_worker
    cfg.extra_bands = a.extra_bands
    cfg.line_dens = a.line_dens
    cfg.legacy_cusps = a.legacy_cusps
    cfg.caustic_nmax = a.caustic_nmax
    cfg.max_pieces = a.max_pieces
    cfg.minpx = a.minpx
    cfg.caustic_every = a.caustic_every
    cfg.lag_until = a.lag_until
    cfg.lag_dens = a.lag_dens
    cfg.fine_until = a.fine_until
    cfg.caustic_fit = _window(a.caustic_fit)
    cfg.caustic_fit_short = _window(a.caustic_fit_short)
    cfg.lamD_fit = _window(a.lamD_fit)
    cfg.cusp_cycles = a.cusp_cycles
    cfg.cusp_isolations = _float_tuple(a.cusp_isolations)
    cfg.fold_cycles = a.fold_cycles
    cfg.p6_width = a.p6_width
    cfg.p7_windows = _windows(a.p7_windows)
    cfg.single_dens = a.single_dens
    cfg.band_rows = _int_tuple(a.band_rows)
    cfg.rows_dens_min = a.rows_dens_min
    cfg.lamD_cycles = a.lamD_cycles
    cfg.kappa_kicks = a.kappa_kicks
    cfg.a5_seeds = _int_list(a.a5_seeds)
    cfg.a5_cycles = a.a5_cycles
    cfg.p1_cuts = _float_tuple(a.p1_cuts)
    cfg.rm_samples = a.rm_samples
    cfg.rm_seed = a.rm_seed
    cfg.low_cuts = _float_tuple(a.low_cuts)
    cfg.p8_seed = a.p8_seed
    cfg.p8_cycle = a.p8_cycle
    cfg.p8_line_y = a.p8_line_y
    cfg.p8_band_dens = a.p8_band_dens
    cfg.p8_row_dens = a.p8_row_dens
    cfg.root = a.root
    if a.check_run:
        check_run_config(cfg)
    return cfg, a.summarize_only
