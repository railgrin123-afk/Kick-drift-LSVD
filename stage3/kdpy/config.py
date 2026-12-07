"""
config -- every setting in one dataclass, with command-line overrides.

    python -m kdpy.run_all --analyses 1,2,3,4,5,6a,6b --modes annealed,quenched \
        --seeds 0-4 --cycles 40 --dy 2 --workers 4
    python -m kdpy.run_all --check-run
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
    cycles: int = 40                    # Analyses 1-4 and 6A
    workers: int = 1
    check_run: bool = False
    # band material and amount maps
    dx: float = 0.5                     # material every DX px along the band
    dy: float = 1.0                     # ... and every DY px across it (MATLAB: 1; reference: 2)
    nsub: int = 20                      # moments per cycle
    strip_widths: tuple = (2, 4, 8)     # px per strip of the amount maps
    thresholds: tuple = (1.5, 2.0, 3.0)  # branch: amount >= thr ...
    minlife: float = 1.0                # ... for at least this many cycles
    extra_bands: bool = False           # also rows 890-936 and 1030-1076
    line_dens: int = 4                  # centre-line points per px (MATLAB stage 2 uses 32)
    deltas: tuple = (0.5, 1.0)          # cycles after a cusp at which its fold's brightness is read
    # tracers
    tracer_step: int = 4                # px: 480 x 480 = 230,400 parcels
    # exact caustic count (piecewise-affine centre line)
    caustic_nmax: int = 30              # count caustics exactly up to this cycle
    caustic_max_pieces: float = 1.2e7   # piece budget (NaN beyond it)
    caustic_fit: tuple = (10, 30)       # growth rate and lambda, D fitted over these cycles
    # Analysis 5
    a5_seeds: list = field(default_factory=lambda: list(range(20)))
    a5_cycles: int = 60
    a5_windows: tuple = ((10, 35), (15, 45), (20, 55))
    a5_check_windows: tuple = ((10, 35), (10, 30), (15, 35))
    a5_fit_from: int = 20               # log-normal lambda, D and whole-lattice decay: cycles a5_fit_from .. end
    n_boot: int = 2000
    # Analysis 6B
    a6b_first: int = 3
    a6b_last: int = 30                  # outcome read at a6b_last + 1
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


def check_run_config(cfg):
    """the smallest run that reproduces the cheap check numbers: the seed-0
    red-band cusp (Analysis 4), Analysis 6A at 2 seeds and 20 cycles, Analysis 3
    at 2 seeds (the reference used DY = 2)"""
    cfg.analyses = ['3', '4', '6a']
    cfg.modes = ['annealed']
    cfg.seeds = [0, 1]
    cfg.cycles = 20
    cfg.dy = 2.0
    cfg.check_run = True
    return cfg


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description='kick-drift: six analyses (see README.md)')
    ap.add_argument('--analyses', default=','.join(ALL_ANALYSES), help='e.g. 1,2,3,4,5,6a,6b')
    ap.add_argument('--modes', default='annealed,quenched')
    ap.add_argument('--seeds', default='0-4', help='e.g. 0-4 or 0,2,5')
    ap.add_argument('--cycles', type=int, default=40)
    ap.add_argument('--dy', type=float, default=1.0)
    ap.add_argument('--workers', type=int, default=1)
    ap.add_argument('--extra-bands', action='store_true')
    ap.add_argument('--line-dens', type=int, default=4)
    ap.add_argument('--a5-seeds', default='0-19')
    ap.add_argument('--a5-cycles', type=int, default=60)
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
    cfg.extra_bands = a.extra_bands
    cfg.line_dens = a.line_dens
    cfg.a5_seeds = _int_list(a.a5_seeds)
    cfg.a5_cycles = a.a5_cycles
    cfg.root = a.root
    if a.check_run:
        check_run_config(cfg)
    return cfg, a.summarize_only
