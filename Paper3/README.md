# Paper 3: checking the kick-drift claims

This folder re-measures every claim in section 4 of `PAPER3_CLAUDE_CODE_PROMPT.md` (T1–T5) and runs the two new tests (T6 waves, T7 fall rate against stretching rate). It has a Python version and a MATLAB version of each test. **Verdicts, numbers and figure notes are in [REPORT.md](REPORT.md).**

Every number in REPORT.md comes from the Python runs. MATLAB was not available on the machine that built this folder: `matlab -batch` does not exist there. So `matlab/paper3.m` is written and ready but has **not been run in MATLAB**. Its check run was smoke-tested in GNU Octave 8.4 instead (see below).

## Layout

```
Paper3/
  README.md                 this file
  REPORT.md                 checks, pass/fail table, figures, new results, failures, run times
  python/
    p3_core.py              the map, kicks (MATLAB's random stream), stretch S, stable points,
                            labelling, bands, branches, the exact launched line
    p3_tests.py             section-2 checks, T1, T2 (+ t2_diag), T3, T4, T7
    p3_t5.py                T5 branch lifetimes
    p3_wave.py              T6 waves (split-step Fourier)
    p3_figs.py              every figure, the derived summary, figures/ALL_FIGURES.png
  matlab/
    paper3.m                the MATLAB version of everything above, one file
    p3_python_reference.mat Python kicks, filter and P(S <= 2) for section-2 checks 1b/1c/4
  data/
    <TEST>.npz, <TEST>_summary.json            full runs (Python)
    <TEST>_check.npz, <TEST>_check_summary.json  check runs (Python)
    T2_diag_summary.json, derived_summary.json, checks_summary.json
    runtimes.json, runtimes_check.json, full_runs*.log
    csv/<figure>.csv        the numbers behind every figure, plain-word headers
    reference_octave/       the Stage 3 script's own kicks and P(S <= 2), run in Octave
                            (section-2 checks 1b, 1d, 4)
    matlab/                 where paper3.m writes (.mat per test, PASS/FAIL list, csv/)
  figures/
    P3_*.png (200 dpi), P3_*.pdf, ALL_FIGURES.png (contact sheet)
    matlab/                 where paper3.m writes its PNG, PDF and .fig
  reference/                empty: paper3_code.zip was not found anywhere in the project
```

## Python: the runs behind REPORT.md

Needs Python 3 with numpy, scipy and matplotlib. Built with Python 3.13, numpy 2.5, scipy 1.18 and matplotlib 3.11. Run from `Paper3/python`:

```bash
python3 p3_tests.py checks
```

```bash
python3 p3_tests.py all --check
```

```bash
python3 p3_wave.py --check
```

```bash
python3 p3_tests.py all
```

```bash
python3 p3_tests.py t2_diag
```

```bash
python3 p3_wave.py
```

```bash
python3 p3_figs.py
```

What each command does, in order:
1. The section-2 checks.
2. The check run (2 seeds, short runs) of T1–T5 and T7.
3. The check run of T6.
4. The full runs of T1, T2, T3, T4, T7 and T5.
5. The T2 diagnostic (2000 seeds, script kick against a Gaussian kick).
6. The full T6 run.
7. Every figure, then `figures/ALL_FIGURES.png`.

Single tests: `python3 p3_tests.py t3` (add `--check` for the check run). Single figures: `python3 p3_figs.py 3a 4b`. Jobs run in a pool of `P3_WORKERS` processes (default 4), for example `P3_WORKERS=8 python3 p3_tests.py t7`.

## MATLAB: `matlab/paper3.m`

One script. Open it, set the settings block at the top, and run it.

- `P3.CHECK_RUN = true` (the default) is the check run: 2 seeds, short runs. It prints PASS/FAIL for the section-2 checks and for every claim it can judge on a check run. It also cross-checks MATLAB against the Python check run in `data/*_check_summary.json`. Then set `P3.CHECK_RUN = false` for the full runs.
- `P3.TESTS` picks the tests. Order matters: `t6` reads the T1 result of the same run, and `t5` uses the T1 island ranges when they are there.
- `P3.WORKERS > 0` uses `parfor` (Parallel Computing Toolbox). No other toolbox is needed: labelling, hole filling, percentiles and ranks are written out.
- `P3.FROM_SAVED = true` only redraws the figures from `data/matlab/<TEST>.mat`.
- Output:
  - `data/matlab/<TEST>[_check].mat`;
  - the PASS/FAIL list `data/matlab/p3_passfail[_check].txt`;
  - run times `data/matlab/p3_runtimes[_check].txt`;
  - figures in `figures/matlab` (PNG 200 dpi, PDF, .fig), with their CSVs in `data/matlab/csv`.

`paper3.m` holds its own copies of the Stage 3 functions it needs:
- `randpot1d_getFFT`, `randpot1d_four`, `s2_kicks`, `kd3_sigma`;
- `kd3_find_branches`, `kd3_exact_line`, `kd3_band_rows`;
- the A7 functions (`kd3_a7_*`, `kd3_km_*`);
- `kd3_palette`, `kd3_style`, `kd3_fig`, `kd3_save` and their helpers.

One copied line, marked `PAPER 3 FIX` in `kd3_find_branches`, fixes a bug that Paper 3 found in Stage 3. Stage 3's version threw an error when one moment of a branch map had a single run and the next had two or more touching it. The same one-line fix was then applied to `kick_drift_stage3.m`, so the copy and Stage 3 now agree (REPORT.md, section 5.8).

### Octave smoke test (not a MATLAB run)

Octave 8.4 ran `paper3.m`'s check run through a harness. The harness supplied three things:
- MATLAB's `rand` stream, replayed from numpy's MT19937, which matches MATLAB's `rng(seed,'twister')`;
- stand-ins for `graph`/`conncomp`;
- a no-op `savefig`.

It found two real bugs, both fixed in `paper3.m`:
- the row/column bug above;
- reading the Python summaries: Python writes `NaN` and `Infinity` into JSON, which `jsondecode` rejects, so `paper3.m` turns them into `null` first.

It also led to Octave-safe forms of a few calls. MATLAB accepts both the old and the new forms, so these change nothing there:
- `median(...,'omitnan')` → a finite-value filter;
- `errorbar` name–value pairs → `set` after the call;
- `round(x, 2)` → `round(100*x)/100`;
- per-bar colours (`'FaceColor','flat'`) → inside `try`;
- non-ASCII characters in labels → built with `p3_ch`.

What it showed:
- The section-2 checks give the same verdicts as Python.
- Every test agrees with the Python check run where the kicks are the same:
  - T1: stable points, and x* to 4e-6 px;
  - T2: counts exact on the same 20 seeds;
  - T3: the fresh-kick rate;
  - T4: island shares to 1.2e-4;
  - T7: λ to 1.2e-4, and r in 7 of 8 runs; the eighth differs because one fit point sits at the 3-SE cut;
  - T5: branch counts exact;
  - T6: the shares to 0.001.

  Details are in REPORT.md, section 6.
- Every figure function runs.

Octave's numbers are not MATLAB's, and Octave's figures (gnuplot) do not look like MATLAB's. Run `paper3.m` in MATLAB before quoting MATLAB numbers.

## Run times

Python on 4 cores (4 worker processes), in minutes:

| test | check run | full run |
|---|---|---|
| section-2 checks | – | < 0.1 |
| T1 | 0.1 | 2.5 |
| T2 (+ diagnostic) | 0.1 | 1.2 (+ 0.03) |
| T3 | 0.2 | 1.4 |
| T4 | 0.2 | 6.1 |
| T7 | 0.3 | 13.0 |
| T5 | not recorded | 4.1 |
| T6 | 0.2 | 4.8 |
| figures (all 30 + sheet) | – | 0.5 |

MATLAB: not run, so no times. The Octave smoke test of the check run ran on one core, without parfor; its times are in REPORT.md, section 6. Expect MATLAB to be faster than Octave. With `P3.WORKERS = 0`, the full runs take roughly the Python times multiplied by the 4 workers and by MATLAB's per-core speed relative to numpy (not measured).

## Conventions

- **Coordinates.** x and y are 0-based pixels, as in Python: x = 0 is the first column. The MATLAB column is x + 1 and the MATLAB row is y + 1, so the kick at x = i0 is `dp(i0 + 1)`. `paper3.m` uses the same 0-based x and y internally, so every x it prints matches the Python numbers.
- **Random numbers.** Kicks come from MATLAB's `rng(seed, 'twister')`. Python reproduces that stream with `numpy.random.RandomState(seed)`. Seed 0 is the exception: MATLAB's seed 0 is MT seed 5489.
- **Names.** In figures and CSVs:
  - annealed = fresh kick (a new kick every cycle);
  - quenched = repeated kick (the same kick every cycle);
  - cosine = sine kick;
  - M = the kick repeats every M cycles; M = 0 in data files means the fresh kick (M = ∞).
- **DPI.** The folder layout in the prompt says PNG at 300 dpi; its section 7 says 760 × 520 at DPI 200, matching `kd3_save` with `S3.DPI = 200`. Everything here is 200 dpi. Set `DPI` in `p3_figs.py` or `S3.DPI` in `paper3.m` to change it.
- **Missing reference code.** `paper3_code.zip` (the earlier `lib.py`, `run1-4.py`, `figdata.py`, `figs3.py`, `fig4.py`) is not in the project. `reference/` is empty, and disagreements were diagnosed from first principles instead (REPORT.md, section 5).
