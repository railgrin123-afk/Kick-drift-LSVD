# Stage 3: the kick-drift map in Python (`kdpy`) and six analyses

**Status: untested.** All of this code was written without being run. The only check was `python -m py_compile` on each Python file, which only catches syntax errors. The MATLAB file has had no check of any kind. Run the check run first.

`kick_drift_stage2.m` is the specification. It has not been edited. `python_reference/` holds the reference scripts, copied unchanged from the uploaded zip. Their numbers are the checks below.

## Layout

```
stage3/
  kdpy/
    config.py            all settings (dataclass) + command line
    engine.py            the map, MATLAB-identical kicks, sigma_max, exact caustics (copied from kd_engine.py) + small new helpers
    stats.py             fits, ranks, files (new; not in the requested layout, shared by the analyses)
    bands.py             bands: material, amount maps, centre line, cusps, branches
    tracers.py           tracer lattice every 4 px (S, lean, place; 6A extras)
    a1_brightness.py     Analysis 1   brightness vs 1/s
    a2_stripwidth.py     Analysis 2   strip width b^(-1/2)
    a3_cusp_to_branch.py Analysis 3   which cusps become branches
    a4_cusp_theory.py    Analysis 4   where and when cusps form
    a5_branch_decay.py   Analysis 5   branch decay and what sets it
    a6_dependence.py     Analysis 6A  dependence of the steps
    a6_reentry.py        Analysis 6B  comeback to S <= 2
    plots.py             one function per figure
    checks.py            reference numbers, tolerances, PASS / FAIL / SKIP
    run_all.py           one simulation pass per (mode, seed) -> every analysis
  matlab/kd_six_analyses.m   the same six analyses in one MATLAB script (settings at the top)
  python_reference/          the uploaded reference scripts (unchanged)
```

Each analysis module has `requirements(cfg)`, `per_seed(sim, cfg)` and `summarize(raws, cfg)`. For each (mode, seed), `run_all` simulates once, for as many cycles as the most demanding analysis needs. Each analysis then cuts its own part from that run.

## Outputs (under `--root`, default `.`)

| file | what |
|---|---|
| `out/<analysis>/<mode>_seed<k>.npz` | raw numbers of one seed (analysis folders: `a1_brightness`, `a2_stripwidth`, `a3_cusp_to_branch`, `a4_cusp_theory`, `a5_branch_decay`, `a6_dependence`, `a6_reentry`) |
| `results/<analysis>_summary.csv` | every number of the analysis: mean and spread over seeds (or the bootstrap interval for Analysis 5) |
| `results/checks.csv` | every check: expected, tolerance, got, PASS / FAIL / SKIP and why it was skipped |
| `results/config_used.json` | the settings of the run |
| `figures/a1_brightness_vs_stretch.png` | A: ln E vs ln S at the cusp; B: ln E vs r at the cusp |
| `figures/a2_stripwidth.png` | A: E(2)/E(8), E(2)/E(4), E(4)/E(8) vs Kaplan; B: stretch cut-off vs b |
| `figures/a3_quartiles.png` | chance to become a branch by birth window and stretch quarter, thr 1.5 / 2 / 3 |
| `figures/a3_equation.png` | P(S) fits, S* vs thr and b, Kaplan products, brightness vs stretch coloured by threshold reached |
| `figures/a4_cusp_theory.png` | first cusp vs n0, single lens, kick slope before cusps, caustic growth vs lambda + D/2, cusp rate per length |
| `figures/a5_branch_decay.png` | branches alive, weakly stretched shares, decay rates with 95% intervals |
| `figures/a6_dependence.png` | the four panels of dependence_plot.py |
| `figures/a6_reentry.png` | A, B, C of reentry_by_lean_plot.py + D: history ratios after matching |

Error bars and shaded bands are always the spread (sd, ddof 1) over seeds, never over rays. The exception is Analysis 5, where the intervals are 95% bootstrap intervals over seeds.

## Run order

Run from `stage3/`. You need Python 3.9+ with numpy, scipy and matplotlib. Use separate `--root` folders so that runs with different settings do not overwrite each other's raw files.

1. Check run, the smallest run that hits cheap checks: Analyses 3, 4 and 6A, annealed, seeds 0-1, 20 cycles, DY 2.
   ```
   python -m kdpy.run_all --check-run --workers 2 --root runs/check
   ```
   Expect PASS on A3-q1, A3-q4, A4-red-x, A4-red-t, A4-kappa, 6A-lag1, 6A-lag10, 6A-lag10c and 6A-reset. Everything else is SKIP. Stop here if any of these FAIL.
2. Main run (Analyses 1-4, 6A, 6B):
   ```
   python -m kdpy.run_all --analyses 1,2,3,4,6a,6b --modes annealed,quenched --seeds 0-4 --cycles 40 --dy 2 --workers 4 --root runs/main
   ```
3. The 10-seed caustic-growth check of Analysis 4:
   ```
   python -m kdpy.run_all --analyses 4 --modes annealed,quenched --seeds 0-9 --cycles 40 --dy 2 --workers 4 --root runs/a4_10seeds
   ```
4. The Analysis 5 checks, at the reference's settings (40 cycles, seeds 0-9, DY 2):
   ```
   python -m kdpy.run_all --analyses 5 --a5-seeds 0-9 --a5-cycles 40 --dy 2 --workers 4 --root runs/a5_check
   ```
5. Analysis 5 proper (annealed, seeds 0-19, 60 cycles). This run also gives the whole-lattice and log-normal checks:
   ```
   python -m kdpy.run_all --analyses 5 --dy 2 --workers 4 --root runs/a5_main
   ```

To redo only the summaries, CSVs, figures and checks from existing `out/`, add `--summarize-only` to any command.

MATLAB: open `matlab/kd_six_analyses.m`, set the SETTINGS block (`S.check_run = true` gives the check run) and run it. Outputs go to `matlab/run_matlab/` in the same layout, as `.mat` files.

## Checks

The tolerance is twice the quoted spread when one is quoted. Otherwise it is 10% of the value, but never less than half a unit of the last quoted digit. The cusp position ± is used as quoted, and a quoted range is used as the range. A check is SKIPPED when the run lacks the settings the number was made with.

| id | check | expected | tolerance | needs | run |
|---|---|---|---|---|---|
| A3-q1 | thr 2, b 4, annealed, cusps of cycles 10-20, least-stretched quarter (ln S) became a branch | 0.56 | ±0.056 | annealed, DY 2, ≥ 20 cycles, ≥ 2 seeds | 1, 2 |
| A3-q4 | same, most-stretched quarter | 0.13 | ±0.013 | same | 1, 2 |
| A4-red-x | seed 0 annealed, red band, first cusp x | 765 px | ±10 | seed 0, LINE_DENS 4 | 1, 2 |
| A4-red-t | same, time | 2.435 | ±0.02 | same | 1, 2 |
| A4-kappa | kappa = Tau rms(f) | 0.37 | ±0.037 | annealed | 1, 2 |
| A4-growth-ann | exact caustic count growth, cycles 10-30 | 0.242 | ±0.018 | annealed, seeds 0-9, ≥ 30 cycles | 3 |
| A4-lamD-ann | lambda + D/2, cycles 10-30 | 0.234 | ±0.012 | same | 3 |
| A4-growth-que | quenched, caustic growth | 0.198 | ±0.0198 | quenched, seeds 0-9 | 3 |
| A4-lamD-que | quenched, lambda + D/2 | 0.185 | ±0.0185 | same | 3 |
| A5-10-35 | visible branches (thr 2) decay 10-35 [CI 0.089, 0.142] | 0.109 | ±0.0109 | seeds 0-9, 40 cycles, DY 2 | 4 |
| A5-10-30 | same, 10-30 [CI 0.084, 0.117] | 0.100 | ±0.010 | same | 4 |
| A5-15-35 | same, 15-35 [CI 0.093, 0.166] | 0.122 | ±0.0122 | same | 4 |
| A5-low-10-35 | weakly stretched (S ≤ 2) band share decay 10-35 [CI 0.119, 0.138] | 0.128 | ±0.0128 | same | 4 |
| A5-lattice | whole lattice S ≤ 2 share decay, 20-60 | 0.1085 | ±0.0036 | 60 cycles | 5 |
| A5-lognormal | lambda²/(2D), 20-60 | 0.0717 | ±0.0072 | 60 cycles | 5 |
| 6A-lag1 | Pearson ln S(1), ln S(2), real | 0.58 | ±0.058 | annealed | 1, 2 |
| 6A-lag10 | Pearson ln S(10), ln S(11), real | 0.955 | ±0.0955 | ≥ 11 cycles | 1, 2 |
| 6A-lag10c | same, independent-steps copy | 0.949 | ±0.0949 | same | 1, 2 |
| 6A-lag20 / 6A-lag20c | Pearson ln S(20), ln S(21), real / copy | 0.980 / 0.975 | ±10% | ≥ 21 cycles | 2 |
| 6A-med30 / 6A-med30s | median S at cycle 30, real / shuffled past | 166 / 165 | ±10% | seeds 0-4, ≥ 30 cycles | 2 |
| 6A-reset | median S of the kick alone, every cycle | 1.3-1.5 | range | annealed | 1, 2 |
| 6A-next-ann | next-step Pearson, annealed | +0.164 | ±0.008 | seeds 0-4, 40 cycles | 2 |
| 6A-next-que | next-step Pearson, quenched | +0.164 | ±0.102 | same | 2 |
| 6A-next-copy | same, copy, abs | 0.000 | ±0.01 | 40 cycles | 2 |
| 6A-dec-ann / -annc | S ≤ 2 share decay 20-40, real / copy (annealed) | 0.118 / 0.132 | ±0.008 / ±0.008 | seeds 0-4, ≥ 40 cycles | 2 |
| 6A-dec-que / -quec | same, quenched | 0.048 / 0.115 | ±0.022 / ±0.036 | same | 2 |
| 6B-rec / 6B-lng | chance of S ≤ 2 next cycle at S 2-2.1: just left / out ≥ 3 cycles | 0.26 / 0.41 | ±10% | annealed, seeds 0-4 | 2 |
| 6B-ratio-range | per-seed ratio of the two | 0.62-0.67 | range ±10% | same | 2 |
| 6B-near-rec / -lng | share at S ≤ 2.5: just left / out ≥ 3 | 0.51 / 0.02 | ±0.051 / ±0.005 | same | 2 |
| 6B-lean | just-left parcels (S 2-2.5) leaning +15° to +60° | 0.78 | ±0.078 | same | 2 |
| 6B-(i)-0..2 | comeback ratio (i) none / S / S + lean | 5.3 / 0.71 / 1.01 | ±10% / ±10% / ±0.14 | same | 2 |
| 6B-(ii)-0..2 | ratio (ii) | 3.3 / 0.87 / 1.03 | ±10% / ±10% / ±0.06 | same | 2 |
| 6B-(iii)-0..2 | ratio (iii) | 3.6 / 0.78 / 0.99 | ±10% / ±10% / ±0.08 | same | 2 |
| 6B-que-(i)-0..2 | quenched ratio (i) | 5.4 / 0.66 / 1.00 | ±10% | quenched, seeds 0-4 | 2 |

Sources: A3 is from `bands_branches_cusps.py` (README_reference.md). A5 is from `branch_decay_check.py`. 6A is from `dependence_collect.py` and `dependence_plot.py`. 6B is from `reentry_by_lean_*.py` and `reentry_history_ratios.py`. A4, the A5 whole-lattice and log-normal numbers, and the 6A and 6B numbers as quoted are from the task prompt.

## Definitions I had to choose (not given in the brief)

1. **Band rows.** I used the reference geometry: rows 820-866, 960-1006 and 1101-1147, with the centre lines at 842.9, 983.4 and 1123.9. The prompt says 960-1007 and 1100-1147.
2. **Cusp moment.** A cusp is recorded at the exact moment the run's middle point has a = 0, so e^r = |c| holds exactly. The reference records it at the detection moment, which can be up to 1/20 cycle later.
3. **Wrapped runs.** A run of flipped points through the end of the closed line is joined into one run. The reference treats it as two.
4. **Branch labelling.** Labelling is periodic in x, as the prompt asks. The reference does not join across x = 0. A branch's x0 is the circular mean of its first-moment strips; the reference uses the plain mean.
5. **Cusp to branch.** A cusp became a branch if its own strip or a ±1 strip at its moment is inside a branch, searched in the order own, -1, +1, among kept branches only. The reference can stop at a short-lived region in its own strip.
6. **Fold brightness (A1-A3).** This is the largest amount within ±1 strip of the cusp's centre-line point, followed 0.5 and 1.0 cycle after the cusp. The A1 figure and the A3 scatter use 0.5 cycle; the CSVs have both. A2's ratios use both, and its cut-off is independent of delta.
7. **A1 secondary (branches).** The excess is the mean amount in the branch's first half cycle minus 1, against ln S and r at birth. It is labelled selection-biased.
8. **A2 cut-off.** This is the 90th percentile of S (and of e^r) at the cusp, among the cusps of cycles 0-C that became a branch at thr 2. It needs at least 5 such cusps per seed and width.
9. **A3 quarters.** Quarters are ranked within each seed and window, and a window needs at least 8 cusps in a seed. The P(S) fit uses ln S bins of 0.25 from 0 to 12, keeps bins with ≥ 20 cusps (pooled), weights by count, and is fitted on pooled seeds and on each seed (for the spread).
10. **A4 single lens.** f1 is the slope the cusp's own centre-line point met at kick 1. "All points" for the kick-slope comparison means every centre-line point of every band at every cycle m..C. Caustic counts are exact on the three band centre lines and averaged over the bands before fitting. Growth and lambda, D are fitted over cycles 10-30 inclusive. The cusp rate per length uses the line length at the start of the cycle.
11. **A5 bootstrap.** Each set of windows gets a fresh `default_rng(1)`, with one resample of the seeds per draw shared by every quantity. With the check windows in the reference order, this reproduces the reference's draws exactly. The whole-lattice and log-normal fits cover cycles 20..end inclusive, per seed.
12. **6A bins.** The next-step bins use each seed's own quantile edges. The reference uses the first seed's edges for all seeds; this changes only panel C's curve, not any check.
13. **Tolerances.** Where no spread is quoted, 10% is loose for correlations near 1 (0.955 ± 0.0955). "Copy 0.000" uses ±0.01. The 6B per-seed range check widens 0.62-0.67 by 10%.
14. **A3 check with 2 seeds.** The check run uses 2 seeds, while the reference number may come from more seeds. A FAIL there with values near the edge is not yet a bug.
15. **Centre-line density.** This is 4 points per px, as in the reference. MATLAB stage 2 uses 32. Sampled caustic counts undercount late; the exact counts do not.
16. **MATLAB shuffles and bootstrap.** These use `RandStream('mt19937ar', 100+seed)` and `RandStream('mt19937ar', 1)`. numpy's `default_rng` cannot be reproduced in MATLAB, so the 6A copy and shuffled curves and the A5 intervals differ in their random part. Kicks are identical in both languages. The MATLAB P(S) fit uses `fminsearch` (logit Pmax, log S*, log k) where Python uses `curve_fit`.
