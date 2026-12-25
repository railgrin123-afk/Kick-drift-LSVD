# Stage 3: `kdpy`, the kick-drift map in Python: six analyses and eight figures

**Status: untested.** This version (fixes 1-4, re-entry at other cutoffs, figures P1-P8) was written without being run. The only check was `python -m py_compile` on each file, which catches syntax errors only. Run the check run first.

`engine.py` (the map, the kicks, `sigma_max`) is unchanged and matches MATLAB. `python_reference/` holds the first reference scripts, unchanged. The reviewer's draft scripts for this version are not in the repository; their numbers are the P-checks below.

**MATLAB is out of sync.** `matlab/kd_six_analyses.m` still implements the previous version: sampled cusps, the 47-row band only, and none of P1-P8. Until it is ported, use it only for the old analyses.

## Layout

```
stage3/kdpy/
  config.py            every setting (dataclass) and its command-line flag
  engine.py            the map, MATLAB-identical kicks, sigma_max (unchanged)
  exact_line.py        NEW  exact piecewise-straight launched line (drafts/cusps_clean.py): caustics, cleaning,
                            Lagrangian fold map, cusp births with an isolation distance
  units.py             NEW  what Analyses 1-3 share: caustic records, brightness sources
  bands.py             thick-band material maps; sampled centre lines (kick slopes, line length, legacy
                       cusps); single-line and thin-band (BAND_ROWS) amount maps; branch labels; in_branch
  tracers.py           tracer lattice every 4 px; random-matrix product (P1)
  stats.py             fits, ranks, files
  a1_brightness.py     Analysis 1   brightness against 1/s (unit: caustic)
  a2_stripwidth.py     Analysis 2   strip width b^(-1/2); P8
  a3_cusp_to_branch.py Analysis 3   which folds become branches (unit: caustic); P5, P6, P7
  a4_cusp_theory.py    Analysis 4   caustics, weak stretch, kicks before folds, cusp births (secondary); P1, P3, P4
  a5_branch_decay.py   Analysis 5   branch decay: count, material share, excess
  a6_dependence.py     Analysis 6A  dependence of the steps
  a6_reentry.py        Analysis 6B  comeback to the low set, at every low cut; P2
  plots.py             one function per figure
  checks.py            reference numbers, tolerances, PASS / FAIL / SKIP
  run_all.py           one simulation pass per (mode, seed) feeds every analysis; ProcessPoolExecutor
  a10_growth.py        A10  algebraic or exponential stretching; stand-alone (not in run_all), twin of
                            the MATLAB kd3_a10_* block
  a11_sstar_time.py    A11  does the branch-formation stretch S* move with birth time? stand-alone,
                            twin of the MATLAB kd3_a11_* block
```

### Paper 1 tests (A12, A13; MATLAB only)

Status: A12 and A13 were run in GNU Octave 8.4 before the changes listed below (see the file header); the current code has only been parsed, and none of it has been run in MATLAB.

`S3.PAPER1 = true` (run 7 in the header of `matlab/kick_drift_stage3.m`) runs A10, A12, A13 and A11 and nothing else of Stage 3. `matlab/SVD_usuage.m` is the same file with CRLF line endings; `matlab/SVD_usuage_before_paper1.m` is the version before this change.

- **A12**: what sets how long a branch stays visible: stretch at birth, birth time or S / S_drift(t)? Scored on seeds the fit never saw.
- **A12, choice of S**: S = `S3.A12_S_TRY` (2) is "supported" only when it lies in the 95 % interval of the best split, is not worse than that split by more than 10 % of its R^2 on unseen seeds, predicts there by itself (R^2 interval above 0), and branches at or below it live longer.
- **A12, equal brightness** (control): is "stretch matters" only a stand-in for being born bright? The ln S coefficient is taken again with brightness at birth (ln amount and its square) in the fit next to the birth-time curve. Its 95 % interval below 0: stretch still matters between branches born equally bright. Otherwise "not shown": low stretch may act through brightness or only go with it, and this test cannot tell which. No other verdict changes. The rule was written from the code, before any run on seeds 2000:2039. Figure A12f.
- **A10, chance** (control): the share with S <= S_drift(N) divided by the same share for independent random matrices with the same kick slopes. Annealed kicks have no memory, so about 1 is expected there (a check, not a finding); a ratio away from 1 for quenched or cosine comes from repeating the same kick. Figure A10h.
- **A13**: does a fold's brightness follow its stretch at birth or its stretch now? For the fold alone and for what is counted in a strip.

Changed after the Octave runs: the last two conditions of the S = 2 rule; the A12b bars (whole seeds resampled instead of Wilson); the titles of A10a, A12d and A12e; a lone fold is now followed from its first moment (`kd3_a13_seed`, so A13 files made earlier are computed again); the two controls above. A12 files made earlier stay valid: the control only adds to the analysis.

Quick try, not for the paper (put these after the "Paper 1 tests" settings block):

```matlab
S3.P1_JOBS = {'A12', 'A13'};
S3.A12_SEEDS = 5000:5009;
S3.A13_SEEDS = 5000:5009;
S3.P1_MAKE_RUNS = false;
S3.FOLDER = 'figures_stage3_quicktest';
```

The real run uses the settings as saved (seeds 2000:2039). A stopped run continues from the last finished seed of A12 and A13. A10 and A11 use seeds 0-4, which were also used during development.

### A11 (S* against birth time), stand-alone

Status: untested; only static checks were run (`py_compile` here, Octave `__parse_file__` for the MATLAB block).

Question: is the stretch S* at which a record stops forming branches fixed (H_raw, gamma = 0) or does it move like free flight, ln S*(t) = s0 + gamma ln S_drift(t) with gamma = 1 (H_drift)? Per birth window j the model is P = f_j + (h_j - f_j) / (1 + exp(k (ln S - s0 - gamma ln S_drift(t)))) with each window's own floor f_j and plateau h_j. Fits: free, raw (gamma = 0), drift (gamma = 1), linear-t (ln S* = s0 + eta t / 10) and per-window S*_j. Uncertainty comes only from the seeds (seed bootstrap with `--boot` resamples, leave-one-seed-out); log-likelihood differences are descriptive. A model-light alignment score (variance across windows of the normalised chance per ln S bin, on raw ln S and on u = ln S - ln S_drift(t)) is reported next to the model, with a sentence saying whether the two agree.

```
python -m kdpy.a11_sstar_time --source matlab --runs ../figures_stage3/runs
python -m kdpy.a11_sstar_time --source kdpy --raw out/a3_cusp_to_branch --windows 5-10,10-15,15-20,20-25
```

`--source matlab` reads the MATLAB run files with `h5py`, covering every region definition `band_thrXX_wY` / `line_thrXX_wY`. `--source kdpy` reads kdpy A3 raw files that hold per-cusp `t`, `lnS` and `became_w{w}_thr{xx}`; the records are then cusps, not caustics. The current kdpy A3 saves aggregated counts only, and the loader refuses such files with a message. The per-cusp format is that of `a3_cusp_to_branch.per_seed` at commit 417314f.

Optimiser: Levenberg-Marquardt (Fisher scoring) from the prompt's six starts, then a Powell polish (scipy) on the `--polish` fits. MATLAB uses the same scheme with an fminsearch polish. Fit cells group records of one seed and record moment whose ln S agree to `--lns-round` (0.01; 0 disables). Output in `--out` (default `figures_stage3/python_a11_<source>`): A11a-d PNG + CSV, `A11_fits.csv`, `A11_table.csv` and `checks_a11.csv`.

In MATLAB the same analysis runs with `S3.A11_ONLY = true` (run 6 in the file header). It adds `R.m.<mode>.a11` and the A11 checks (including A11-route against `kd3_a10_branch_seed`) to `stage3_results.mat`.

**Low-stretch rule in the main script (Part 0).** `SParams.S_RULE = 'fixed'` (default) keeps S <= `S_THR_FIXED` = 2. `'drift'` uses S <= S_drift(N) for the N cycles a measurement covers, via `s_rule_thr`, and adds `_Sdrift` to file names. Both rules are drawn side by side every cycle (`rule_compare`), with a summary against cycle in fig 6460 (`rule_compare_vs_cycle`).

### A10 (growth laws), stand-alone

`python -m kdpy.a10_growth` from `stage3/`: per ray and medium (annealed, quenched, cosine) the growth of S against free flight S_drift(N) = (sqrt(4 + (N Tau)^2) + N Tau) / 2, shares below m * S_drift (also against chance: independent random matrices with the same kick slopes, `--rm-samples`, `--rm-seed`), finite-time exponents, a per-ray bounded / free-flight-like / exponential / unclear class from the fitted slope p of ln S against ln N (`--p-max`), fixed points of the frozen kick, and P7's branch chance against ln(S / S_drift). ln S comes from the MATLAB run files (`--runs`, default `figures_stage3/runs`, `tr.lnS`) when they hold it, otherwise it is simulated here. Reading MATLAB -v7.3 files needs `h5py`; without it every run is simulated and the branch-chance part is skipped. `--njit` must equal the MATLAB run's `S3.PHYS.nJit` (default: 25,600). Output: PNG + CSV per figure, `a10_results.npz` and `checks_a10.csv` in `--out` (default `figures_stage3/python_a10`). Untested: `py_compile` only.

## Run order

Run from `stage3/` with Python 3.9+, numpy, scipy and matplotlib. Give each run its own `--root`, so runs with different settings do not overwrite each other's raw files.

1. **Check run.** Annealed, seed 0, 20 cycles, Analyses 4 and 6A.
   ```
   python -m kdpy.run_all --check-run --root runs/check
   ```
   Expect PASS on CR-share10, CR-share20, CR-caustics2/4/10/20, CR-red-caustic, CR-kappa, CR-births15-iso0/2/5/10, P3-new2, P3-new3, P3-all2, P3-all3, F1-sampled4-10 and F1-sampled4-20. 6A-lag1, 6A-lag10, 6A-lag10c and 6A-reset should also pass, but their numbers are means over several seeds and this run has one. Everything else is SKIP; CR-lambda and CR-D are skipped on purpose, as the fix prompt asks. **Stop here if any CR- check fails.**
2. **Main run.** Analyses 1-4, 6A and 6B, both modes, seeds 0-4. This gives P1-P8 and most checks.
   ```
   python -m kdpy.run_all --analyses 1,2,3,4,6a,6b --modes annealed,quenched --seeds 0-4 --cycles 40 --dy 2 --workers 2 --root runs/main
   ```
   The exact lines run to cycle 30 (`--caustic-nmax`). Tracers run to cycle 60 (`--lamD-cycles`). At start the program prints a memory estimate per pass and refuses `--workers` above available RAM / 2.5 GB unless you add `--force`.
3. **10-seed caustic-growth checks** (the old Analysis 4 numbers):
   ```
   python -m kdpy.run_all --analyses 4 --modes annealed,quenched --seeds 0-9 --cycles 40 --dy 2 --workers 2 --root runs/a4_10seeds
   ```
4. **Analysis 5 checks** at the reference's settings (40 cycles, seeds 0-9, DY 2):
   ```
   python -m kdpy.run_all --analyses 5 --a5-seeds 0-9 --a5-cycles 40 --dy 2 --workers 2 --root runs/a5_check
   ```
5. **Analysis 5 proper** (seeds 0-19, 60 cycles; also the whole-lattice and log-normal checks):
   ```
   python -m kdpy.run_all --analyses 5 --dy 2 --workers 2 --root runs/a5_main
   ```

To redo only the summaries, CSVs, figures and checks from an existing `out/`, add `--summarize-only` to any command. `--legacy-cusps` also runs the old sampled cusp finder, for comparison; it is drawn in `a4_cusp_isolation_sensitivity.png`.

**If a worker dies** (killed by the system, usually out of memory), the run stops with an error naming the (mode, seed) it was running. A marker file `out/_running/<mode>_seed<k>.txt` exists while each pass runs. Rerun with fewer `--workers` or a smaller `--max-pieces`.

## Outputs (under `--root`)

| file | what |
|---|---|
| `out/<analysis>/<mode>_seed<k>.npz` | raw numbers of one seed, with the run's numeric settings (`settings/...`) |
| `results/<analysis>_summary.csv` | every number: mean and spread over seeds or over band x seed (Analysis 5: bootstrap intervals) |
| `results/checks.csv` | every check: expected, tolerance, got, PASS / FAIL / SKIP, why skipped, source |
| `results/config_used.json` | the settings of the run |
| `figures/a1_brightness_vs_stretch.png` | ln(amount) against ln S and r at every caustic, by brightness source; slopes by source (main and excess) |
| `figures/a2_stripwidth.png` | excess ratios E(2)/E(8), E(2)/E(4), E(4)/E(8) by source; E(2)/E(8) by time window |
| `figures/P8_band_blurs_folds.png` | one fold as a single line and as the 47-row band at b = 2, 4, 8; where each row's fold edge sits |
| `figures/P5_branch_births_by_cycle.png` | new branches per cycle (thr 1.5, 2, 3); share of caustics inside a branch |
| `figures/P6_weak_stretch_over_time.png` | share inside a branch by ln S quarter; least minus most by ln S and by r; ratio |
| `figures/P7_cutoff_S_star.png` | chance inside a branch against S: band thresholds, line widths, halfway-S table, BAND_ROWS, peak definition, halfway S against b |
| `figures/P1_weak_stretch_vs_lognormal.png` | share with S ≤ 2 against cycle with the log-normal curve and random matrices; rate by cutoff |
| `figures/P3_folds_after_focusing_kicks.png` | kick slope met by each point of the red line, folds hatched, zoom; slope before folding (all lines) |
| `figures/P4_caustics_vs_kaplan.png` | exact caustic count against cycle with λ + D/2 and λ; growth of each band and seed |
| `figures/a4_cusp_isolation_sensitivity.png` | cusp births per cycle, per length, first birth and kick slope at isolation 0, 2, 5, 10 px |
| `figures/a5_branch_decay.png` | branch count, material share, excess; weakly stretched shares; rates with 95% intervals |
| `figures/a6_dependence.png` | the four panels of dependence_plot.py |
| `figures/a6_reentry.png` | comeback against S, lean by group, comeback against lean, history ratios (S ≤ 2) |
| `figures/a6_reentry_low_cuts.png` | the three history ratios at every low cut (`--low-cuts`) |
| `figures/P2_comeback_nearness_and_lean.png` | % back at S ≤ 2 by S now and lean; three lean bins against S |

Error bars and shaded bands are always the spread (sd, ddof 1) over seeds, or over band x seed where the unit is one band of one seed. They are never computed over rays or caustics. Analysis 5 uses 95% bootstrap intervals over seeds. On log axes zeros are not drawn: the line breaks there.

## Checks

Tolerances:
- **Check-run values:** as given in the fix prompt.
- **Draft numbers (P1-P8, cusp births, Fix 1 table):** one unit of the last quoted digit, because the computation is the same.
- **Older references:** twice the quoted spread when one is quoted; otherwise 10% of the value, but never less than half a unit of the last digit.
- **Quoted ranges:** used as the range.

A check is SKIPPED when the run does not have the seeds or settings the number was made with. The settings are read from the raw files, not from the command line.

### Check run (fix prompt, Fix 4; annealed, seed 0) — run 1

| id | check | expected | tolerance |
|---|---|---|---|
| CR-share10 / 20 | share of tracer rays (every 4 px) with S ≤ 2 at cycle 10 / 20 | 0.08816 / 0.01819 | ±1e-5 |
| CR-lambda / CR-D | λ, D of seed 0 over cycles 20-60 (60-cycle run; SKIP in the check run) | 0.1525 / 0.1621 | ±0.0005 |
| CR-caustics2/4/10/20 | red centre line (row 842.93), exact raw caustic count, cycles 2, 4, 10, 20 | 4, 34, 88, 1120 | exact |
| CR-red-caustic | a raw caustic of the red line within 10 px and 0.02 cycles of (x 765, t 2.435) | nearest ≤ 1 (in units of the allowed distance) | range 0..1 |
| CR-kappa | kappa = Tau rms(kick slope), first 60 kicks | 0.3704 | ±0.0005 |
| CR-births15-iso0/2/5/10 | exact cusp births in cycle 15, red line, isolation 0, 2, 5, 10 px (fix prompt, Fix 1) | 429, 212, 79, 27 | iso 0 exact; others range [v - 3, v] |

### Fix 1 table (seed 0, red) — runs 1, 2

| id | check | expected | tolerance |
|---|---|---|---|
| F1-exact30 | exact raw caustic count at cycle 30 | 14512 | exact |
| F1-sampled4-10/20/30 | sign changes of a on the centre line sampled at 4 points per px, cycles 10, 20, 30 | 62, 474, 1706 | ±1 |
| F1-sampled32-10/20/30 | same at 32 points per px (needs `--line-dens 32`) | 78, 676, 4210 | ±1 |

### Fix 2 (quoted ranges) — run 2

| id | check | expected |
|---|---|---|
| F2-line-2v8 | single line: median E(2)/E(8) in every window 0-10, 10-20, 20-30 (mean over seeds) | within 1.65-2.4 |
| F2-band-2v8 | 47-row band (BAND_ROWS 47): same | within 1.01-1.03 |

### Draft figures (fix prompt, section 3) — run 2 (run 1 for P3)

| id | check | expected | tolerance |
|---|---|---|---|
| P1-measured / -sd | share S ≤ 2: decay per cycle 20-60, seeds 0-4 | 0.109 / 0.005 | ±0.001 |
| P1-lognormal | log-normal curve, same window | 0.083 | ±0.001 |
| P1-longtime | λ²/2D | 0.071 | ±0.001 |
| P1-random-matrices | random matrices (seed 0's slopes, default_rng(7)) | 0.111 | ±0.001 |
| P1-cut1.25 ... P1-cut10 | decay by cutoff 1.25, 1.5, 2, 3, 5, 10 | 0.110, 0.109, 0.109, 0.107, 0.104, 0.099 | ±0.001 |
| P1-x-curve / P1-x-long | measured / log-normal curve; measured / long-time rate | 1.3 / 1.5 | ±0.05 |
| P2-lean0 ... P2-lean11 | % back at S ≤ 2, S now 2-2.1, lean -90 ... +90 (15° bins), cycles 3-30, seeds 0-4 pooled | 14, 55, 63, 59, 46, 35, 30, 29, 28, 26, 18, 3 | ±1 |
| P3-new2 / P3-new3 | seed 0 red: mean kick slope at the last kick, points that fold in cycle 2 / 3 | -0.84 / -0.74 | ±0.01 |
| P3-all2 / P3-all3 | same, all points ("about 0") | 0 | range ±0.05 |
| P4-raw / -sd, P4-clean / -sd | exact caustic growth 10-24, 3 seeds x 3 bands: raw, folds > 1 px | 0.256 ± 0.009, 0.255 ± 0.009 | ±0.001 |
| P4-kaplan / P4-lambda | λ + D/2, λ (seeds 0-4, cycles 20-60) | 0.235 / 0.153 | ±0.001 |
| P5-births0 ... 5 | new branches per band, cycles 0-5 (thr 2, b 4, thick band DY 2) | 1.89, 2.33, 0.44, 0.44, 0.67, 1.00 | ±0.01 |
| P5-share1 ... 24 | % of caustics inside a branch, cycles 1-24 | 100, 99, 82, 67, 57, 50, 51, 39, 37, 31, 30, 22, 20, 22, 17, 14, 16, 13, 12, 8.5, 7.2, 5.8, 5.6, 3.4 | ±1 (±0.1 for one decimal) |
| P6-diff1 ... 11 | least minus most stretched (points), windows 2-4 ... 22-24, mean of 9 | 42, 31, 1, 7, 14, 12, 5, 8, 7, 4, 2 | ±1 |
| P7-... 6-24 | halfway S, cycles 6-24: band thr 1.5, 2, 3; line b 2, 4, 8 | 15, 11, 9; 9, 9, 9 | ±1 |
| P7-... 12-18 / 18-24 | band 1.5: 26 / 41; band 2: 14 / 16; band 3: 32 / 81; line 2 px: 12 / 13; line 4 px: 11 / 15; line 8 px: 11 / 15 | as listed | ±1 |
| P8-line-w2/4/8 | peak amount at the fold, single line, b = 2, 4, 8 | 13.2, 9.6, 9.0 | ±0.1 |
| P8-band-w2/4/8 | same, 47-row band | 6.0, 6.0, 6.0 | ±0.1 |
| P8-spread | spread of the rows' fold edge, 5th-95th percentile | 43 px | ±1 |

P5-P7 use the drafts' seeds 0-2 (`sm['ref']`) when the run has them. P1 and P2 use seeds 0-4. P4 counts use seeds 0-2; its λ and D use seeds 0-4.

### Older references — runs 2-5

| id | check | expected | tolerance | run |
|---|---|---|---|---|
| A4-growth-ann / -lamD-ann | exact caustic growth 10-30 (mean over bands, then fit) / λ + D/2 10-30, seeds 0-9 | 0.242 / 0.234 | ±0.018 / ±0.012 | 3 |
| A4-growth-que / -lamD-que | same, quenched | 0.198 / 0.185 | ±10% | 3 |
| A5-10-35 / 10-30 / 15-35 | branch regions (thr 2) decay | 0.109 / 0.100 / 0.122 | ±10% | 4 |
| A5-low-10-35 | band share S ≤ 2 decay 10-35 | 0.128 | ±10% | 4 |
| A5-lattice / A5-lognormal | whole lattice S ≤ 2 decay 20-60 / λ²/(2D) | 0.1085 / 0.0717 | ±0.0036 / ±10% | 5 |
| 6A-lag1 / lag10 / lag10c / lag20 / lag20c | Pearson ln S(N), ln S(N+1), real / copy | 0.58 / 0.955 / 0.949 / 0.980 / 0.975 | ±10% | 1, 2 |
| 6A-med30 / med30s | median S at cycle 30, real / shuffled past | 166 / 165 | ±10% | 2 |
| 6A-reset | median S of the kick alone stays within | 1.3-1.5 | range | 1, 2 |
| 6A-next-ann / -que / -copy | next-step Pearson | 0.164 / 0.164 / 0.000 | ±0.008 / ±0.102 / ±0.01 | 2 |
| 6A-dec-ann / annc / que / quec | S ≤ 2 share decay 20-40, real / copy | 0.118 / 0.132 / 0.048 / 0.115 | ±0.008 / ±0.008 / ±0.022 / ±0.036 | 2 |
| 6B-rec / 6B-lng | chance of S ≤ 2 next cycle at S 2-2.1: just left / out ≥ 3 | 0.26 / 0.41 | ±10% | 2 |
| 6B-ratio-range | per-seed ratio of the two | 0.62-0.67 | range ±10% | 2 |
| 6B-near-rec / -lng, 6B-lean | share at S ≤ 2.5; leaning +15° to +60° | 0.51 / 0.02, 0.78 | ±10% (0.02: ±0.005) | 2 |
| 6B-(i)/(ii)/(iii)-0..2 | comeback ratios, control none / S / S + lean (low set S ≤ 2) | 5.3/0.71/1.01; 3.3/0.87/1.03; 3.6/0.78/0.99 | ±10%; ±2 sd where quoted | 2 |
| 6B-que-(i)-0..2 | quenched ratio (i) | 5.4 / 0.66 / 1.00 | ±10% | 2 |

Sources: check-run values, the Fix 1 table and the cusp births are from the fix prompt (Fix 1, Fix 4). P1-P8 are from the fix prompt, section 3 (drafts `p1_decay.py`, `p2_reentry.py`, `p3_kicks.py`, `p4_p5.py`, `p6_p7.py`, `p8_blur.py`). A4 is from the stage-3 prompt. A5 is from `branch_decay_check.py`. 6A is from `dependence_collect.py` and `dependence_plot.py`. 6B is from `reentry_by_lean_*.py` and `reentry_history_ratios.py`. The `source` column of `checks.csv` names each one.

## Definitions I had to choose

Fix 1:
1. **Caustic, not cusp, as the unit.** Analyses 1-3 use every caustic record of the three exact centre lines (every 5 moments, folds narrower than 1 px merged). A caustic is "inside a branch" if its moment (rint(t · NSUB)) and strip, or a ±1 strip, is inside the label map (`in_branch`, ported).
2. **Cusp isolation.** `exact_cusps` records each birth's distance to the nearest other caustic. A birth counts at isolation d when that distance is ≥ d. The draft's distance did not wrap around x = 0 / 1920; I fixed that. The fix can only make distances smaller, so it can only remove births at isolation > 0. That is why the check range is [v - 3, v]; the width of 3 is my guess.
3. **The (765, 2.435) check** uses raw caustics (no cleaning) at every moment of cycles ≤ 3 (`--fine-until`). "Within 10 px and 0.02 cycles" means both at once, with circular x.
4. **kappa** is over the first 60 kicks (`--kappa-kicks`). The fix prompt does not say how many; if CR-kappa misses by a little, try other lengths.
5. **Legacy cusps** (`--legacy-cusps`) are used only in the isolation-sensitivity figure and the CSV.

Fix 2:
6. **Brightness of a caustic** is the largest amount in its strip or a ±1 strip at its own moment (no delay after the caustic).
7. **BAND_ROWS.** n rows 1 px apart, centred on the centre line (842.93, ...). Points per px per row = max(4, ceil(64 / n)). The 1-row case is the single line. The thick band (DY spacing) stays as a separate series.
8. **A1 main fit** is ln(amount) against ln S and r. Caustics with amount exactly 0 cannot be logged; they are counted, not hidden. The excess fit drops amount ≤ 1 and reports the count.
9. **A2** reports the median excess ratio over caustics with both excesses > 0, per seed, overall and per window. The old 90th-percentile S cut-off is dropped; P7's halfway S replaces it.

Fix 3:
10. **A5 material share** = sum over strips inside kept branches of the amount, divided by the number of strips. **Excess** = the same sum of (amount - thr). Both are per band, then averaged over the three bands. Both are fitted at the moment resolution over the same windows and bootstrap draws as the count.

Fix 4:
11. **Memory estimate** is rough: exact lines at 300 bytes per piece and pieces ≈ 1920 e^(0.3 N), capped at `--max-pieces`, plus the maps and tracers. The refusal applies only when `--workers` > 1. When RAM cannot be read, nothing is checked.
12. **Dead worker.** The error names the pass whose marker file is left. If several passes were running, all of their names are listed.

Section 2 and figures:
13. **6B at other cuts.** History (just left, cycles in the set, came back) and outcome both use S ≤ c. The "same S" strata are the S ≤ 2 strata scaled by c/2. Parts A-C and P2 stay at S ≤ 2.
14. **P1** shading is sd over seeds; the draft used min-max. Random matrices run per seed with `default_rng(7)`; P1-random-matrices checks seed 0's.
15. **P3 panel C** averages the per-line means over seeds x bands. "About 0" is checked as |mean| ≤ 0.05.
16. **P4's long window (10-30)** is fitted only where all of cycles 10-30 are within the piece budget.
17. **P5** error bars are sd over band x seed; the draft used min-max.
18. **P6** skips windows with fewer than 40 caustics (as the draft). The ratio is least / most, blank where most = 0. The r variant ranks by r = ½ ln(a² + c²).
19. **P7 peak definition**: a caustic counts when the amount next to it reaches the threshold. There is no connected region and no lifetime. The BAND_ROWS and peak variants use thr 2, b 4 (bands) or b 2/4/8 (lines). The free fit ln S_half = c - α ln thr - β ln b uses the main window. Its error bars are the spread of per-seed halfway S values.
20. **P8** uses the line at y 842.9 (the draft's rounding) and 4 points per px per band row.
21. **Reference subsets.** Checks use seeds 0-4 (P1, P2) or 0-2 (P4-P7) out of whatever the run has, so a larger run still checks against the drafts.

Kept from the previous version: the band geometry (rows 820-866, 960-1006, 1101-1147); periodic branch labelling; the A5 bootstrap (`default_rng(1)`, one resample per draw shared by every quantity); 6A next-step bins with each seed's own quantile edges.
