# Python reference scripts (already run once; their numbers are the checks in the prompt)

These are working research scripts, not a clean package. Paths inside them point to
`/home/claude/work/...` and must be changed. Use them as the reference for definitions
and conventions; the prompt asks Claude Code to turn them into a clean package.

| File | What it does | Numbers it produced (checks) |
|---|---|---|
| `kd_engine.py` | The map, MATLAB-identical kicks (`rng(seed,'twister')` stream, `randpot1d_four`, the dot-jitter draws), exact monodromy, `sigma_max`. Reproduces the MATLAB run to ~1e-14. | — |
| `bands_branches_cusps.py` | Three bands (rows 820-866, 960-1007, 1100-1147), material every 2 px in y and 0.5 px in x, 40 cycles, 20 moments per cycle: amount map H (4-px strips), sum of ln S per strip, S<=2 amount; centre line at 0.25 px: exact cusps; branches = connected H>=2 regions lasting >=1 cycle. Output per band: `br` table (t0, t1, x0, peak, mean, lnS_birth, lnS_life, low2, q5, cusp lnS, censored, first-cusp time, n cusps), `cusps` (t, x, lnS, launch x), `cusp_in_branch`, `allS2`. | early-born branches live longer; same-window stretch has no effect in annealed (25% vs 26% last >=3 cycles); cusps in least- vs most-stretched quarter end in a lasting branch 56% vs 13% |
| `branch_decay_check.py` | Visible branches alive per cycle vs weakly stretched share of the same bands; bootstrap over 10 seeds. | 10-35: 0.109 [0.089, 0.142]; 10-30: 0.100 [0.084, 0.117]; 15-35: 0.122 [0.093, 0.166]; weakly stretched share 10-35: 0.128 [0.119, 0.138] |
| `dependence_collect.py` + `dependence_plot.py` | Real S vs shuffled past vs reset; independent-steps copy; next step vs this step; S<=2 share real vs independent copy. 5 seeds, 40 cycles, tracers every 4 px. | see prompt, Analysis 6A |
| `reentry_by_lean_collect.py` + `reentry_by_lean_plot.py` | Comeback chance vs S for "just left" vs "out >= 3 cycles"; lean distribution; comeback vs lean. | see prompt, Analysis 6B |
| `reentry_history_ratios.py` | Comeback ratios for three history comparisons, within groups that look the same now (none / S / S+lean / S+lean+place). | see prompt, Analysis 6B |
