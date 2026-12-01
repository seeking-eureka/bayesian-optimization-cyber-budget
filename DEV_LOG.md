# Development log

Deviations, decisions and measured runtimes, by phase. Plan: `DEVELOPMENT_PLAN.md` v2.0.

## Owner decisions (30 November 2026)

- No skeleton existed (no `index.qmd`, `sections/`, `brief.qmd`, `_quarto.yml` or `README.md`). Built from scratch as a Medium-tier site: `index.qmd`, `model.qmd`, `optimization.qmd`, `robustness.qmd`, `reproducibility.qmd`, plus `license.qmd`. Plan references to report sections map to these pages (see `project_spec.md`).
- Board brief (`brief.qmd`, Typst) dropped at the owner's request; plan Phase 8 brief tasks skipped.
- Production budget cut from the plan's ~13,800 simulator runs to ~8,500 (owner asked for 6,000 to 9,000): V1 EI 5 / CB 3 / RF 1 seeds; V2 and V3 ParEGO 3 / SMS-EGO 2; random search and space filling 5 seeds; robustness 25 draws and 15 widened draws. The three-lever ground-truth comparison keeps 10 seeds × 40 runs. Settings in `config/study.yml` (`production`, `baselines_spec`, `robustness`).
- Stop points: apply the plan's default actions without pausing unless the study logic breaks.

## Phase 0: environment

- Packages installed with pak: mlr3 1.8.0, mlr3mbo 1.3.0, bbotk 1.13.1, paradox 1.0.1, mlr3learners 0.16.0, DiceKriging 1.6.1, ranger 0.18.0, lhs 1.3.0, emoa 0.5-3 (needed for hypervolume), plus testthat, digest, withr.
- `R/09_cache.R`: hashes are MD5 of the in-memory register and configuration (via `digest`), so quick-mode configuration changes are detected.
- `SF_CACHE_DIR` lets the pages render from `cache/quick/` during development.

## Phase 1: loss model and calibration

- Option D register changes applied: `ORG_APPETITE_P95` replaced by `ORG_APPETITE_TVAR95` (base $10M, range $7.5M to $15M, fixed, design); `UNDERREPORT_RAN` status cross-check → active; `FREQ_RAN` rationale notes the factor is applied in code.
- Calibration (200,000 years): zero-spend ALE $0.80M, TVaR95 $14.5M (plan expected ~$0.8M and ~$15M). S1 not triggered.
- `n_years` raised from 20,000 to 400,000. At 20,000 years se(TVaR95) was 6.6% of TVaR95 at zero spend; at 200,000 years it was 3.7% at the equal split. At 400,000 years it is 2.1% to 2.4% across spend levels from $0 to $5M. Runtime about 0.15 to 0.2 s per evaluation, inside the 0.5 s target.
- **Finding: spliced tail lighter than the plain lognormal.** With density continuity at the 95% splice and xi = 0.5, the GPD tail lies below the lognormal for sigma ≥ 1.8 until extreme quantiles (for example DB, sigma 2.5: 99.9% quantile $163M spliced against $385M lognormal). The plan's verification check "lognormal-only 99th percentile below the spliced one" therefore does not hold. Inputs were not changed. The check is reported as a "Finding" in the verification table and explained on the Model page; the unit test checks only the extreme-limit property (the power law eventually dominates).

## Phase 2: controls

- Overlaps apply when both levers act on the scenario (structural presence), regardless of spend. Applying them only when both have positive spend would make the multiplier jump when the first lever's spend moves off zero, breaking monotonicity.
- `combine_reductions()` kept as an alias returning the combined reduction (1 − multiplier), as in the skeleton.

## Phase 3: simulator

- Vectorized: per scenario, counts from `qnbinom` on the CRN uniforms, severities from the pool indexed by year offset, annual sums by cumulative-sum differencing.
- 50 timed evaluations at 400,000 years: median about 0.1 to 0.2 s (logged on the Model page from the cache).
- Guard: `simulate_allocation()` stops if the CRN was built for different frequency inputs.

## Phase 4: optimization

- Surrogate: `lrn("regr.km", covtype = "matern5_2", nugget.estim = TRUE, jitter = 1e-12)`, default BFGS fitting (the mlr3mbo default GP uses `rgenoud`, which is slower and not required by the plan).
- Initial design via `paradox::generate_design_lhs()` evaluated before the optimizer starts (`bayesopt_*` uses an existing archive as its initial design).
- **Finding: flat landscape at the fixed budget.** Total cost of risk varies by about 0.2% between the best allocation and the equal split, because the $3M spend dominates it. Regret on total cost of risk cannot discriminate between allocations. Efficiency and robustness regret are therefore measured on the avoidable loss (ALE): (ALE − best ALE) / best ALE. At a fixed budget this orders allocations exactly as total cost of risk does. The plan's total-cost-of-risk regret is reported alongside.
- The quick-mode check "a quick run improves on its initial design" is unreliable at 2,000 years (noise); at production size both test seeds improved on their 8-point design within 30 runs.
- Parallelism: forked workers (`mclapply`) segfaulted in `DiceKriging::predict.km` (`backsolve`) after the parent process had used BLAS. Switched to a socket cluster (`R/10_parallel.R`); every run seeds itself, so results do not depend on the worker count.
- Finalist confirmation uses fresh CRN seeds `seed + 1000 + k`; "within one standard error" uses the standard error of each finalist's mean total cost of risk, as specified.
- Knee: front point furthest from the line joining the front's two ends, with both objectives rescaled to [0, 1].

## Phase 5: comparison methods

- Ground-truth grid at step 0.01 with the 40% cap: 231 points.
- Reduced-problem BO uses an 8-point initial design (3 levers; the plan's 24 would use most of the 40-run budget).
- "Runs to within 1%" is reached almost immediately by every method because the whole three-lever grid spans about 3% in ALE; "within 0.1%" is reported as well.
- S2 (BO must beat random search at 40 runs): checked on the production results below.

## Phase 6: robustness

- Regret compares the fixed-budget candidates (V1 recommendation, equal split, insurer checklist, random-search best, space-filling best) with the best fixed-budget result in each draw (the V1 re-run or any candidate). The V3 frontier points are judged on TVaR95 against the appetite in each draw, because total cost of risk across budgets always favors spending less (plan pitfall 8).
- Verdict uses regret on avoidable loss; the plan's total-cost-of-risk verdict is reported alongside.
- Widening: additive for uniform and triangular inputs, multiplicative for log-uniform; shares clipped to [0, 1], other values to ≥ 0, `TAIL_XI` capped at 0.95.

## Phase 7: figures and pages

- Lever palette validated with the dataviz validator (light mode): `#3A6FB0, #E09F1F, #2E9E83, #C4513F, #8A63B8, #2A9FD6`; amber and sky blue are below 3:1 contrast, so every lever chart has a legend and a companion table. Navy `#1B2A47` is used for single-series marks (it fails the categorical lightness band).
- New table labels beyond the plan: `tbl-grades`, `tbl-register`, `tbl-calibration`, `tbl-finalists`, `tbl-methods`, `tbl-regret`, `tbl-stress`, `tbl-exec-alloc`, `tbl-gaps`, `fig-response-curves`.

## Production run (30 November 2026)

- **CRN design fix before the final run.** The first production attempt drew all scenarios' uniforms from one stream, so changing ransomware frequency (tornado, robustness draws) shifted every other scenario's random numbers. `make_crn()` now uses one stream per scenario for counts (seed + i) and one for severities (seed + 100 + i). Test added. The first attempt was stopped and everything was rebuilt with `--force`.
- **Measured runtime:** full pipeline 17.1 minutes wall clock on 12 cores (8 socket workers): calibration 0.6 s, verification 14 s, surrogate demo 12 s, V1 109 s, V2 175 s, V3 184 s, finalists 11 s, baselines 50 s, ground truth 106 s, efficiency 0.1 s, robustness 270 s, identity 88 s. The reworked identity case (below) took 1,056 s, so a clean rebuild now takes about 33 minutes.
- **Verification:** 4 Pass, 1 Finding (tail). se(TVaR95) 1.9% at zero spend, 2.0% at the equal split. Median evaluation 0.16 s.
- **Calibration:** zero-spend ALE $0.81M, TVaR95 $14.5M; a loss occurs in 18% of years.
- **V1:** EI runs stopped after 26 to 80 runs (20 without improvement). Recommendation (finalist 3 of 5, chosen on TVaR95 within one standard error): PAM $0.81M, HARD $0.60M, RES $0.50M, PATCH $0.42M, LOG $0.38M, EDR $0.31M. ALE $0.355M, TVaR95 $6.81M. Finalists differ by about $600 a year in mean total cost of risk (about 0.3 standard errors).
- **V2:** the Pareto front is a single point. At the fixed budget the allocation that minimizes ALE also minimizes TVaR95 (ransomware drives both). The plan's check "quick front has at least 5 points" fails for a substantive reason; reported on the Optimization page.
- **V3:** 62-point front. $1.53M → TVaR95 $8.96M; $2.96M → $6.95M; $5.0M → $5.59M. Cheapest point inside the $10M appetite: $1.10M. Knee: $1.64M ($8.57M).
- **Comparison methods (six levers, median of seeds' best):** excess ALE over the best: CB 1.0%, random-forest surrogate 1.0%, space filling 1.0%, random search 2.3%, equal split 2.5%, insurer checklist 6.5%.
- **Ground truth (S2):** grid optimum HARD $1.2M, EDR $0.9M, RES $0.9M; the grid spans 3.0% in ALE. At 40 runs the median BO run is 0.015% *below* the grid optimum (it searches between grid points); random search is 0.049% above and space filling 0.022% above. BO beats random search: S2 not triggered. Runs to within 0.1% (median): BO 10.5, random search 13, space filling 10.5; share of seeds reaching 0.1%: 100%, 90%, 80%.
- **Hypervolume (median final):** V2 ParEGO 0.301, SMS-EGO 0.302; V3 ParEGO 30.0, SMS-EGO 30.4.
- **Robustness (S3):** verdict **stable**: the recommendation is within 5% avoidable-loss regret in 92% of 25 draws (plan's total-cost-of-risk measure: 100%, stable). Widened ranges: 93% of 15 draws, stable. Frontier allocations inside the appetite across draws: zero spend 20%, $1.5M 48%, $3M 64%, $5M 80%. Halving weak and gap control effects moves the best mix away from PAM (gap-graded) to resilience and patching. The lognormal-only tail gives a *higher* TVaR95 ($7.55M against $6.81M), consistent with the tail Finding. Tornado top inputs: SEV_MED_RAN, SEV_SIGMA_RAN, FREQ_RAN, UNDERREPORT_RAN, TAIL_XI; 4 of the top 15 are control inputs.
- **Identity case reworked.** With one seed, the seven-lever V1 found a worse allocation (TVaR95 $6.96M) than the base recommendation with ID at zero ($6.81M), which is inside its search space. The case now pools 3 seeds for V1 and 3 for V3 and adds a direct scan moving 0% to 20% of the budget to ID. Result: ID takes 4.6% (mainly from PAM −2.6 points, RES −1.9 points); TVaR95 $6.81M → $6.75M. Scan: 5% to ID gives a slight improvement, 10% breaks even, 20% is worse ($7.04M).
- **Pages:** all reader notes are 61 to 83 words in the rendered text; values come from the cache through inline R.
