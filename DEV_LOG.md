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

## External review fixes (1 December 2026)

Source: `2026-12-01_pp_bayesian_optimization_project_critical-review.md` and its coding-agent fix list (F01 to F30). Owner decisions: compute budget raised to about 100,000 to 120,000 evaluations (greedy steps of $100K plus a 30-run polish per draw; 200 + 100 draws); UNDERREPORT_RAN set to 1; keep the $10M appetite fixed if the gate fails; minimal option for size scaling; CPI-U 2015 = 237.017 and 2025 = 321.943.

### Calibration and register
- F01: one UNDERREPORT_s row per scenario, all 1; new `freq_basis` column (all `insurance`); validator stops if an insurance-based rate carries a factor other than 1. This reverses the plan's Option D.
- F02: Wheatley et al. removed from FREQ_* sources; FREQ_* regraded weak; rationale notes the smaller-firm pricing data.
- F03 (minimal): wording now says the frequency values were scaled for size when the register was compiled; no size parameter exists in code.
- F04: SEV_MED_DB regraded moderate; CPI_ADJ_DB = 321.943 / 237.017 = 1.358 multiplies the breach median.
- F05: the splice now matches the lognormal mean excess at the threshold (closed form, not numerical integration), with shape max(TAIL_XI, local mean-excess slope) capped at 0.95. Deviation: matching the mean excess alone still gave a lower TVaR95 than the plain lognormal ($6.85M against $7.24M), because the $500M event cap removes more from the heavier tail. The GPD scale is therefore also raised to the smallest value at which the GPD quantile is at or above the lognormal quantile everywhere above the splice (grid of 1,000 points, 0.01% margin). Every event is then at least as large as under the lognormal, so the p99 and TVaR95 check is a deterministic pass, not subject to Monte Carlo noise. The mean-excess unit test is analytic (sample mean excess has infinite variance for shapes of 0.5 or more).
- F06: `appetite_value()` with rules fixed / ratio; calibration caches `gate`. **The gate fails:** zero-spend TVaR95 is below the $10M appetite under the corrected calibration. The appetite stays at $10M (owner deferred to judgment; moving it would make the headline true by construction) and the Overview says so.
- n_years raised from 400,000 to 1,000,000: with lower event counts, se(TVaR95) was 3.6% to 4.5% at 400,000 years. Two exact speedups keep an evaluation at about 0.24 s: counts skip `qnbinom` when the uniform is at or below P(N = 0), and quantiles are computed from the non-zero years only (identical to `quantile()`, type 7).

### Model structure
- F07: symmetric pair overlap r_pair = (1 - w)(1 - (1 - rA)(1 - rB)) + w max(rA, rB); rows renamed OVERLAP_HARD_PATCH and OVERLAP_EDR_LOG with the old values.
- F08: DEP_RAN_DB (base 0) with its own CRN streams (seed + 200, seed + 201), so p = 0 is bit-identical; stress case p = 0.3.
- F09: `ale_analytic()` in closed form (lognormal partial expectation plus GPD limited expected value); agrees with the simulation within about 1.2 standard errors.

### Optimization and benchmarks
- F10: `v1_objective: tvar` (default); finalists chosen on TVaR95 with ALE as tie-break; a total-cost-of-risk V1 run is kept as a comparison row.
- F11: `baseline_greedy()` ($100K steps on simulated TVaR95; $10K steps on analytic ALE) and `baseline_exact_ale()` (nloptr SLSQP, 20 starts). CMA-ES (optional) not implemented.
- F12: full six-lever grid at 5% (27,237 points), scored in parallel.
- F13: near-optimal region within 1% of the best TVaR95 across all evaluated fixed-budget allocations; tables round to $0.05M.
- F14: frontier rebuilt from fixed-budget TVaR95 minimization at 21 budgets (greedy plus 30-run warm-started polish), a neighbor pass that tries each neighbor's optimum rescaled, and the union with ParEGO/SMS-EGO points and all V1 archives. V3 now also penalizes the share cap relative to actual spend, so all frontier points obey the same cap. Pareto ties within a dollar of spend are collapsed. Test: no V1 or stress point dominates the frontier.
- F15: knee = first budget where TVaR95 falls by less than $2 per extra dollar; sensitivity at rates 1, 2 and 4.
- F16: stick-breaking search space with Beta(1, K - k) breaks (uniform cube maps to uniform simplex); cap enforced by a penalty of 50 x excess share ($M); GP nugget fixed at 1e-8 x variance (`nugget.stability`). The random-search and space-filling baselines keep the weight-repair map.

### Robustness
- F17: per-draw optima: exact for ALE, greedy plus a 30-run polish warm-started from greedy and exact for TVaR95. Regret on TVaR95 (primary) and ALE; best in a draw is the lower of the draw optimum and every fixed-budget candidate, so regret is never negative (`optimizer_beaten` records when a candidate beat the draw optimizer). Normalized regret added. 200 draws and 100 widened draws; Wilson 95% intervals.
- F18: verdict rule as specified, extended: if the share is at least 80% but the stable conditions fail, "flat objective: the split matters little"; below that, conditional (at least 50%) or fragile.
- F19: robust frontier: share of draws inside the appetite with Wilson intervals, median and 80th percentile TVaR95, for all 21 frontier allocations.
- F20: tornado relabeled as level sensitivity; decision-sensitivity table (greedy re-optimization at low and high values of the top 15 inputs); regression-based EVPPI by input group (guarded when a group has too many inputs for the number of draws).

### Scope extensions and text
- F21: RATCOR and break-even cost of capital (COST_OF_CAPITAL = 10%, design).
- F22: annual aggregate excess-of-loss cover (INS_ATTACH $5M, INS_LOADING 2, INS_LIMIT_MAX $100M); the limit is solved so the premium equals the amount offered, capped at the largest limit.
- F23: ID_FREQ_MAX_RAN already existed (the review missed it). The identity case now runs 5 seeds, each warm-started with the six-lever recommendation, and applies the promotion rule; the V3 identity runs were dropped. The "firm already has MFA" rationale was removed from the page.
- F24: insurer checklist dropped (undocumented weights).
- F25: the BO value paragraph is generated from the evaluation count, grid size and time per evaluation. Slow-simulator demonstration (optional) not implemented.
- F26: hypervolume normalized with fixed ideal and nadir points from the config; 5 ParEGO and 5 SMS-EGO seeds per variant; mean and standard error; V2 degeneracy stated when the front has one point.
- F27: `date: today`; runs-to-within values come from the cache; "approximately maximized"; cap-binding and cap-boundary statements generated.
- F28 to F30: appetite framed as a premise; limitations list extended; phishing-training conversion in the register rationale (10% click rate and 35% phishing share are labeled illustrative assumptions).
- Ground rule 7: italics removed from the pages.

### Production run after the review fixes (1 to 2 December 2026)
- Full `run_all.R --force`: 581.6 minutes wall clock (calibration 1 s, verification 16 s, surrogate demo 12 s, V1 31 s, finalists 11 s, V2 236 s, V3 207 s, baselines 119 s, three-lever ground truth 194 s, six-lever grid 2,518 s, frontier 409 s, robustness 28,626 s, sensitivity 2,503 s, identity 11 s, transfer 1 s). Far above the 1.5 to 2 hour estimate. Timed in the foreground, one robustness draw takes about 5 to 7 s of work, but in the background run wall time ran far ahead of CPU time (one profiled draw: 4.7 s CPU, 236 s wall). The likely cause is the operating system throttling background processes, plus memory contention among 8 workers at 1,000,000 years; not confirmed.
- **Bug: V1 stopped after the initial design.** The stagnation terminator (20 runs without improvement) counted the 24-point design, so every V1 run, the total-cost-of-risk run and every identity seed stopped at 24 to 25 evaluations. Fixed: early stopping now needs both stagnation and at least n_init + 20 evaluations. Affected steps rerun: V1, frontier (uses V1 archives), finalists, region, efficiency, sensitivity, identity, transfer.
- **Deviation: finalists pool every fixed-budget method.** After the fix, BO still stops short of greedy allocation and the full-grid optimum in some seeds. The finalists now come from the best allocations of all methods (BO runs, random search, space filling, greedy, exact ALE, top 50 grid points), so the recommendation does not depend on which search did best. The finalist table names the method that found each one.
- **Robustness patched, not rerun.** Only the recommendation changed. Each draw's own optimum and every other candidate are independent of it, so `scripts/patch_robustness.R` re-scores the recommendation in all 300 stored draws on the same seeded years and rebuilds the regret tables, verdicts, EVPPI, tornado and stress-case scores. The result equals a full rerun of the robustness step. `rescore_candidate()` forces its arguments, because lazy promises pointing at the caller's globals fail on socket workers.
- Pareto front: spend ties within a dollar are collapsed (a V3 point and a fixed-budget point at "$5M" differed in the last decimal place and both survived).
- Reruns: V1 1,014 s, frontier 344 s, finalists 11 s, robustness patch 37 s, sensitivity 342 s, identity 26 s, transfer 1 s. A clean `run_all.R --force` on this machine is therefore about 10 hours, dominated by the robustness step.

### Final results after the review fixes
- Calibration: zero-spend ALE $0.38M (ransomware 32%, breach 35%, third-party 23%, BEC 10%); TVaR95 $7.51M, below the $10M appetite (gate FALSE). All 5 verification checks pass (se(TVaR95) 2.1% to 2.6%; spliced TVaR95 $7.51M against lognormal-only $7.37M).
- Recommendation (from pooled finalists): the exact ALE optimum. HARD $0.72M, LOG $0.68M, PAM $0.66M, PATCH $0.46M, RES $0.31M, EDR $0.18M; TVaR95 $3.79M, ALE $0.190M. 104 evaluated allocations lie within 1% of the best TVaR95; EDR's range includes zero; the cap does not bind (largest share 24%).
- Methods (excess TVaR95 over the full-grid optimum $3.790M): exact ALE 0.10%, greedy 0.12%, space filling 0.49%, BO EI 1.12%, BO CB 1.4%, random search 1.97%, equal split 2.03%, BO forest and BO on total cost of risk 2.9%. Simple and exact methods beat BO on this problem.
- V2 front: a single point (degenerate). Hypervolume (normalized): V2 ParEGO 0.668 and SMS-EGO 0.666; V3 ParEGO 0.638 and SMS-EGO 0.493 (gap 3.1 standard errors).
- Frontier: $1.5M gives $4.71M, $3M $3.79M, $5M $3.27M; knee $0.50M at $2 per dollar ($1.25M at 1, $0 at 4).
- Robustness (200 draws): verdict stable, 94% of draws within 5% on TVaR95 (Wilson 90% to 97%) against 76% (69% to 81%) for the equal split. ALE verdict stable; widened ranges (100 draws) conditional at 76%. The draw optimizer was beaten by a candidate in 0.5% of draws. Probability inside the appetite: 52% at zero spend, first reaches 80% at $1.75M, 90% at $3M, 93% at $5M. Halving weak and gap effects moves the top two from hardening and logging to hardening and PAM. Decision sensitivity: the top lever changes in 23 of 30 cases but the recommendation's regret stays at or below 2.2%. EVPPI: control effects $42K, severity $14K, frequency $6K of TVaR95.
- RATCOR at 10%: no spend is cheapest; break-even charge 80% for the recommendation, 51% at $1.5M, 119% at $5M.
- Insurance: a $0.20M premium buys the full $100M layer above $5M and cuts TVaR95 from $3.79M to $2.00M (loading 2, a design assumption).
- Identity: best seven-lever split gives TVaR95 $3.788M against $3.793M (-0.1%) but shifts 8.2 points of share (logging up, hardening down), so the promotion rule triggers on share movement. Not promoted: it needs a full rerun; left to the owner.

### Limitations and the MFA question (2 December 2026)
- Owner asked whether identity's small gain means the model undervalues MFA or reflects a strategic issue. New cached step `identity_whatif` (`identity_whatif()` in `R/07_robustness.R`; hypothetical values in `config/study.yml: identity_whatif`) scans identity shares of 0% to 30% under five assumption sets. Best TVaR95 change: as modeled -0.9% (5% share); no MFA in place today -5.2% (15%); ransomware effect at its register high -1.8% (10%); hypothetical 30% breach effect -3.0% (10%); all three -12.3% (15%). Tail-year loss shares under the recommendation: breach 29%, third-party 28%, ransomware 25%, BEC 17%.
- Conclusion on the Robustness page ("Is MFA undervalued?"): both. Modeling choices (50% baseline, no breach effect) suppress MFA's value; strategically, MFA is largely already bought, lowers only frequency, and touches part of the tail. The seven-lever BO identity search (-0.1%) under-explored: a simple share scan finds -0.9%.
- Reproducibility page: new limits-of-reproducibility item on the ~10-hour rebuild (and how to shorten it); new model limitations 11 (narrow MFA modeling) and 12 (search reliability falls with dimensions); new row in "What would change the conclusions".

### Pre-commit improvements (2 December 2026)
- Overview: new section "What did not go as expected" (generated from the cache): BO not needed (greedy 0.12% and exact 0.10% above the best split against BO 1.12%); baseline inside the appetite; V2 degenerate; the split barely matters (equal split 2.0% worse); weak financial case (break-even cost of capital 80%); slow rebuild. Subtitle changed to "Testing Bayesian Optimization on a Cyber Control Budget".
- Production cache (`cache/*.rds`, about 2 MB) is now committed; only `cache/quick/` is ignored. Reproducibility quick start and caching text updated: the site renders from a fresh clone; `run_all.R --force` is optional.
- README and project_spec.md rewritten for the current pipeline, findings and open decisions.

### Identity promoted and clean rebuild (2 December 2026)
- Owner approved promoting identity and MFA into the main search (the review's F23 rule triggered on share movement) and one clean end-to-end rebuild. Both are done in a single `run_all.R --force`, which also replaces the earlier patched results.
- `config/study.yml`: ID status active; register ID rows active (ID_K50 and ID_BASELINE now enter the parameter draws). Every search now has 7 levers.
- Full grid: a 5% grid has 144,186 points with 7 levers (about 10 hours alone), so the step is 1/15 of the budget ($200K at $3M): 33,390 points. Quick mode uses a 20% step.
- Lever palette: identity gets #D16BA5 (7-color palette validated with the dataviz script in lever order; all checks pass).
- Identity step replaced by `compare_without_identity()`: the best split without identity (greedy plus polish) against the recommendation. `identity_whatif()` now scans identity's share against the recommendation's other levers.
- Text generalized from "six levers" to the computed lever count; tests updated for 7 levers (one test had compared the exact optimizer with a $3.5M equal split; corrected to the $3M budget).
- Clean seven-lever rebuild: 687.6 minutes (11.5 hours), no errors. Steps: calibration 1 s, verification 15 s, surrogate demo 13 s, V1 95 s, V2 210 s, V3 217 s, baselines 100 s, three-lever ground truth 140 s, seven-lever grid 7,452 s, frontier 2,927 s, finalists 10 s, robustness 29,310 s, sensitivity 697 s, identity 54 s, identity what-if 4 s, transfer 1 s. These results come from one end-to-end run of the final code; the earlier patched results are superseded.
- Results: recommendation (exact ALE optimum via pooled finalists) HARD $0.69M, LOG $0.63M, PAM $0.63M, PATCH $0.44M, RES $0.29M, ID $0.16M, EDR $0.16M; TVaR95 $3.758M. Best split known: greedy (TVaR95 $3.756M); exact within 0.05%, full grid within 0.14%, BO EI 3.24%, random search 2.04%, equal split 3.54%. Verdict stable: 87% within tolerance (82% to 91%) against 47% for the equal split. Identity: 5.4% of the budget, TVaR95 1.0% lower than the best split without it. Probability inside the appetite first reaches 80% at $1.75M. Break-even cost of capital 79%.
- Text fixed after the rebuild: the best method is named from the data (greedy, not the grid); the rebuild bullets now say one end-to-end run; EVPPI comparison generated; runtime figures updated to 11.5 hours.
