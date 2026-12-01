# Spending to the Frontier: Development Plan

Build instructions for the coding agent, version 2.0, 30 November 2026. Owner: Patrick Lefler (Seeking Eureka).

This plan turns the `spend-frontier` skeleton into the full study: a Monte Carlo cyber loss simulator, Bayesian optimization of control spend across three study variants, comparison methods, robustness tests and a rendered report and board brief. It is the single-file version of the four-page Quarto plan (`spend-frontier-devplan`: `index.qmd`, `model-spec.qmd`, `build-phases.qmd`, `quality.qmd`); the content is identical.

| Part | Contents |
|---|---|
| [1. Overview](#1-overview) | Rules, settled decisions, current repository state, architecture |
| [2. Model specification](#2-model-specification) | Formulas, search spaces, optimizer settings, comparison methods, robustness tests, config and register changes |
| [3. Build phases](#3-build-phases) | Phases 0 to 8 with tasks and acceptance checks |
| [4. Quality and handoff](#4-quality-and-handoff) | Tests, definition of done, stop points, pitfalls, function index |

---

## 1. Overview

### Ground rules

1. `data/assumptions_register.csv` is the single source of truth for model inputs. Read values with `param(reg, "ID")`; never hard-code them. Study settings come from `config/study.yml` as `cfg`.
2. Keep the report's section structure. Fill placeholders; do not reorganize.
3. R and Quarto only. Do not commit, push or open pull requests; the owner pushes code.
4. Give every function a roxygen block (`#'`) like the existing stubs.
5. Log every deviation, decision and measured runtime in `DEV_LOG.md`. If an installed package behaves differently from this plan, keep the plan's intent, follow the package documentation, and log it.
6. At a STOP point, write the report it asks for and wait for the owner.

### Settled decisions

| Topic | Decision |
|---|---|
| Optimizer | `mlr3mbo` with `bbotk` and `paradox` |
| Active levers | HARD (hardening), PAM (privileged access), EDR, LOG (logging and SOC), PATCH, RES (backups and incident response) |
| Identity and MFA (ID) | Candidate only; run as a sensitivity case in Phase 6 |
| Phishing training (TRAIN) | Excluded; teaching point only |
| Scenarios | RAN ransomware, BEC email compromise and funds-transfer fraud, DB data breach, TP third-party compromise |
| Calibration (Option D) | Multiply ransomware frequency by `UNDERREPORT_RAN` (5.29), and use TVaR95 (mean loss in the worst 5 percent of years) as the board tail measure |
| Board appetite | $10M on TVaR95, graded design. A pre-check gives a zero-spend TVaR95 of about $15M under Option D, so the $25M appetite would already be met. |
| Brief | Typst PDF, two pages |

### Repository state

The skeleton renders with `quarto render`. Live code: the register reader and validator, parameter draws, table helpers (`R/01_assumptions.R`), `response_effect()` and `combine_reductions()` (`R/03`), and `plot_response_curves()` (`R/08`). Everything in `R/02`, `R/04` to `R/07` and the rest of `R/08` is a documented stub that calls `stop()`. Sections in `sections/` hold goal callouts, To do lists and `eval: false` placeholder chunks with fixed figure labels.

Register columns (keep the names): `param_id, block, lever, parameter, applies_to, unit, base, low, high, uncertainty_dist, evidence_grade, sources, rationale, status`. `applies_to` holds scenario codes separated by `; `, or `all`. Triangular draws use `base` as the mode.

### Architecture

```
register + config
  -> R/02 loss model: CRN object, counts, spliced severities
  -> R/03 controls: allocation -> frequency and severity multipliers
  -> R/04 simulate_allocation(): metrics for one allocation
  -> R/05 Bayesian optimization (V1, V2, V3)        -> cache/v1.rds, v2.rds, v3.rds
  -> R/06 comparison methods and ground truth       -> cache/baselines.rds, ground_truth.rds
  -> R/07 robustness and identity case              -> cache/robustness.rds
  -> R/08 figures + sections read cache             -> index.html, brief.pdf
```

New files: `R/09_cache.R`, `scripts/run_all.R` (full pipeline; `--quick` and `--force` flags), `scripts/run_phase.R`, `scripts/calibration_report.R`, `tests/testthat.R`, `tests/testthat/`, `DEV_LOG.md`, `cache/` (git-ignored).

The report never runs the optimizer. Chunks call `load_result()` and show a short "Result not yet generated" callout when the cache is missing, so the report renders at every stage. Quarto freeze does not track included section files: after editing sections or R code, run `rm -rf _freeze && quarto render`.

---

## 2. Model specification

Exact formulas and settings. The tests in [Part 4](#4-quality-and-handoff) check each one.

### Controls

Effect map. Build it from active `control_effect` rows; a row is frequency if `param_id` contains `_FREQ_`, severity if `_SEV_`. Expand `all` to every scenario. Expected result:

| Lever | Frequency applies to | Severity applies to |
|---|---|---|
| HARD | RAN, DB, TP | none |
| PAM | RAN, DB | RAN, DB |
| EDR | RAN, DB | RAN, DB |
| LOG | all | all |
| PATCH | RAN, DB, TP | none |
| RES | all | RAN (`RES_SEV_MAX_RAN`); DB, BEC, TP (`RES_SEV_MAX_OTHER`) |
| ID (candidate) | BEC, RAN | none |

Response curve (implemented): `r(x) = m * (1 - b) * x / (x + k50)`, from `*_MAX`, `*_K50`, `*_BASELINE`.

Combination per scenario and type: `multiplier = prod(1 - r')`. Overlaps discount the second lever only when both apply: frequency pair (HARD, PATCH) multiplies `r_PATCH` by `1 - INT_HARD_PATCH`; severity pair (EDR, LOG) multiplies `r_LOG` by `1 - INT_EDR_LOG`. Replace `combine_reductions()` with `combine_to_multiplier(reductions, overlaps)` and keep the old name as an alias. `allocation_to_multipliers(alloc, reg, cfg)` returns `freq_mult` and `sev_mult` by scenario, each in (0, 1]; levers missing from `alloc` count as zero spend.

### Loss model

Counts use common random numbers (CRN): one pre-drawn uniform per year and scenario, so that lowering a multiplier never raises a count:

`N[y, s] = qnbinom(U_count[y, s], size = NB_SIZE, mu = FREQ_s * adj_s * freq_mult_s)`, where `adj_RAN = UNDERREPORT_RAN` and `adj_s = 1` otherwise.

Severity: spliced lognormal body and generalized Pareto tail. With `mu = log(SEV_MED_s)`, `sigma = SEV_SIGMA_s`, `q = TAIL_SPLICE_Q`, `xi = TAIL_XI`:

```
u    = qlnorm(q, mu, sigma)
beta = (1 - q) / dlnorm(u, mu, sigma)          # density continuity at u
x(V) = qlnorm(V, mu, sigma)                     if V <= q
     = u + (beta / xi) * ((1 - w)^(-xi) - 1)    if V > q, with w = (V - q) / (1 - q)
loss = min(x * sev_mult_s, EVENT_CAP)
```

`tail_model = "lognormal"` uses `qlnorm(V)` throughout.

CRN pool: for each scenario, pre-draw severity uniforms sized to the zero-spend counts plus a 10 percent buffer. Index the pool by year offset (`cumsum` of zero-spend counts) so a given year and event always use the same uniform. `make_crn(reg, cfg, seed, n_years)` returns `U_count`, `offsets`, `U_sev`, the seed and a register hash. Rebuild it whenever frequency inputs change.

### Simulator output

`simulate_allocation(alloc, reg, cfg, crn, tail_model)` returns: `ale` (mean annual loss), `tvar` (mean of years at or above the 0.95 quantile; the board measure), `p95`, `p99`, `spend`, `tcor` (ALE plus spend), `by_scenario`, `se_ale` and `se_tvar` (20 batch means) and `runtime_sec`. Vectorize all of it. The target is 0.5 seconds or less at 20,000 years. If `se_tvar` is above 3 percent of `tvar`, raise `n_years` and log the change.

### Search spaces

Fixed budget (V1, V2): raw weights `w_l` in [0.01, 1]. `weights_to_allocation(w, budget, cap)` normalizes to shares, then repeatedly clips shares above `BUDGET_MAX_SHARE` and spreads the excess across the other levers in proportion to their shares, then multiplies by the budget. Store both the raw weights and the repaired allocation in the archive.

Variable budget (V3): spend `x_l` in [0, cap × 5M]; if the total is above 5M, scale it down proportionally.

### Variants and optimizer

| Variant | Budget | Objectives (minimize, in $M) | Loop |
|---|---|---|---|
| V1 | `BUDGET_TOTAL` | `tcor` | `bayesopt_ego` |
| V2 | `BUDGET_TOTAL` | `ale`, `tvar` | `bayesopt_parego`; `bayesopt_smsego` for comparison |
| V3 | up to $5M | `spend`, `tvar` | `bayesopt_parego`; `bayesopt_smsego` for comparison |

Settings: Latin hypercube initial design of 24 points (`generate_design_lhs`) and 120 evaluations in total. The surrogate is `srlrn(lrn("regr.km", covtype = "matern5_2", nugget.estim = TRUE))`, with one learner per objective for SMS-EGO. Acquisition is `acqf("ei")`, with `acqf("cb", lambda = 2)` for comparison. The acquisition optimizer is `acqo(opt("random_search", batch_size = 1000), trm("evals", n_evals = 10000))`. V1 also stops after 20 evaluations without improvement. Run one V1 check with a `regr.ranger` surrogate. The CRN seed is `cfg$study$seed`; optimizer replicate seeds are `seed + 1:10`. Check function names against the installed version.

Finalists: the five best V1 allocations, each re-run with 10 fresh CRN seeds. Recommend the best mean `tcor`; within one standard error, prefer the lower `tvar`. `frontier_points()` returns the V3 point closest to each of $1.5M, $3M and $5M, plus the knee (the point furthest from the line joining the two ends of the frontier).

### Comparison methods

| Method | Specification |
|---|---|
| Equal split | Budget split evenly across the six levers |
| Insurer checklist | EDR 0.25, PAM 0.20, RES 0.20, PATCH 0.15, HARD 0.10, LOG 0.10 (design assumption) |
| Random search | Dirichlet(1) shares, repaired, 120 evaluations, 10 seeds |
| Space filling | Latin hypercube on weights, repaired, 120 evaluations, 10 seeds |
| Ground truth | HARD, EDR, RES only; full grid at share step 0.01 within the cap. BO, random search and space filling then run on the same reduced problem with 40 evaluations and 10 seeds |

Efficiency measures: simple regret against the grid optimum, and the number of evaluations needed to get within 1 percent of it. For V2 and V3, hypervolume, with the reference point at 1.1 times the worst value seen for each objective.

### Robustness

| Test | Procedure |
|---|---|
| Parameter draws | 30 register draws (`draw_parameters`). For each: rebuild the CRN, re-run V1 with 60 evaluations, and evaluate the candidates: the V1 recommendation, the three V3 budget points and the four comparison methods. |
| Regret | (candidate `tcor` − best `tcor` in that draw) / best |
| Shrink | Multiply `control_effect` rows graded weak or gap by 0.5; re-run V1 |
| Widen | Widen weak, expert and gap ranges by a factor of 1.5 around base, clipped to valid limits; repeat the draws |
| Budgets and tail | V1 at $1.5M, $3M and $5M; V1 with the lognormal-only tail |
| Tornado | Each active uncertain input set to its low and high value; change in `tvar` for the recommendation; top 15 inputs |
| Identity | Copies of the register and config with ID active; re-run V1 and V3; report which levers lose budget share to ID |

Verdict: stable if regret is 5 percent or less in at least 80 percent of draws; conditional if 50 to 80 percent; fragile if below 50 percent.

### Register and config changes

Register, Phase 1. These apply Option D and must be logged:

- `FREQ_RAN`: set `rationale` to say that `UNDERREPORT_RAN` is applied in code, and change the status of `UNDERREPORT_RAN` from cross-check to active.
- Replace `ORG_APPETITE_P95` with `ORG_APPETITE_TVAR95`: base 10,000,000, low 7,500,000, high 15,000,000, fixed, design.
- Update the section text, `gap_rows()` callers and brief references that name the old ID.

Add to `config/study.yml`:

```yaml
simulation: { tail_measure: tvar, tail_quantile: 0.95, n_batches: 20, max_tail_se_share: 0.03 }
baselines_spec: { n_seeds: 10, insurer_checklist: { EDR: 0.25, PAM: 0.20, RES: 0.20, PATCH: 0.15, HARD: 0.10, LOG: 0.10 } }
ground_truth: { levers: [HARD, EDR, RES], grid_step_share: 0.01, n_evals: 40 }
robustness: { n_evals_per_draw: 60, regret_tolerance: 0.05, stable_share: 0.80, conditional_share: 0.50 }
quick: { n_years: 2000, n_init: 8, n_evals: 20, n_effect_draws: 3, n_seeds: 2 }
```

---

## 3. Build phases

Work through the phases in order. A phase is complete when its checks pass, every test passes, and it has an entry in `DEV_LOG.md`. Specification references point to [Part 2](#2-model-specification).

### Phase 0: Environment

| Task | Work | Check |
|-|--------|------|
| 0.1 | Install `full_packages` and `testthat`; `renv::init()`, `renv::snapshot()` | `check_packages(full_packages)` is TRUE |
| 0.2 | Create `DEV_LOG.md`, `scripts/`, `tests/` | Test runner executes |
| 0.3 | `R/09_cache.R`: `save_result()`, `load_result()` (NULL if missing), `has_result()`, `result_is_stale()`; store register and config MD5 hashes, timestamp and package versions | Round-trip test |
| 0.4 | Let `R/_setup.R` load the full packages only when they are installed | Skeleton still renders |

### Phase 1: Loss model and calibration

| Task | Work | Check |
|-|--------|------|
| 1.1 | `severity_quantile()`, `draw_severity()` | Continuous at the splice; matches `qlnorm` when lognormal; capped; monotone |
| 1.2 | `make_crn()`, `draw_counts()` with the ransomware adjustment | Counts never rise as the multiplier falls; mean within 3 standard errors at 200,000 years |
| 1.3 | `simulate_scenario()` | Zero-spend ALE within 5 percent of a direct simulation |
| 1.4 | Apply the Option D register changes (see Register and config changes); `scripts/calibration_report.R` | Zero-spend TVaR95 is above the $10M appetite (expected about $15M); ALE is about $0.8M; numbers logged |

### Phase 2: Controls

| Task | Work | Check |
|-|--------|------|
| 2.1 | `effect_map()`, `active_levers(cfg)` | Matches the effect table; no ID or TRAIN rows unless requested |
| 2.2 | `combine_to_multiplier()` with alias | Overlap applies only when both levers are present |
| 2.3 | `allocation_to_multipliers()` | Zero spend gives all ones; PATCH moves only RAN, DB and TP frequency; multipliers never rise with spend |
| 2.4 | `lever_scenario_matrix()` for report Section 4 | Renders |

### Phase 3: Simulator

| Task | Work | Check |
|-|--------|------|
| 3.1 | `simulate_allocation()` | All outputs present; 0.5 seconds or less per evaluation |
| 3.2 | `verify_simulator()` returning a pass/fail table | Zero spend reproduces the baseline exactly; each lever moves only its own scenarios; ALE and TVaR never rise with spend; Monte Carlo error under the threshold; the lognormal-only 99th percentile is below the spliced one |
| 3.3 | Time 50 evaluations | Logged |

### Phase 4: Optimization

| Task | Work | Check |
|-|--------|------|
| 4.1 | `weights_to_allocation()`, `build_search_space()` | Shares sum to 1; no share above the cap; same input gives the same output |
| 4.2 | `make_objective()`, which stores the allocation and metrics in the archive | Five-evaluation smoke test |
| 4.3 | `run_bo_single()` returns the archive, best allocation, convergence history and settings | A quick run improves on its initial design |
| 4.4 | `run_bo_multi()` for ParEGO and SMS-EGO returns the archive, front and hypervolume history | The quick front has at least 5 points |
| 4.5 | `confirm_finalists()`, `frontier_points()` | Recommendation and knee identified |
| 4.6 | Production runs: V1 with EI (10 seeds), CB (10 seeds) and random forest (1 seed); V2 and V3 with ParEGO (5 seeds) and SMS-EGO (5 seeds) | `v1.rds`, `v2.rds` and `v3.rds` cached |

### Phase 5: Comparison methods and efficiency

| Task | Work | Check |
|-|--------|------|
| 5.1 | Four comparison methods, returning the same structure as `run_bo_single()` | Quick runs complete |
| 5.2 | `ground_truth_frontier()` and a three-lever BO run | Grid size and optimum logged |
| 5.3 | `regret_curve()`, `hypervolume_curve()`, `runs_to_within()` | BO median regret at 40 evaluations beats random search, or STOP |
| 5.4 | Production runs | `baselines.rds`, `ground_truth.rds` and `efficiency.rds` cached |

### Phase 6: Robustness

| Task | Work | Check |
|-|--------|------|
| 6.1 | `apply_draw()`, `shrink_associational()`, `widen_weak_evidence()` | Only the targeted rows change; register still validates |
| 6.2 | `frontier_under_draws()`, `regret_table()`, `tornado_swings()` | Tables produced |
| 6.3 | `robustness_verdict()` | Returns stable, conditional or fragile, with the shares behind it |
| 6.4 | `run_identity_case()` | Comparison table |
| 6.5 | Production run | `robustness.rds` cached; runtime logged |

### Phase 7: Figures and report wiring

Use `ggplot2` with `theme_seeking_eureka()`: navy `#1B2A47`, amber `#E09F1F`, white background, 11-point base font. Port `plot_response_curves()` to ggplot and keep the base-R version as `plot_response_curves_base()`.

| Label (existing unless marked new) | Function |
|---|---|
| `fig-exec-frontier`, `fig-v3-frontier` | `plot_board_frontier(res, appetite, band)`, with the appetite line and knee marked |
| `fig-v3-mix` | `plot_allocation_mix()` |
| `fig-v2-pareto` | `plot_pareto()`, with the comparison methods overlaid |
| `tbl-v1-best` | `allocation_table()` |
| `fig-surrogate-steps` | `plot_surrogate_steps()` (a one-lever teaching example) |
| `fig-convergence`, `tbl-ground-truth` | `plot_convergence()`, `ground_truth_comparison()` |
| `fig-robust-band`, `fig-tornado` | `plot_robustness_band()`, `plot_tornado()` |
| `fig-baseline-lec` | `plot_lec()` (log scale; zero spend against the recommendation) |
| new `tbl-lever-matrix`, `tbl-verification`, `tbl-identity` | Section 4, Appendix A.2, Section 8 |

Replace each `eval: false` placeholder with a `has_result()`-guarded chunk, keeping its label. Replace every "[TBD]" and To do list with values drawn from the cache. The executive summary carries the headline, the recommended allocation, the verdict sentence and the existing evidence-gap box, all on one page. Change "1-in-20-year loss" wording to "average loss in the worst 1-in-20 years (TVaR95)".

### Phase 8: Brief and quality checks

Fill `brief.qmd` with one frontier figure, one allocation table, one robustness sentence and three board decisions, in two pages at most. Check the rendered HTML and PDF for clipped text, overlapping elements and poor contrast. Finish with a clean run: `rm -rf cache _freeze _output && Rscript scripts/run_all.R && quarto render`. Update `README.md` with run steps, measured runtime and the freeze note.

### Orchestration

`scripts/run_all.R` runs, in order: calibration, verification, V1, V2, V3, finalists, comparison methods, ground truth, efficiency, robustness and the identity case. It skips cached results unless they are stale or `--force` is given. `--quick` applies `cfg$quick` and writes to `cache/quick/`. The estimated production total is about 12,000 evaluations, roughly two hours; log the measured figure.

---

## 4. Quality and handoff

### Tests

Run `Rscript tests/testthat.R` at the end of every phase.

| File | Covers |
|---|---|
| `test-assumptions.R` | Register loads and validates; `param()` rejects unknown IDs; draws stay within ranges |
| `test-cache.R` | Saving, loading and stale detection |
| `test-loss-model.R` | Severity continuity at the splice, monotonicity and cap; lognormal option; count monotonicity under CRN; frequency mean including the ransomware adjustment |
| `test-response.R` | Curve properties; combination with and without overlaps; effect map; multipliers bounded and never rising with spend |
| `test-simulator.R` | Zero spend matches the baseline; each scenario affected only by its own levers; output structure; runtime |
| `test-search-space.R` | Repair sums to 1, respects the cap and gives the same result for the same input; V3 scaling |
| `test-optimize.R` | Quick V1 and V2 runs return the documented structure (`skip_if_not_installed`) |
| `test-robustness.R` | Draw application; shrink and widen change only their target rows; verdict thresholds |
| `test-figures.R` | Each figure function returns a ggplot on quick-run data |

### Definition of done

1. All tests pass.
2. A clean `scripts/run_all.R` run completes, and the report and brief render without warnings.
3. No "[TBD]", To do list or `not yet implemented` remains in `R/`, `sections/` or `brief.qmd`.
4. Every number in the report comes from the register, the config or a cached result.
5. The Option D changes and the $10M TVaR95 appetite are in the register with rationale, and recorded in `DEV_LOG.md`.
6. The executive summary states the recommended allocation, the frontier knee and the robustness verdict.
7. The report explains both the identity sensitivity case and the phishing-training exclusion.
8. `renv.lock` is current. Nothing has been committed or pushed.

### Stop points

| ID | Trigger | Default action if the owner delegates |
|---|---|---|
| S1 | Phase 1.4: zero-spend TVaR95 is not above the $10M appetite | Set the appetite at 65 percent of the zero-spend TVaR95 and log it |
| S2 | Phase 5.3: Bayesian optimization does not beat random search | Raise the initial design to 32 points, switch to CB and rerun once |
| S3 | Phase 6.3: the verdict is fragile | Report fragility as a main finding; never tune inputs to change the verdict |
| S4 | Phase 7: brand colors | Keep the current navy and amber |

### Pitfalls

1. Freeze ignores included files. Delete `_freeze/` after editing sections or R code.
2. CRN breaks if severities are re-drawn for each allocation. Always index the pre-drawn pool.
3. Gaussian process fits fail on constant or duplicate outputs. Keep `nugget.estim = TRUE` and scale objectives to millions.
4. ParEGO needs a single surrogate learner; SMS-EGO needs one learner per objective.
5. Tail shapes near 0.8 make TVaR noisy. Watch `se_tvar` and log any draw above the threshold.
6. Parse `applies_to` with `trimws(strsplit(x, ";")[[1]])` and expand `all`.
7. Route every lever list through `active_levers(cfg)` so ID and TRAIN cannot leak into the main search.
8. Under Option D, ALE (about $0.8M) is still below the $3M budget. Total cost of risk will favor less spending, so the case for spending rests on the tail. State this plainly in report Sections 6 and 9; do not change inputs to hide it.

### Function index

| File | Functions (new or completed) |
|---|---|
| `R/01_assumptions.R` | `apply_draw`, `active_levers` |
| `R/02_loss_model.R` | `severity_quantile`, `draw_severity`, `make_crn`, `draw_counts`, `simulate_scenario` |
| `R/03_response_curves.R` | `effect_map`, `combine_to_multiplier`, `allocation_to_multipliers`, `lever_scenario_matrix` |
| `R/04_simulator.R` | `simulate_allocation`, `verify_simulator`, `batch_se` |
| `R/05_optimize.R` | `weights_to_allocation`, `build_search_space`, `make_objective`, `run_bo_single`, `run_bo_multi`, `confirm_finalists`, `frontier_points` |
| `R/06_baselines.R` | `baseline_equal_split`, `baseline_insurer_checklist`, `baseline_random_search`, `baseline_space_filling`, `ground_truth_frontier`, `regret_curve`, `hypervolume_curve`, `runs_to_within` |
| `R/07_robustness.R` | `frontier_under_draws`, `regret_table`, `shrink_associational`, `widen_weak_evidence`, `tornado_swings`, `robustness_verdict`, `run_identity_case` |
| `R/08_figures.R` | `theme_seeking_eureka`, `plot_response_curves`, `plot_response_curves_base`, `plot_board_frontier`, `plot_allocation_mix`, `plot_pareto`, `allocation_table`, `plot_surrogate_steps`, `plot_convergence`, `ground_truth_comparison`, `plot_robustness_band`, `plot_tornado`, `plot_lec` |
| `R/09_cache.R` | `cache_path`, `save_result`, `load_result`, `has_result`, `result_is_stale` |

References: `mlr3mbo` 1.3.0 ([CRAN](https://cran.r-project.org/package=mlr3mbo)). Calibration sources for each register row are in the skeleton's `references.bib` and report Appendix A.
