# Spending to the Frontier: project spec

Medium tier: five sidebar pages plus `license.qmd`. Seven control levers (identity and MFA promoted after the review). Built from `DEVELOPMENT_PLAN.md` (v2.0), then revised after an external review (1 December 2026). `DEV_LOG.md` records every change in detail.

## Pages

| File | Sidebar | Contents |
|---|---|---|
| `index.qmd` | Overview | Introduction and headline results; what did not go as expected; board frontier with uncertainty band; recommended split as a near-optimal range; robustness verdict; risk-adjusted cost; decisions for the board; evidence gaps |
| `model.qmd` | Model | Assumptions register and grades; frequency basis and under-reporting; loss model (counts, mean-excess-matched spliced tail, common random numbers, common shock, analytic expected loss); calibration; loss-exceedance curve; response curves and symmetric overlaps; lever matrix; simulator checks |
| `optimization.qmd` | Optimization | How Bayesian optimization works; V1 recommendation (range and finalists pooled across methods); V2 (degenerate); V3 frontier, knee and allocation mix; comparison with greedy, exact and grid methods; ground truth and convergence; hypervolume; when Bayesian optimization pays off; controls against insurance |
| `robustness.qmd` | Robustness | 200 parameter draws: probability of meeting the appetite by budget, regret with Wilson intervals, verdict rule; stress tests (evidence, common shock, tail, budgets); level and decision sensitivity; value of information; identity and MFA case and what-if analysis; phishing-training exclusion |
| `reproducibility.qmd` | Reproducibility | Standard template: quick start, environment, pipeline and runtimes, data checksums, parameters and seeds, tests, caching, known limitations, licenses, session information |
| `license.qmd` | (footer only) | `{{< include LICENSE >}}` |

Repository: <https://github.com/seeking-eureka/bayesian-optimization-cyber-budget>

## Inputs

- `data/assumptions_register.csv`: every model input (single source of truth; no `params.yaml`).
- `config/study.yml`: simulation, optimizer, production, robustness and what-if settings.
- `references.bib`: citations for the register.

## Production settings (after the review)

| Block | Setting |
|---|---|
| Simulation | 1,000,000 years per evaluation; common random numbers with one stream per scenario |
| V1 | TVaR95 objective; EI 5 seeds, CB 3, random-forest surrogate 1, plus one total-cost-of-risk run; up to 120 evaluations, early stop after 20 runs without improvement beyond the 24-point design |
| V2 and V3 | ParEGO 5 seeds and SMS-EGO 5 seeds each, 120 evaluations |
| Benchmarks | Random search and space filling 5 seeds × 120; greedy ($100K steps); exact expected-loss optimum (SLSQP, 20 starts); full seven-lever grid in $200K steps (33,390 points); three-lever grid with 10 seeds × 40 per method |
| Frontier | Fixed-budget TVaR95 minimization at 21 budgets from $0 to $5M, unioned with V3 and V1 points |
| Robustness | 200 draws and 100 widened draws, each with its own optimum; decision sensitivity on the top 15 inputs; identity compared with the best split without it, plus a what-if scan |

## Deviations from the plan

1. No skeleton existed; pages were written from scratch to the layout above.
2. No board brief (`brief.qmd`, Typst), at the owner's request.
3. The review reversed Option D (ransomware under-reporting factor set to 1), moved V1 onto TVaR95, and replaced the plan's density-matched splice and one-sided overlaps.
4. The recommendation comes from finalists pooled across all fixed-budget methods, not from V1 alone.
5. The insurer-checklist baseline was dropped; greedy, exact and full-grid benchmarks were added.
6. Identity and MFA was promoted from candidate to active under the review's rule, and the full grid uses $200K steps because a 5% grid with seven levers is too large.

## Open decisions

None. Identity and MFA was promoted into the main search on 2 December 2026, and the results come from one clean end-to-end rebuild with the final code.
