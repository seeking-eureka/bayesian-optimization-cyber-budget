# Spending to the Frontier: project spec

Medium tier: five sidebar pages plus `license.qmd`. Built from `DEVELOPMENT_PLAN.md` (v2.0), with the changes listed under "Deviations from the plan".

## Pages

| File | Sidebar | Contents |
|---|---|---|
| `index.qmd` | Overview | Introduction (motivation, approach, headline results); executive summary with recommended allocation, frontier knee, robustness verdict and evidence-gap box; board frontier (`fig-exec-frontier`); ALE-below-budget caveat |
| `model.qmd` | Model | Assumptions register and grade summary; loss model (counts, spliced severity, CRN); calibration (zero-spend ALE, TVaR95); controls and response curves; `tbl-lever-matrix`; simulator verification (`tbl-verification`); baseline loss-exceedance curve (`fig-baseline-lec`) |
| `optimization.qmd` | Optimization | How BO works (`fig-surrogate-steps`); V1 (`tbl-v1-best`, finalists); V2 (`fig-v2-pareto`); V3 (`fig-v3-frontier`, `fig-v3-mix`); comparison methods; ground truth and efficiency (`fig-convergence`, `tbl-ground-truth`) |
| `robustness.qmd` | Robustness | Parameter draws and regret (`fig-robust-band`), verdict; shrink, widen, budgets, tail model; tornado (`fig-tornado`); identity case (`tbl-identity`); phishing-training exclusion |
| `reproducibility.qmd` | Reproducibility | Standard template: quick start, environment, pipeline, data checksums, parameters and seeds, tests, caching, known limitations (incl. model limitations), licenses, session information |
| `license.qmd` | (footer only) | `{{< include LICENSE >}}` |

Repository: <https://github.com/seeking-eureka/bayesian-optimization-cyber-budget>

## Inputs

- `data/assumptions_register.csv`: every model input (single source of truth; no `params.yaml`).
- `config/study.yml`: simulation, optimizer, production-run and robustness settings.
- `references.bib`: citations for the register.

## Evaluation budget (about 8,500 simulator runs)

| Block | Runs |
|---|---|
| V1: EI 5 seeds, CB 3 seeds, random-forest surrogate 1 seed, 120 evaluations each | 1,080 |
| V2 and V3: ParEGO 3 seeds, SMS-EGO 2 seeds each | 1,200 |
| Finalists: top 5 × 10 CRN seeds | 50 |
| Random search and space filling: 5 seeds × 120 each | 1,200 |
| Ground-truth grid (HARD, EDR, RES; step 0.01; 40% cap) | 231 |
| Reduced problem: BO, random, space filling, 10 seeds × 40 | 1,200 |
| Robustness draws: 25 × (60-evaluation V1 + candidates) | about 1,700 |
| Widened-range draws: 15 × (60 + candidates) | about 1,000 |
| Shrink, budgets $1.5M and $5M, lognormal tail, tornado, identity | about 800 |

## Deviations from the plan

1. No skeleton existed; pages are written from scratch to the layout above. Plan references to report sections map to these pages.
2. No board brief (`brief.qmd`, Typst) at the owner's request.
3. Production seeds and robustness draws reduced (table above) to keep the total near 8,500 runs.
4. Robustness regret compares fixed-budget candidates (V1 recommendation, equal split, insurer checklist, random-search best, space-filling best) with the best fixed-budget result in each draw. The V3 budget points are judged on TVaR95 against the appetite in each draw, because total cost of risk across different budgets always favors spending less (plan pitfall 8).

## Open decisions

None outstanding. Stop points S1 to S4 use the plan's default actions and are logged in `DEV_LOG.md`.
