# Spending to the Frontier

A test of Bayesian optimization on a cyber control budget for a synthetic financial services firm. A Monte Carlo loss simulator scores any split of the budget across six control levers. `mlr3mbo` searches the splits: a fixed-budget split minimizing TVaR95 (V1), an average-against-worst-year trade-off (V2) and a spend-against-worst-year board frontier (V3). Greedy allocation, an exact expected-loss optimizer, a full six-lever grid and robustness tests check the answer. The analysis was revised after an external review (see `DEV_LOG.md`).

Main finding: on this problem Bayesian optimization is not needed. One simulation takes a fraction of a second, so greedy, exact and grid methods match or beat it, and how much to spend matters far more than how to split it. The Overview page lists what did not go as expected.

Site pages: Overview, Model, Optimization, Robustness, Reproducibility.

## Run

The production results are committed in `cache/`, so the site renders from a fresh clone:

```bash
Rscript -e 'renv::restore()'      # once
rm -rf _freeze && quarto render   # site in docs/, from the cached results
```

To recompute:

- `Rscript scripts/run_all.R --force` rebuilds every cached result (about 11.5 hours; see below).
- `Rscript scripts/run_all.R --quick` runs small versions of every step (a few minutes to 20 minutes) into `cache/quick/`, which is not in git; render against it with `SF_CACHE_DIR=cache/quick quarto render`.
- `Rscript scripts/run_phase.R v1 finalists` rebuilds named steps (steps: calibration, verification, surrogate_demo, v1, v2, v3, baselines, ground_truth, ground_truth6, frontier, finalists, region, efficiency, robustness, sensitivity, identity, identity_whatif, transfer).
- `Rscript scripts/patch_robustness.R` re-scores a changed recommendation in the stored robustness draws without rerunning them (the result equals a full robustness rerun).
- `Rscript scripts/calibration_report.R` prints the zero-spend calibration.
- `Rscript tests/testthat.R` runs the tests (the figure tests need the quick cache).

**Measured runtime:** about 11.5 hours (687.6 minutes) for the clean production run on a 12-core machine with 8 workers, mostly the robustness step (300 parameter draws, each with its own optimum on 1,000,000 simulated years). Per-step times are in `DEV_LOG.md` and on the Reproducibility page. Reduce `robustness: n_effect_draws`, `n_widen_draws` or `simulation: n_years` in `config/study.yml` for a faster, less precise run.

**Freeze note:** Quarto's freeze does not notice changes to `R/` code or to `cache/`. After rerunning the pipeline or editing code, run `rm -rf _freeze && quarto render`.

## Inputs

- `data/assumptions_register.csv`: every model input, with range, evidence grade, sources and frequency basis.
- `config/study.yml`: simulation, optimizer, production, robustness and what-if settings.
- `references.bib`: sources for the register.

## Records

- `DEVELOPMENT_PLAN.md`: the original build plan.
- `project_spec.md`: page layout and deviations from the plan.
- `DEV_LOG.md`: every decision, deviation, bug and measured runtime, including the review fixes.

## License

MIT; see `LICENSE`.
