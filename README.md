# Spending to the Frontier

Bayesian optimization of a cyber control budget for a synthetic financial services firm. A Monte Carlo loss simulator scores any allocation of the budget across six control levers. `mlr3mbo` searches the allocations: a fixed-budget split (V1), an average-against-worst-year trade-off (V2) and a spend-against-worst-year board frontier (V3). Comparison methods, a ground-truth grid and robustness tests check the answer.

Site pages: Overview, Model, Optimization, Robustness, Reproducibility.

## Run

```bash
Rscript -e 'renv::restore()'      # once
Rscript scripts/run_all.R         # production results in cache/ (see runtime below)
rm -rf _freeze && quarto render   # site in docs/
```

- `Rscript scripts/run_all.R --quick` runs small versions of every step (about a minute) into `cache/quick/`; render against it with `SF_CACHE_DIR=cache/quick quarto render`.
- `Rscript scripts/run_all.R --force` rebuilds every cached result.
- `Rscript scripts/run_phase.R v1 finalists` rebuilds named steps.
- `Rscript scripts/calibration_report.R` prints the zero-spend calibration.
- `Rscript tests/testthat.R` runs the tests (the figure tests need the quick cache).

**Measured runtime:** about 33 minutes for a clean production run on 12 cores (8 workers); per-step times are in `DEV_LOG.md` and on the Reproducibility page.

**Freeze note:** Quarto's freeze does not notice changes to `R/` code or to `cache/`. After rerunning the pipeline or editing code, run `rm -rf _freeze && quarto render`.

## Inputs

- `data/assumptions_register.csv`: every model input, with range, evidence grade and sources.
- `config/study.yml`: simulation, optimizer, production and robustness settings.
- `references.bib`: sources for the register.

## License

MIT; see `LICENSE`.
