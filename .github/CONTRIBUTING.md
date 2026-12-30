# Contributing to crywolf

Thank you for considering a contribution. crywolf fits Bayesian
false-positive occupancy models, so changes to the model or its defaults
are reviewed for their statistical consequences as well as for their code.

## Reporting a problem

Open an issue at <https://github.com/diogoprov/crywolf/issues>. A useful
report has:

* a minimal reproducible example, ideally with simulated data from
  `simulate_fp()` (the [reprex](https://reprex.tidyverse.org) package helps);
* the output of `sessionInfo()` and of `cmdstanr::cmdstan_version()`;
* for a fit that behaves oddly, the sampler diagnostics printed by
  `print(fit)` and the call that produced it.

Questions about how to use the models for a given design are welcome as
issues too.

Please do not report a security problem in an issue: see the
[security policy](https://github.com/diogoprov/crywolf/blob/main/.github/SECURITY.md).

## Proposing a change

1. Open an issue first for anything beyond a typo or a small bug fix, so
   that we can agree on the approach before you write code. The
   [architecture page](https://github.com/diogoprov/crywolf/blob/main/ARCHITECTURE.md)
   shows where things are.
2. Fork the repository and create a branch from `main`.
3. Follow the [tidyverse style guide](https://style.tidyverse.org), with the
   native pipe `|>` and roxygen2 documentation with Markdown. Internal functions get a short
   roxygen comment with `@noRd`.
4. Add tests with testthat for every change in behaviour. Tests that fit a
   model need CmdStan and are skipped on CRAN; the slow statistical tests
   run only with `CRYWOLF_EXTENDED_TESTS=true` (see `tests/README.md`).
5. Run `devtools::document()`, `devtools::test()` and `devtools::check()`
   before opening the pull request, and add a bullet to the development
   section of `NEWS.md`.
6. Run `lintr::lint_package()` after `devtools::load_all()`. It should report
   nothing: a check on every pull request fails otherwise. The rules are in
   `.lintr`. Mark a false positive with `# nolint: <linter_name>.` and say why.

## Changes to the Stan programs

The Stan programs live in `src/stan/`. A change to a likelihood or a prior
should come with a test that recovers known parameters from simulated data
and, when it changes results, a note in `NEWS.md`. The interface promises in
`help("crywolf-api")` apply: stable arguments, classes and result names
change only in a major version.

## Code of conduct

This project has a
[code of conduct](https://github.com/diogoprov/crywolf/blob/main/.github/CODE_OF_CONDUCT.md).
By taking part, you agree to follow it.
