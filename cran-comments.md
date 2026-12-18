## Resubmission

This is a resubmission. The version moves from 2.3.0 to 2.6.1 because
three releases (2.4.0, 2.5.0 and 2.6.0) were made on GitHub in between;
NEWS.md lists their changes. 2.6.1 contains the fixes below.

In response to the review of 17 December 2026:

* The global environment is no longer modified. `fp_draws_data()`
  (R/fp_draws_data.R) used to save and restore `.Random.seed` in
  `.GlobalEnv`; it now uses `withr::local_seed()`.
* src/install.libs.R: the block inherited from the 'instantiate' template
  that copied `inst/stan/` into the package source directory was removed
  (crywolf never used it). The rest of the script writes only inside
  `R_PACKAGE_DIR`, the directory the package is being installed into: it
  copies the Stan program to `R_PACKAGE_DIR/bin/stan` and, when CmdStan is
  available, compiles it there, as 'instantiate' requires. crywolf
  itself writes nothing to the user's home filespace or to `getwd()`;
  when CmdStan is installed, compiling may update CmdStan's own build
  cache in the CmdStan installation directory. Without CmdStan (as on
  CRAN) the program is only copied and nothing is compiled.
* No function writes to the user's filespace by default. Examples,
  vignettes and tests write only to `tempdir()`. The only other location
  is the cache used when a binary package has to compile the model on
  first use, `tools::R_user_dir("crywolf", "cache")`, as the CRAN policy
  allows; under `R CMD check` this cache is in `tempdir()`.

The changes made in response to the review of 19 November 2026 (no
`\dontrun{}`, examples gated on CmdStan, at most two cores in examples and
vignettes) are kept.

crywolf fits Bayesian false-positive occupancy models written in Stan. The
model is compiled through 'instantiate' when the package is installed from
source and CmdStan is available; without CmdStan (as on CRAN) the package
installs, the Stan program is copied, and the functions that fit models
stop with a message on how to install CmdStan. 'cmdstanr' is in Suggests
and is available from the repository in `Additional_repositories`
(https://stan-dev.r-universe.dev), as for other packages built on
'instantiate'. 'sheepdog' (Suggests) is now on CRAN.

Tests that need CmdStan are skipped, and vignettes evaluate model fits only when CmdStan is found (the
long ones show precomputed results). Under `R CMD check` a fit uses at
most two cores.

## Test environments

* GitHub Actions: macOS, Ubuntu and Windows (R release), without CmdStan
  and without 'cmdstanr', with `--as-cran`; macOS and Ubuntu with CmdStan.
* Local: macOS (R 4.6.2), with CmdStan 2.40, `--as-cran`.

## R CMD check results

0 errors | 0 warnings | 1 note

* New submission; 'cmdstanr' in Suggests is not on CRAN (available from
  the repository in `Additional_repositories`).

The local check with CmdStan installed also gives a WARNING about
non-portable `-Wno-*` compilation flags. They come from CmdStan's makefile
when the Stan model is compiled at installation; without CmdStan, as on
CRAN, nothing is compiled and the warning does not occur.
