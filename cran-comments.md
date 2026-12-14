## Resubmission

This is a resubmission of TriCopula, now version 0.17.7. The first
submission (0.17.5, 21 November 2026) was reviewed by Leonore Hochhauser on
14 December 2026, who asked:

> Please add \value to .Rd files regarding exported methods and explain the
> functions results in the documentation. (...) Missing Rd-tags:
> tricopula-methods.Rd: \value

Changes made:

* `tricopula-methods.Rd` now has a `\value` section that describes, for
  each method, the class and structure of the result and what it means:
  `logLik()` (an object of class `logLik` with attributes `df` and `nobs`),
  `nobs()`, `vcov()` (the covariance matrix of the coefficients),
  `confint()` (a two-column matrix of interval limits), `summary()` (an
  object of class `summary.tricopula` and its components), and the two
  `print()` methods (no return value, called for printing; `x` is returned
  invisibly).
* We audited every exported function and S3 method. The `print()` methods
  for objects of class `tc_bootstrap`, `tc_cens_check` and
  `tc_diagnostics` are now documented in the Rd files of their
  constructors, whose `\value` states that they are called for the side
  effect of printing and return `x` invisibly. The `\value` sections of
  `tc_diagnostics()`, `tc_tau()`/`tc_taildep()`, `tc_jointprob()`,
  `tc_loglik()`/`tc_gradient()` and `tc_dependence()` were expanded to give
  the class, the components and their meaning. All Rd files with a
  `\usage` section now have a `\value` section; the package overview page
  (`TriCopula-package.Rd`) has no usage.
* Version 0.17.7 also contains the changes of 0.17.6, which was not
  submitted: the package help page, README and vignette list the
  maintainer's related publications (with DOIs), and two slow tests skip
  when mvtnorm is not installed. There is no change to the package code.

## Test environments

* Local: Windows 11 x64 (build 26300), R 4.6.2 (2026-10-29 ucrt),
  `R CMD check --as-cran` on the tarball built by `R CMD build`.
* win-builder, R-devel (2026-12-12 r91071 ucrt): 1 NOTE (new submission;
  possibly misspelled words, see below).
* GitHub Actions (`R CMD check --as-cran --no-manual`, complete test suite
  with `NOT_CRAN = "true"`), run 10 of
  <https://github.com/brassbe1982/TriCopula/actions>:
  - Ubuntu, R-devel, R 4.6.2 and R 4.5.3: OK
  - Windows Server, R-devel, R 4.6.2 and R 4.5.3: OK
  - macOS (arm64), R 4.5.3: OK
  - macOS, R 4.6.2 and R-devel: not run; GitHub had no macOS runner
    available for these jobs.

## R CMD check results

0 errors | 0 warnings | 1 note

* `checking CRAN incoming feasibility ... NOTE`
  `Maintainer: 'Ibrahim Niankara <Ibrahim.niankara@aau.ac.ae>'`
  `New submission`

  This is a first submission (the package is not yet on CRAN).

Words in DESCRIPTION that a spell checker may flag are proper names
(Aas, Czado, Frigessi, Bakken, Marra, Radice, Clayton, Gumbel, Frank, Joe,
Pareto, Dagum, Singh, Maddala) or terms of the field (trivariate, copula,
C-vine).

## Timing

The complete check took 2.4 minutes locally. The 47 slowest tests call
`testthat::skip_on_cran()`; with `NOT_CRAN = "true"` all 107 tests pass
(1781 expectations, 15 minutes). In CRAN mode, and in CRAN mode with only
the hard dependencies installed, there are no failures or errors.

## Other

* No compiled code. Imports only base and recommended packages and
  numDeriv; all packages in Suggests are used conditionally
  (`requireNamespace()` in the code, `skip_if_not_installed()` in the tests,
  and the vignette is evaluated only if plm is available).
* Examples, tests and the vignette use one core; parallel computation
  happens only on a cluster supplied by the user (`tc_bootstrap(cl = )`).
* Nothing is written outside `tempdir()`, and the vignette restores the
  options it sets.
* Source and issue tracker: <https://github.com/brassbe1982/TriCopula>
  (`URL` and `BugReports` in DESCRIPTION).
