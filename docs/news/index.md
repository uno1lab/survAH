# Changelog

## survAH version 1.3.1 (2026-12-29)

#### Bug fixes

- *ah2()* with *strata*: corrected the standard errors of the proposed
  stratified analysis (the adjusted average hazard of each arm, and the
  ratio and difference of the adjusted average hazards). The variance
  formula used so far holds only when the average hazard is the same in
  all strata. Point estimates are unchanged; standard errors, confidence
  intervals and p-values of the proposed stratified analysis change. The
  unstratified analysis, the conventional stratified analysis, *ah1()*
  and *ahreg()* are not affected.

#### Changes

- Updated the results of the stratified analysis quoted in the vignette.

------------------------------------------------------------------------

## survAH version 1.3.0 (2026-12-24)

#### Bug fixes

- *ahreg()*: corrected the standard errors for all censoring options
  (Kaplan-Meier, *cens_strata*, *cens_covs*). The terms that account for
  the estimation of the censoring distribution were calculated
  incorrectly. Point estimates are unchanged; standard errors,
  confidence intervals and p-values change. *ah1()* and *ah2()* are not
  affected.

#### Changes

- *ahreg()* returns the i.i.d. contributions of the estimating function
  as *variance_information\$Ui*.

- Made minor updates to the vignette.

------------------------------------------------------------------------

## survAH version 1.2.1 (2026-11-21)

CRAN release: 2026-11-22

#### Changes

- *ah1()* now sets *need_stop = TRUE*, and *ah2()* stops, whenever no
  subject remains at risk at *tau* in a group or stratum, whether the
  last observation is an event or a censoring.
- The error messages from *ah2()* name the arm and the stratum, state
  the reason, and report the largest observed time.
- *ahreg()* now defines how an observation recorded exactly at *tau* is
  handled. The method assumes continuous time, so that no event or
  censoring coincides with *tau*; such ties do occur, however, when
  times are recorded in days or months. An event exactly at *tau* is now
  counted as an event in \[0, tau\], following the convention that
  events precede censorings at tied times, with person-time *tau* and
  weight 1/G(tau); a censoring exactly at *tau* is event-free through
  *tau* with the same weight. This is the convention used by *ah1()* and
  *ah2()*, and it applies to all three censoring-adjustment approaches.
  Previously the three approaches did not handle this case consistently.
- *ahreg()* gains *maxiter* and *tol* arguments, reports
  non-convergence, uses a finite starting value for the identity link
  when no events occur before *tau*, and checks that *tau* does not
  exceed the largest observed time (overall and within censoring
  strata), that the risk set at *tau* is not too small, that the
  censoring weights are finite, and that the covariates are not
  collinear. It returns the new attributes *ipcw_max* and *n_risk_tau*,
  and the element *itration* of *convergence_information* is renamed
  *iterations* (the old name is kept for one release).
- Fixed the YAML header of the vignette, which caused an error in
  re-building the vignette on CRAN.
- Made minor updates to the vignette.
- The package documentation now uses `"_PACKAGE"`, so that
  [`?survAH`](https://www.uno1lab.com/survAH/reference/survAH-package.md)
  opens the package help page.

------------------------------------------------------------------------

## survAH version 1.2.0 (2025-12-01)

CRAN release: 2025-12-04

#### New features

- The *ahreg()* function has been introduced to enable regression
  analysis for the average hazard.
- *print.ahreg()* method has been added to provide formatted output from
  *ahreg()*.

------------------------------------------------------------------------

## survAH version 1.1.2 (2025-06-15)

#### Changes

- The *ah1()* and *ah2()* functions check the input data to make sure
  time does not involve 0 or negative numbers.
- An example for stratified analysis is added for *ah2()*.
- *print.ah2()* is updated to produce a nicer output.

------------------------------------------------------------------------

## survAH version 1.1.1 (2025-04-30)

#### Changes

- The *ah1()* function now provides the variance for RMST and cumulative
  incidence probability as well as average hazard.

------------------------------------------------------------------------

## survAH version 1.1.0 (2025-04-04)

#### New features

- Added the *eta* argument to *ah2()* to allow calculation of the
  average hazard within a specified time window \[eta, tau\].
- Added the *strata* argument to *ah2()* to enable stratified analysis.

#### Changes

- The *ah1()* function is now exported and available for estimating the
  average hazard in a single sample (previously a hidden function).

------------------------------------------------------------------------

## survAH version 1.0.0 (2023-01-16)

CRAN release: 2023-01-17

- Initial release.
