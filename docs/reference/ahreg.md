# Regression Analysis with Average Hazard

The `ahreg` function performs a regression analysis for the average
hazard (AH).

## Usage

``` r
ahreg(formula, tau, data, link="log", conf.int=0.95, 
             cens_strata=NULL, cens_covs=NULL, maxiter=20, tol=1e-15)
```

## Arguments

- formula:

  A formula object, with the response on the left of a ~ operator, and
  the terms on the right. The response must be a survival object of the
  form `Surv(time, status)` as returned by the `Surv` function.

- tau:

  A scalar value to specify a time point for calculating the average
  hazard.

- data:

  A data.frame in which to interpret the variables named in the formula.

- link:

  A link function to be used, either "log" (default) or "identity".

- conf.int:

  A confidence coefficient for calculating confidence intervals. The
  default is `conf.int=0.95`.

- cens_strata:

  A variable name for specifying group-specific censoring. Only one of
  `cens_strata` or `cens_cov` can be specified. The default is `NULL`.

- cens_covs:

  A set of variable names used for modeling censoring time distribution.
  Only one of `cens_strata` or `cens_covs` can be specified. The default
  is `NULL`.

- maxiter:

  The maximum number of Newton-Raphson iterations. The default is `20`.

- tol:

  The convergence criterion for the Newton-Raphson iterations; the
  iterations stop when the squared norm of the update is at most `tol`.
  The default is `1e-15`.

## Value

an object of class ahreg.

- result:

  A table containing the coefficient estimates, standard errors,
  confidence intervals, z-values, and two-sided p-values for each
  predictor.

The object also carries attributes, including `beta` (the coefficient
estimates), `beta.var` (their variance-covariance matrix), `ipcw` (the
inverse probability of censoring weights), `ipcw_max` (the largest
weight), `n_risk_tau` (the number of subjects at risk at `tau`),
`convergence_information` (a list with `convergence`, 0 if converged and
9 otherwise, `iterations`, and the iteration history), and
`variance_information` (a list with the components of the sandwich
variance).

## Details

The function implements the average hazard regression of Uno et al.
(2024).

The data must have one record per subject with entry at time zero, right
censoring, and baseline covariates; delayed entry and multiple records
per subject are not supported.

Endpoint convention: an event recorded exactly at `tau` is counted as an
event in \[0, tau\], following the usual convention that events precede
censorings at tied times; it contributes person-time `tau` with weight
1/G(tau), where G is the estimated censoring survival function, the same
weight as an observation censored at `tau`, which is taken to have
survived beyond `tau` and contributes person-time `tau` only. This is
the convention used by
[`ah1`](https://www.uno1lab.com/survAH/reference/ah1.md) and
[`ah2`](https://www.uno1lab.com/survAH/reference/ah2.md). The sample
estimating equation in Uno et al. (2024) is written with I(X \< tau)
under the continuous-time assumption, where ties at `tau` have
probability zero; the population quantity, pr(T \<= tau \| Z), is the
same under either convention.

Censoring model: with `cens_covs`, the censoring time distribution is
modeled by a Cox model fitted with `coxph()` using Efron tie handling
(`ties = "efron"`). The Stata implementation `stahreg` uses
`stcox, efron` and the SAS implementation ahreg uses PROC PHREG,
ties=efron, for the same reason.

Standard errors: the variance estimator accounts for the estimation of
the censoring distribution. Its calculation was corrected in version
1.3.0, so the standard errors, confidence intervals and p-values differ
from those of earlier versions; the point estimates are unchanged.

Input checks: the function stops when `tau` exceeds the largest observed
time (overall or within a censoring stratum), when the estimated
censoring survival probability is zero for a subject whose weight is
needed, when the covariates are collinear, or when no event is observed
before `tau` under the log link. It warns when fewer than 10 subjects
are at risk at `tau` (overall or within a censoring stratum), when the
largest inverse probability of censoring weight exceeds 20, and when the
Newton-Raphson iterations do not converge.

## References

Uno H, Tian L, Horiguchi M, Hattori S, Kehl KL. Regression models for
average hazard. Biometrics. 2024; 80(2):ujae037.
\<doi:10.1093/biomtc/ujae037\>

## Author

Hajime Uno, Miki Horiguchi

## Examples

``` r
#================================================================================
# ahreg.sample.data: Sample data from the pbc data in the survival package
#================================================================================
D = ahreg.sample.data()


#-- Independent censoring
a1 = ahreg(Surv(time,status) ~ arm + edema + bili, tau=7, data=D)
print(a1)
#> Call: ahreg() 
#> 
#> [1] "Link: log"
#> Surv(time, status) ~ arm + edema + bili
#> <environment: 0x7c5563d888>
#> 
#>                Est      SE low_0.95 upp_0.95         Z      p
#> Intercept -3.41306 0.18831 -3.78213 -3.04399 -18.12500 0.0000
#> arm        0.29691 0.21693 -0.12827  0.72209   1.36868 0.1711
#> edema      1.38853 0.35624  0.69031  2.08675   3.89773 0.0001
#> bili       0.11498 0.01590  0.08381  0.14615   7.22933 0.0000

#-- Group specific censoring
a2 = ahreg(Surv(time,status) ~ arm + edema + bili, tau=7, data=D, cens_strata="arm")
print(a2)
#> Call: ahreg() 
#> 
#> [1] "Link: log"
#> Surv(time, status) ~ arm + edema + bili
#> <environment: 0x7c5563d888>
#> 
#>                Est      SE low_0.95 upp_0.95         Z       p
#> Intercept -3.40649 0.18564 -3.77034 -3.04263 -18.34955 0.00000
#> arm        0.27832 0.20648 -0.12638  0.68301   1.34792 0.17768
#> edema      1.39166 0.35745  0.69108  2.09224   3.89335 0.00010
#> bili       0.11507 0.01592  0.08386  0.14628   7.22620 0.00000

#-- Covariate dependent censoring via Cox 
a3 = ahreg(Surv(time,status) ~ arm + edema + bili, tau=7, data=D, cens_covs=c("arm","edema"))
print(a3)
#> Call: ahreg() 
#> 
#> [1] "Link: log"
#> Surv(time, status) ~ arm + edema + bili
#> <environment: 0x7c5563d888>
#> 
#>                Est      SE low_0.95 upp_0.95         Z       p
#> Intercept -3.40686 0.18359 -3.76670 -3.04702 -18.55652 0.00000
#> arm        0.29992 0.20664 -0.10509  0.70494   1.45140 0.14667
#> edema      1.46953 0.32564  0.83128  2.10778   4.51269 0.00001
#> bili       0.11277 0.01550  0.08238  0.14316   7.27343 0.00000

#-- Covariate dependent censoring via Cox (identity link)
a4 = ahreg(Surv(time,status) ~ arm + edema + bili, tau=7, data=D, cens_covs=c("arm","edema"), 
           link="identity")
print(a4)
#> Call: ahreg() 
#> 
#> [1] "Link: identity"
#> Surv(time, status) ~ arm + edema + bili
#> <environment: 0x7c5563d888>
#> 
#>                Est      SE low_0.95 upp_0.95        Z       p
#> Intercept -0.00139 0.01125 -0.02344  0.02066 -0.12351 0.90170
#> arm        0.00442 0.01445 -0.02389  0.03274  0.30618 0.75947
#> edema      0.23775 0.08115  0.07870  0.39680  2.92980 0.00339
#> bili       0.02609 0.00462  0.01704  0.03514  5.65167 0.00000

```
