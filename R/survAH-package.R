# The @author block below is written by hand so that the authors appear in
# the order of Authors@R in DESCRIPTION. Update it when Authors@R changes.
#' @title Survival Data Analysis using Average Hazard
#' @description The survAH package performs one-sample estimation, two-sample comparisons (with or without stratification), and regression analysis based on the average hazard with survival weight (AHSW), also called the general censoring-free incidence rate (CFIR), proposed by Uno and Horiguchi (2023) <doi:10.1002/sim.9651>. The stratified analysis is described in Qian et al. (2025) <doi:10.1002/sim.70056>, and the regression models in Uno et al. (2024) <doi:10.1093/biomtc/ujae037>.
#' @references 
#' Uno H and Horiguchi M. Ratio and difference of average hazard with survival weight: new measures to quantify survival benefit of new therapy. Statistics in Medicine. 2023; 42(7):936-952. <doi:10.1002/sim.9651>
#'
#' Uno H, Tian L, Horiguchi M, Hattori S, Kehl KL. Regression models for average hazard. Biometrics. 2024; 80(2):ujae037. <doi:10.1093/biomtc/ujae037>
#'
#' Horiguchi M, Tian L, Kehl KL, Uno H. Assessing delayed treatment benefits of immunotherapy using long-term average hazard: a novel test/estimation approach. Lifetime Data Anal. 2025; 31(4):784-809. <doi:10.1007/s10985-025-09671-0>
#'
#' Qian Z, Tian L, Horiguchi M, Uno H. A novel stratified analysis method for testing and estimating overall treatment effects on time-to-event outcomes using average hazard with survival weight. Stat Med. 2025; 44(7):e70056. <doi:10.1002/sim.70056>
#' @seealso
#' survival survRM2 surv2sampleComp
#' @author
#' \strong{Maintainer}: Miki Horiguchi \email{horiguchimiki@gmail.com} (\href{https://orcid.org/0000-0002-9800-1954}{ORCID})
#'
#' Authors:
#' \itemize{
#'   \item Hajime Uno (\href{https://orcid.org/0000-0003-0622-8471}{ORCID})
#'   \item Miki Horiguchi \email{horiguchimiki@gmail.com} (\href{https://orcid.org/0000-0002-9800-1954}{ORCID})
#'   \item Zihan Qian (\href{https://orcid.org/0009-0006-1050-1847}{ORCID})
#' }
#' @importFrom stats pnorm qnorm as.formula model.frame model.matrix model.response
#' @importFrom utils data
#' @importFrom survival survfit coxph
"_PACKAGE"