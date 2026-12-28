#' Removing Allometric Effects of Body Size in Morphological Analysis
#'
#' @description
#' \if{html}{\figure{logo.png}{options: style='float: right; margin-left: 10px' alt='allomr logo' width='120'}}
#'
#' Scales body measurements that exhibit an allometric growth to a common value of \eqn{X} (\eqn{X_{0}}), using the technique of Lleonart et al. (2000) (default), the size adjustment of Thorpe (1975) and Thorpe (1976), or the removal of allometric variance (RAV) of Seifert (2008) based on linear allometry functions. Alternatively, residuals from the allometric regression can be computed (e.g. Reist 1985). The slope can be estimated by ordinary least squares (OLS), standardized major axis (SMA) or major axis (MA) regression (Warton et al. 2006); the method of Lleonart et al. (2000) with SMA is the scaled mass index of Peig & Green (2009). The procedure of Lleonart et al. (2000) is a theoretical generalization of the technique used by Thorpe.
#'
#' @param X Required. A numeric vector, containing the first set of body measurements (usually a measure of body size). Missing values are allowed; for methods based on logarithms all values must be positive.
#' @param Y Required. Either a numeric vector or an entire data set (data frame or numeric matrix with one column per measurement), containing the second set of body measurements, with one value or row per value of \code{X}. Missing values are allowed and excluded from the fit. These are the measurements from which allometric effects will be removed. This is achieved by calculating Y*, the normalized value of Y this subject would reach when X=X0.
#' @param X0 Optional. The value of X for which Y should be normalized. Default is the arithmetic mean of X. Thorpe (1975) adjusted to the mean of \eqn{log(X)}; use \code{X0 = exp(mean(log(X)))} to match this.
#' @param a Optional. The regression parameter a (for \code{method = "Seifert"} the intercept of the linear function, see Details). Derived from data if not specified or if Y is a data set. For \code{method = "Lleonart"} or \code{"Thorpe"} with \code{groups}, either a single value or one value per level of \code{groups} (in the order of \code{levels(factor(groups))}, or named by level).
#' @param b Optional. The regression parameter b (for \code{method = "Seifert"} the slope of the linear function, see Details). Derived from data if not specified or if Y is a data set.
#' @param method Optional. The normalization formula to use: \code{"Lleonart"} (default), \code{"Thorpe"}, \code{"Seifert"} or \code{"residuals"}. See Details.
#' @param groups Optional. A vector of the same length as \code{X} assigning each observation to a group (e.g. population, sex or locality). If given, the regression parameters are estimated taking the groups into account (see Details). Default \code{NULL}: a single regression over all observations.
#' @param fit Optional. The line-fitting method used to estimate the slope \eqn{b} (and \eqn{a}): \code{"OLS"} (ordinary least squares, default), \code{"SMA"} (standardized major axis) or \code{"MA"} (major axis). See Details. SMA and MA slopes are poorly defined when X and Y are weakly correlated (a warning is given). MA is not invariant to the units of measurement; with \code{method = "Seifert"}, where it is fitted on the original scale, the result depends on the units of X and Y.
#'
#' @details
#' Calculates \eqn{X_{0}} as the mean of \eqn{X} (if not specified). For \code{method = "Lleonart"} and \code{"Thorpe"}, the regression parameters \eqn{a} and \eqn{b} (if not specified) are estimated according to equation (A.5) in Lleonart et al. (2000), i.e. by ordinary least squares regression of \eqn{ln(Y)} on \eqn{ln(X)} (allometric model \eqn{Y = a X^{b}}). For \code{method = "Seifert"}, they are estimated by ordinary least squares regression of \eqn{Y} on \eqn{X} (linear model \eqn{Y = a + b X}). The normalized values \eqn{Y^*} are then calculated according to \code{method}:
#'
#' \describe{
#'   \item{\code{"Lleonart"}}{Equation (13) in Lleonart et al. (2000): \deqn{Y^*_{i} = Y_{i} \left(\frac{X_{0}}{X_{i}}\right)^{b}}{Y*_i = Y_i * (X0 / X_i)^b} \eqn{Y^*} is on the original scale of \eqn{Y}.}
#'   \item{\code{"Thorpe"}}{The size adjustment of Thorpe (1975, 1976): \deqn{log_{10}(Y^*_{i}) = log_{10}(Y_{i}) - b \left(log_{10}(X_{i}) - log_{10}(X_{0})\right)}{log10(Y*_i) = log10(Y_i) - b * (log10(X_i) - log10(X0))} \eqn{Y^*} is returned on the \eqn{log_{10}} scale, as in Thorpe (1975, 1976). For the same \eqn{X_{0}} and \eqn{b}, \code{10^Yx} equals the result of \code{method = "Lleonart"}.}
#'   \item{\code{"residuals"}}{Residuals of \eqn{ln(Y)} from the fitted allometric line (e.g. Reist 1985): \deqn{Y^*_{i} = ln(Y_{i}) - ln(a) - b \, ln(X_{i})}{Y*_i = ln(Y_i) - ln(a) - b * ln(X_i)} \eqn{X_{0}} is not used. With \code{groups}, the residuals are taken from the line with the common within-group slope \eqn{b} through the overall means of \eqn{ln(X)} and \eqn{ln(Y)}, so that differences between groups are retained (residuals from each group's own line would have mean zero in every group). These residuals equal the Thorpe values multiplied by \eqn{ln(10)} plus a constant, i.e. they carry the same information on a different scale and are centred on zero.}
#'   \item{\code{"Seifert"}}{The removal of allometric variance (RAV) of Seifert (2008), with a linear instead of a power function: \deqn{Y^*_{i} = Y_{i} \frac{a + b X_{0}}{a + b X_{i}}}{Y*_i = Y_i * (a + b*X0) / (a + b*X_i)} Each observation is divided by the value expected at its own \eqn{X} and multiplied by the value expected at \eqn{X_{0}}. Seifert (2020) wrote these functions as e.g. \code{CL/CW900 = CL/CW / (-0.2290*CS + 1.2804) * 1.0743}, where \eqn{X} = CS (cephalic size in mm), \eqn{X_{0}} = 0.9 mm and 1.0743 = \eqn{a + b X_{0}}. In this framework \eqn{Y} is usually a shape index (e.g. CL/CW, SL/CS) or a count, and \eqn{X} a measure of body size. As no logarithms are taken, \eqn{Y} may contain zeros (e.g. counts of setae). A warning is given if \eqn{a + b X} is zero or negative for any \eqn{X} or \eqn{X_{0}}, as the normalized values are then not meaningful; the linear model should only be used within the range of the data. Unlike in the other two methods, \eqn{a} does not cancel out and is therefore part of the normalization.}
#' }
#'
#' \strong{Line fitting.} \code{fit} sets how \eqn{b} is estimated on the scale of the fit (\eqn{ln(Y)} on \eqn{ln(X)}, or \eqn{Y} on \eqn{X} for \code{"Seifert"}), from the sums of squares \eqn{S_{xx}}, \eqn{S_{yy}} and products \eqn{S_{xy}} (Warton et al. 2006):
#' \describe{
#'   \item{\code{"OLS"}}{\eqn{b = S_{xy} / S_{xx}}. Minimizes the deviations in \eqn{Y} only; assumes \eqn{X} is measured without error.}
#'   \item{\code{"SMA"}}{\eqn{b = sign(S_{xy}) \sqrt{S_{yy} / S_{xx}}}{b = sign(Sxy) * sqrt(Syy / Sxx)}, i.e. the OLS slope divided by \eqn{|r|}. Treats \eqn{X} and \eqn{Y} symmetrically.}
#'   \item{\code{"MA"}}{\eqn{b = (S_{yy} - S_{xx} + \sqrt{(S_{yy} - S_{xx})^2 + 4 S_{xy}^2}) / (2 S_{xy})}{b = (Syy - Sxx + sqrt((Syy - Sxx)^2 + 4 Sxy^2)) / (2 Sxy)}, the first principal axis. Depends on the scale of the variables and is therefore most suitable on the log scale.}
#' }
#' The intercept is \eqn{mean(y) - b \, mean(x)}{mean(y) - b * mean(x)} on the scale of the fit. With \code{groups}, the common slope is calculated from the pooled within-group sums of squares and products (for \code{"OLS"} identical to the analysis of covariance), and \eqn{a} per group from the group means (for \code{"Seifert"} each group is fitted separately and the coefficients averaged, as described below). This is a simple pooled estimator; the maximum likelihood common slope for SMA and MA (Warton et al. 2006, e.g. in package \pkg{smatr}) can differ slightly. \code{method = "Lleonart"} with \code{fit = "SMA"} gives the scaled mass index of Peig & Green (2009), originally proposed for body mass \eqn{Y} and a length \eqn{X}. Note that SMA and MA slopes are steeper than the OLS slope whenever \eqn{|r| < 1}, so normalized values remain correlated with \eqn{X} (visible in \code{\link{plot.allomr}}); only OLS removes the linear dependence on \eqn{X} completely (on the scale of the fit, and pooled within groups).
#'
#' The particular shape factor \eqn{exp(\varepsilon_{i})} is calculated according to equation (9) in Lleonart et al. (2000) as observed divided by expected \eqn{Y}, i.e. \eqn{Y_{i} / (a X_{i}^{b})}. For \code{method = "Seifert"} the analogous ratio \eqn{Y_{i} / (a + b X_{i})} is returned.
#'
#' \strong{Groups.} When several groups (e.g. populations) are analyzed, a single regression over all observations mixes the allometry within groups with the differences between groups. Following Thorpe (1975), \code{groups} can be used to estimate \eqn{b} as the common within-group regression coefficient, i.e. from the model \eqn{ln(Y) = ln(a_{g}) + b \, ln(X)}{ln(Y) = ln(a_g) + b * ln(X)} with one intercept \eqn{a_{g}} per group and one slope \eqn{b} shared by all groups (an analysis of covariance model with parallel slopes). The particular shape factor \eqn{exp(\varepsilon_{i})} is then calculated relative to the curve of the group of observation \eqn{i}, and \eqn{X_{0}} still defaults to the mean of all \eqn{X}. For \code{method = "Seifert"}, following Seifert (2008, 2020), a separate linear regression is fitted within each group and \eqn{a} and \eqn{b} are the unweighted arithmetic means of the group-specific intercepts and slopes (a single function for all observations; groups with fewer than two observations are left out). Seifert (2020) derived his functions in this way from all species with sufficient sample size. The common slope (Lleonart, Thorpe) assumes that the groups share the same allometric relationship; whether the slopes are parallel can be tested beforehand, e.g. with \code{anova(lm(log(Y) ~ log(X) * group))}. See Lleonart et al. (2000, Discussion) for the case of groups with clearly different allometric parameters. If the groups of interest are unknown, for example the species to be delimited, smaller units that certainly belong to one group, such as nests or samples, can be used as \code{groups}.
#'
#' @section Choosing a method:
#' The recommended method is \code{method = "Lleonart"} with \code{groups} (e.g. species or populations) whenever the data contain more than one group. \code{"Thorpe"} holds the same information, only on the \eqn{log_{10}} scale (\code{10^Yx} equals the Lleonart values). \code{"Lleonart"} removes the size effect most completely, because its common within-group slope is a proper least squares estimate, whereas the average of the group-specific linear functions used by \code{"Seifert"} is not. \code{"Seifert"} is the method to use when \eqn{Y} contains zeros, such as counts of setae, where the methods based on logarithms fail. \code{"residuals"} is equivalent to \code{"Thorpe"} (see Details) and is mainly offered for comparison with studies that use residuals. For removing the size effect, \code{fit = "OLS"} is appropriate, as only OLS leaves no linear dependence on \eqn{X}; \code{"SMA"} is an option when \eqn{X} itself is measured with considerable error or to reproduce the scaled mass index of Peig & Green (2009).
#'
#' All methods in this package adjust each trait by a regression on a single, independent measure of size. Berner (2011) showed that size correction based on (common) principal component analysis, where the first principal component is treated as size, generates systematic statistical artifacts, and recommended univariate models with an adequate independent body size metric as covariate instead.
#'
#' Using \code{groups} matters more than the choice of formula. A single regression over several groups mixes allometry within groups with differences between groups: it leaves part of the size effect in the data and can introduce a dependence on size that was not there before.
#'
#' This is based on a comparison with the worker data of Seifert (2020) (2534 workers of 38 \emph{Lasius} species, eight shape and pubescence characters, \eqn{X} = CS, \eqn{X_{0}} = 0.9 mm). With \code{groups}, the mean absolute within-species correlation between \eqn{Y^*} and \eqn{X} was 0.008 (Lleonart), 0.006 (Thorpe) and 0.023 (Seifert; 0.35 without normalization); with a single regression over all species it was 0.25 for both Lleonart and Seifert. In a linear discriminant analysis of species (10 repeats of 10-fold cross-validation, folds by nest), the three methods with \code{groups} did not differ by more than 0.4 percentage points (about 72\% correctly classified without CS and 77\% with CS as an additional variable), whereas a single regression reduced the classification success by 3.6 percentage points when CS was not included.
#'
#' @section Warnings:
#' \code{allomr} gives warnings, without changing the results, when the normalization may be unreliable:
#' \describe{
#'   \item{Extrapolation}{(not for \code{"residuals"}) if \eqn{X_{0}} lies outside the range of \eqn{X}, or, with \code{groups}, outside the range of \eqn{X} within one or more groups (these groups are listed). Normalized values are then based on the fitted relationship beyond the data.}
#'   \item{No single relationship}{if \eqn{Y} does not follow a single relationship with \eqn{X} of the assumed form (e.g. biphasic allometry, or a power relationship fitted with the linear method). A quadratic term in \eqn{X} is added on the scale of the fit (\eqn{ln(Y)} on \eqn{ln(X)} for \code{"Lleonart"} and \code{"Thorpe"}, \eqn{Y} on \eqn{X} for \code{"Seifert"}; with group intercepts if \code{groups} is given). A warning is given if this term is significant (p < 0.01) and explains at least 5\% of the remaining variation. Both conditions are required because in large data sets even negligible curvature is significant. Use \code{\link{plot.allomr}} to inspect the data.}
#'   \item{Non-positive linear function}{for \code{method = "Seifert"}, if \eqn{a + b X} is zero or negative (see Details).}
#' }
#' Warnings can be silenced with \code{suppressWarnings()}.
#'
#' Invalid input (e.g. text or factors instead of numbers, \code{X} and \code{Y} of different length, zero or negative values with methods based on logarithms, fewer than three complete observations, or no variation in \code{X}) stops with an error message that names the problem.
#'
#' @return
#' A list of class \code{"allomr"} containing the number of non-missing values of \eqn{X} (n), the regression parameters \eqn{a} (a) and \eqn{b} (b), \eqn{X_{0}} (X0), a vector containing the normalized values \eqn{Y^*} (Yx; on the \eqn{log_{10}} scale if \code{method = "Thorpe"}; residuals of \eqn{ln(Y)} if \code{method = "residuals"}), a vector containing the values for the particular shape factor \eqn{exp(\varepsilon_{i})} (exp_e) the method used (method), the line-fitting method (fit) and the levels of \code{groups} (groups; \code{NULL} if no groups were given). The input data are stored as attribute \code{"data"} for \code{\link{plot.allomr}}. If \code{groups} is given and \code{method} is \code{"Lleonart"} or \code{"Thorpe"}, a contains one value per group. For \code{method = "Seifert"}, a and b are the intercept and slope of the linear function. If \code{Y} is a data set, a, b, Yx and exp_e are matrices with one column per variable in \code{Y} (and, for a, one row per group if \code{groups} is given). Observations with a missing group get \code{NA}. With \code{method = "residuals"} and \code{groups}, the residuals refer to the line through the overall means, exp_e to the line of each group. If only \code{b} is supplied, \eqn{a} is estimated by least squares for that \eqn{b}. For compatibility with version 0.3.0, a and b may carry the names \code{"(Intercept)"} and \code{"log(X)"}.
#'
#' @references
#' Berner, D. (2011). Size correction in biology: how reliable are approaches based on (common) principal component analysis? Oecologia 166, 961-971. <doi:10.1007/s00442-011-1934-z>
#'
#' Lleonart, J., Salat, J. & Torres, G. J. (2000). Removing allometric effects of body size in morphological analysis. Journal of Theoretical Biology 205, 85-93. <doi:10.1006/jtbi.2000.2043>
#'
#' Peig, J. & Green, A. J. (2009). New perspectives for estimating body condition from mass/length data: the scaled mass index as an alternative method. Oikos 118, 1883-1891. <doi:10.1111/j.1600-0706.2009.17643.x>
#'
#' Reist, J. D. (1985). An empirical evaluation of several univariate methods that adjust for size variation in morphometric data. Canadian Journal of Zoology 63, 1429-1439. <doi:10.1139/z85-213>
#'
#' Seifert, B. (2008). Removal of allometric variance improves species separation in multi-character discriminant functions when species are strongly allometric and exposes diagnostic characters. Myrmecological News 11, 91-105.
#'
#' Seifert, B. (2020). A taxonomic revision of the Palaearctic members of the subgenus \emph{Lasius} s.str. (Hymenoptera, Formicidae). Soil Organisms 92, 15-86. <doi:10.25674/so92iss1pp15>
#'
#' Thorpe, R. S. (1975). Quantitative handling of characters useful in snake systematics with particular reference to intraspecific variation in the Ringed Snake \emph{Natrix natrix} (L.). Biological Journal of the Linnean Society 7, 27-43. <doi:10.1111/j.1095-8312.1975.tb00732.x>
#'
#' Thorpe, R. S. (1976). Biometric analysis of geographic variation and racial affinities. Biological Reviews 51, 407-452. <doi:10.1111/j.1469-185X.1976.tb01063.x>
#'
#' Warton, D. I., Wright, I. J., Falster, D. S. & Westoby, M. (2006). Bivariate line-fitting methods for allometry. Biological Reviews 81, 259-291. <doi:10.1017/S1464793106007007>
#'
#' @author Sämi Schär
#'
#' @seealso \code{\link{plot.allomr}}
#'
#' @keywords models misc
#' @concept allometric model
#' @concept morphometrics
#'
#' @examples
#' ## examples from Lleonart et al. (2000), Appendix B
#' ## note: small differences due to rounding in paper
#'
#' ## Table B1
#' gr1<-NULL
#' gr1$X<- c(10.223, 11.184,12.251,11.922,11.485,11.625,11.303,11.662)
#' gr1$Y<- c(1.184,1.371,1.676,1.662,1.509,1.539,1.481,1.417)
#' gr1$Group<-c(rep(1, 8))
#' gr1d <- as.data.frame(gr1)
#'
#' gr2<-NULL
#' gr2$X<- c(11.415,11.684,11.668, 11.322,12.553,12.213, 10.814, 10.493)
#' gr2$Y<-c(1.364,1.508,1.535,1.387,1.522,1.502,1.256,1.230)
#' gr2$Group<-c(rep(2, 8))
#' gr2d <- as.data.frame(gr2)
#'
#' B1 <- as.data.frame(rbind(gr1d, gr2d))
#'
#' allomr(B1$X, B1$Y)
#'
#'
#' ## Table B2
#' gr1<-NULL
#' gr1$X<- c(3.050,2.783,2.492,3.543,2.495)
#' gr1$Y<- c(2.349,2.129,1.936,2.813,1.908)
#' gr1$Group<-c(rep(1, 5))
#' gr1d <- as.data.frame(gr1)
#'
#' gr2<-NULL
#' gr2$X<- c(4.088,4.264,3.200,4.038,3.855)
#' gr2$Y<- c(3.307,3.405,2.528,3.217,3.102)
#' gr2$Group<-c(rep(2, 5))
#' gr2d <- as.data.frame(gr2)
#'
#' B2 <- as.data.frame(rbind(gr1d, gr2d))
#'
#' allomr(X=B2$X, Y=B2$Y, X0=3.4, a=0.705, b=1.092)
#'
#'
#' ## Same data, normalized according to Thorpe (1975, 1976)
#' ## (values are on the log10 scale)
#' th <- allomr(X=B2$X, Y=B2$Y, X0=3.4, a=0.705, b=1.092, method="Thorpe")
#' th$Yx
#' 10^th$Yx  # identical to the Lleonart et al. (2000) values
#'
#'
#' ## Common within-group slope (Thorpe 1975), Table B1 data
#' allomr(B1$X, B1$Y, groups = B1$Group)
#' allomr(B1$X, B1$Y, groups = B1$Group, method = "Thorpe")
#'
#'
#' ## Seifert (2008) RAV with a linear function derived from the data:
#' ## one regression per group, a and b are the means over groups
#' allomr(B1$X, B1$Y, groups = B1$Group, method = "Seifert")
#'
#' ## Seifert (2020) published RAV function for the head index CL/CW of
#' ## Lasius s.str. workers, CL/CW900 = CL/CW / (-0.2290*CS + 1.2804) * 1.0743
#' ## (CS = cephalic size in mm; values below are illustrative)
#' CS   <- c(0.72, 0.81, 0.88, 0.95, 1.03, 1.12)
#' CLCW <- c(1.105, 1.092, 1.081, 1.066, 1.052, 1.041)
#' allomr(X = CS, Y = CLCW, X0 = 0.9, a = 1.2804, b = -0.2290, method = "Seifert")$Yx
#'
#'
#' ## Line fitting: standardized major axis slope. With method = "Lleonart"
#' ## this is the scaled mass index of Peig & Green (2009)
#' allomr(B1$X, B1$Y, fit = "SMA")
#' allomr(B1$X, B1$Y, groups = B1$Group, fit = "MA")$b
#'
#' ## Residuals from the common within-group line (group differences retained)
#' r <- allomr(B1$X, B1$Y, method = "residuals", groups = B1$Group)
#' tapply(r$Yx, B1$Group, mean)
#'
#' ## Inspect fit and normalization
#' res <- allomr(B1$X, B1$Y, groups = B1$Group)
#' plot(res)
#'
#' ## Warning: X0 outside the range of X
#' allomr(B1$X, B1$Y, X0 = 15)
#'
#' @importFrom stats lm anova ave
#' @export
allomr <- function(X, Y, X0, a, b, method = c("Lleonart", "Thorpe", "Seifert", "residuals"), groups = NULL,
                   fit = c("OLS", "SMA", "MA")){
  method <- match.arg(method)
  fit <- match.arg(fit)
  linear <- method == "Seifert"

  # ---- input checks (see R/checks.R) ----
  X <- as_num_vector(X, "X")
  Y <- as_Y(Y, length(X))
  is_set <- is.data.frame(Y)
  if (!missing(X0)){
    X0 <- as_num_scalar(X0, "X0")
    if (method %in% c("Lleonart", "Thorpe") && X0 <= 0){
      stop_input("'X0' must be positive for method = \"%s\" (logarithms), but is %g.", method, X0)
    }
  }
  if (!is_set && !missing(b)) b <- as_num_scalar(b, "b")
  if (!is_set && !missing(a)){
    if (is.factor(a) || !is.numeric(a)) stop_input("'a' must be numeric, not of class '%s'.", class(a)[1])
    if (length(a) == 0 || any(!is.finite(a))) stop_input("'a' must contain finite numbers only.")
    if (is.null(groups) && length(a) != 1){
      stop_input("'a' must be a single number (or one value per group if 'groups' is given), but has length %d.", length(a))
    }
    if (!linear && any(a <= 0)){
      stop_input("'a' must be positive for method = \"%s\", as it is the factor in the allometric equation Y = a * X^b.", method)
    }
  }
  if (!is.null(groups)){
    if (is.data.frame(groups) || (is.list(groups) && !is.factor(groups))){
      stop_input("'groups' must be a vector or factor, not a %s.", if (is.data.frame(groups)) "data frame" else "list")
    }
    if (length(groups) != length(X)){
      stop_input("'groups' has %d values, but 'X' has %d. Each observation needs a group.", length(groups), length(X))
    }
    if (all(is.na(groups))) stop_input("'groups' contains only missing values (NA).")
  }
  if (!linear){
    check_positive(X, "X", method)
    if (is_set){
      for (nm in names(Y)) check_positive(Y[[nm]], paste0("column '", nm, "' of Y"), method)
    } else {
      check_positive(Y, "Y", method)
    }
  }
  need_fit <- is_set || missing(a) || missing(b)
  if (!is_set && !missing(a) && missing(b)){
    warning("Only 'a' was supplied; 'b' was estimated from the data independently of it, so the two may not match. Supply both 'a' and 'b' to apply a published equation.", call. = FALSE)
  }
  if (need_fit){
    if (is_set){
      for (nm in names(Y)) check_fittable(X, Y[[nm]], paste0("Column '", nm, "' of Y"))
    } else {
      check_fittable(X, Y, "Y")
    }
  }
  check_slope <- function(b, label = ""){
    if (any(!is.finite(b))){
      stop_input("%sThe slope could not be estimated (%s).", label,
                 if (fit == "MA") "X and Y do not covary, or X does not vary"
                 else if (!is.null(groups)) "there is no variation in X within the groups" else "X does not vary")
    }
  }

  # Line fitting (on the scale of the fit) from sums of squares and products:
  #   OLS: ordinary least squares; SMA: standardized major axis;
  #   MA: major axis (Warton et al. 2006)
  slope_from <- function(sxx, syy, sxy){
    if (fit == "OLS") sxy/sxx
    else if (fit == "SMA") sign(sxy)*sqrt(syy/sxx)
    else (syy - sxx + sqrt((syy - sxx)^2 + 4*sxy^2))/(2*sxy)
  }
  line_coef <- function(x, y){
    sxx <- sum((x - mean(x))^2); syy <- sum((y - mean(y))^2)
    sxy <- sum((x - mean(x))*(y - mean(y)))
    b <- slope_from(sxx, syy, sxy)
    c(mean(y) - b*mean(x), b)
  }
  # SMA and MA slopes are poorly defined when X and Y are weakly correlated
  # (pooled within groups if gg is given)
  check_r <- function(x, y, gg = NULL, label = ""){
    if (fit == "OLS") return(invisible(NULL))
    if (!is.null(gg)){ x <- x - ave(x, gg); y <- y - ave(y, gg) } else { x <- x - mean(x); y <- y - mean(y) }
    df <- length(x) - 2 - if (is.null(gg)) 0 else nlevels(droplevels(gg)) - 1
    r <- sum(x*y)/sqrt(sum(x^2)*sum(y^2))
    p <- 2*stats::pt(-abs(r*sqrt(df/(1 - r^2))), df)
    if (df > 0 && is.finite(p) && p >= 0.05){
      warning(sprintf("%sX and Y are only weakly correlated (r = %.2f, p = %.2g); %s slopes are then poorly defined. Consider fit = \"OLS\".",
                      label, r, p, fit), call. = FALSE)
    }
    invisible(NULL)
  }
  # observations usable for the fit (complete, positive on log scale)
  usable <- function(Y){
    ok <- !is.na(X) & !is.na(Y)
    if (!linear) ok <- ok & X > 0 & Y > 0
    if (!is.null(groups)) ok <- ok & !is.na(g)
    ok
  }
  # reference intercept for residuals: a single a, or, if a is given per
  # group, the line with slope b through the overall means
  resid_ref <- function(Y, a, b){
    if (length(a) == 1) return(unname(a))
    ok <- usable(Y)
    exp(mean(log(Y[ok])) - b*mean(log(X[ok])))
  }

  # Normalisation of Y to X = X0, according to the chosen method
  #   Lleonart et al. (2000), eqn (13):  Y* = Y * (X0/X)^b
  #   Thorpe (1975, 1976):               log10(Y*) = log10(Y) - b * (log10(X) - log10(X0))
  #   Seifert (2008):                    Y* = Y * (a + b*X0) / (a + b*X)
  #   residuals (e.g. Reist 1985):       ln(Y) - ln(a) - b * ln(X)
  normalize <- function(Y, X, X0, a, b){
    if (method == "Lleonart"){
      Y*(X0/X)^b
    } else if (method == "Thorpe"){
      log10(Y) - b*(log10(X) - log10(X0))
    } else if (method == "Seifert"){
      Y*(a + b*X0)/(a + b*X)
    } else {
      log(Y) - log(a) - b*log(X)
    }
  }
  # expected Y for a given X (curve of the regression)
  expected <- function(a, b, X){
    if (linear) a + b*X else a*X^b
  }
  # warn if X0 lies outside the range of X (overall, or within any group)
  check_range <- function(X0){
    if (method == "residuals") return(invisible(NULL))
    r <- range(X, na.rm=TRUE)
    if (X0 < r[1] || X0 > r[2]){
      warning(sprintf("X0 = %g lies outside the range of X (%g to %g). Normalizing to X0 extrapolates the fitted relationship beyond the data.", X0, r[1], r[2]), call. = FALSE)
    } else if (!is.null(groups) && nlevels(g) > 1){
      out <- sapply(levels(g), function(l){
        rg <- range(X[g == l & !is.na(g)], na.rm=TRUE)
        X0 < rg[1] || X0 > rg[2]
      })
      if (any(out)){
        lv <- levels(g)[out]
        lst <- if (length(lv) > 10) paste0(paste(lv[1:10], collapse=", "), " and ", length(lv)-10, " more") else paste(lv, collapse=", ")
        warning(sprintf("X0 = %g lies outside the range of X in %d group(s): %s. Values of these groups are extrapolated beyond their data.", X0, length(lv), lst), call. = FALSE)
      }
    }
  }
  # warn if Y does not follow a single relationship with X: test a quadratic
  # term on the scale of the fit (log-log for Lleonart/Thorpe, linear for
  # Seifert); warn if p < 0.01 and it explains >= 5% of the residual variation
  check_shape <- function(Y, label = ""){
    ok <- !is.na(X) & !is.na(Y)
    if (!linear) ok <- ok & X > 0 & Y > 0
    if (!is.null(groups)) ok <- ok & !is.na(g)
    x <- X[ok]; y <- Y[ok]
    if (!linear){ x <- log(x); y <- log(y) }
    gg <- if (!is.null(groups)) droplevels(g[ok]) else NULL
    k <- if (is.null(gg)) 1 else nlevels(gg)
    if (length(unique(x)) < 4 || length(y) < k + 5) return(invisible(NULL))
    xc <- x - mean(x)
    if (k > 1){
      m1 <- lm(y~gg+xc); m2 <- lm(y~gg+xc+I(xc^2))
    } else {
      m1 <- lm(y~xc); m2 <- lm(y~xc+I(xc^2))
    }
    rss1 <- sum(m1$residuals^2); rss2 <- sum(m2$residuals^2)
    if (rss1 <= 0) return(invisible(NULL))
    pv <- anova(m1, m2)[2, "Pr(>F)"]
    pr2 <- 1 - rss2/rss1
    if (!is.na(pv) && pv < 0.01 && pr2 >= 0.05){
      warning(sprintf("%sY does not follow a single %s relationship with X: a curved term explains %.0f%% of the remaining variation (p = %.2g). Check the data with plot(); the normalization may be unreliable, particularly towards the ends of the range of X.",
                      label, if (linear) "linear" else "allometric (power)", 100*pr2, pv), call. = FALSE)
    }
    invisible(NULL)
  }
  # warn if the linear function is not positive (Seifert method)
  check_linear <- function(a, b, X, X0){
    if (linear && (any(expected(a, b, X) <= 0, na.rm=TRUE) || any(expected(a, b, X0) <= 0))){
      warning("The linear function a + b*X is zero or negative for some values of X or X0. Normalized values are not meaningful there.", call. = FALSE)
    }
  }

  # Groups
  #   Lleonart, Thorpe: b is the common within-group regression coefficient
  #     (Thorpe 1975), from log(Y) ~ group + log(X), with one a per group.
  #   Seifert: a and b are the arithmetic means of the group-specific linear
  #     regressions Y ~ X (Seifert 2008, 2020).
  if (!is.null(groups)){
    g <- droplevels(as.factor(groups))
    if (nlevels(g) < 2){
      message("NOTE: 'groups' has fewer than two levels. A single regression is used.")
    }
    fit_groups <- function(Y, label = ""){
      if (fit != "OLS"){
        ok <- usable(Y); x <- X[ok]; y <- Y[ok]
        if (!linear){ x <- log(x); y <- log(y) }
        check_r(x, y, factor(g[ok], levels = levels(g)), label)
      }
      if (linear){
        co <- sapply(levels(g), function(l){
          sel <- g == l & !is.na(g) & !is.na(Y) & !is.na(X)
          if (sum(sel) < 2 || length(unique(X[sel])) < 2) return(c(NA, NA))
          if (fit == "OLS") unname(lm(Y[sel]~X[sel])$coefficients) else line_coef(X[sel], Y[sel])
        })
        ok <- !is.na(co[2, ])
        if (any(!ok)){
          message("NOTE: no regression possible for group(s) ", paste(levels(g)[!ok], collapse=", "),
                  " (fewer than two observations or no variation in X). These groups are left out of the mean function.")
        }
        if (!any(ok)) stop_input("No group allows a regression of Y on X (each group needs at least two observations with different X).")
        return(list(a = mean(co[1, ok]), b = mean(co[2, ok])))
      }
      if (fit != "OLS"){
        # common slope from the pooled within-group sums of squares and products
        ok <- usable(Y)
        x <- log(X[ok]); y <- log(Y[ok]); gg <- factor(g[ok], levels = levels(g))
        xc <- x - ave(x, gg); yc <- y - ave(y, gg)
        bc <- slope_from(sum(xc^2), sum(yc^2), sum(xc*yc))
        a_g <- exp(as.vector(tapply(y, gg, mean)) - bc*as.vector(tapply(x, gg, mean)))
        names(a_g) <- levels(g)
        return(list(a = a_g, b = bc))
      }
      if (nlevels(g) < 2){
        m <- lm(log(Y)~log(X))
        a_g <- rep(exp(unname(m$coefficients[1])), nlevels(g))
      } else {
        m <- lm(log(Y)~0+g+log(X))
        a_g <- exp(unname(m$coefficients[paste0("g", levels(g))]))
      }
      names(a_g) <- levels(g)
      list(a = a_g, b = m$coefficients["log(X)"])
    }
    # expand a (one value, or one value per group) to one value per observation
    a_obs <- function(a){
      if (length(a) == 1){
        return(rep(unname(a), length(X)))
      }
      if (length(a) != nlevels(g)){
        stop_input("'a' must be a single value or have one value per level of 'groups' (%d), but has length %d.", nlevels(g), length(a))
      }
      if (is.null(names(a))){
        names(a) <- levels(g)
      }
      unname(a[as.character(g)])
    }
  }

  # single regression over all observations
  fit_single <- function(Y, label = ""){
    if (fit != "OLS"){
      ok <- usable(Y)
      if (linear) check_r(X[ok], Y[ok], label = label) else check_r(log(X[ok]), log(Y[ok]), label = label)
      if (linear){
        co <- line_coef(X[ok], Y[ok])
        return(list(a = co[1], b = co[2]))
      }
      co <- line_coef(log(X[ok]), log(Y[ok]))
      return(list(a = exp(co[1]), b = co[2]))
    }
    if (linear){
      m <- lm(Y~X)
      list(a = unname(m$coefficients[1]), b = unname(m$coefficients[2]))
    } else {
      m <- lm(log(Y)~log(X))
      list(a = exp(m$coefficients[1]), b = m$coefficients[2])
    }
  }

  # intercept(s) for a supplied slope b (least squares given b)
  a_given_b <- function(Y, b){
    ok <- usable(Y); x <- X[ok]; y <- Y[ok]
    if (!linear){ x <- log(x); y <- log(y) }
    if (is.null(groups)) a <- mean(y) - b*mean(x)
    else {
      gg <- factor(g[ok], levels = levels(g))
      a <- as.vector(tapply(y, gg, mean) - b*tapply(x, gg, mean))
      if (linear) a <- mean(a, na.rm = TRUE) else names(a) <- levels(g)
    }
    if (linear) unname(a) else exp(a)
  }

  if (!is_set){
    n <- length(X[!is.na(X)])
    est <- if (!need_fit) list(a = a, b = b) else if (is.null(groups)) fit_single(Y) else fit_groups(Y)
    check_slope(est$b)
    if (missing(a) && !missing(b)) est$a <- a_given_b(Y, b)
    if (missing(a)){
      a <- est$a
    }
    if (missing(b)){
      b <- est$b
    }
    a_i <- if (is.null(groups) || linear) a else a_obs(a)
    if (missing(X0)){
      X0 <- mean(X, na.rm=TRUE)
    }
    check_range(X0)
    check_shape(Y)
    check_linear(a, b, X, X0)
    a_n <- if (method == "residuals") resid_ref(Y, a, b) else a
    Yx <- normalize(Y, X, X0, a_n, b)
    exp_e <- Y/expected(a_i, b, X)
  }
  else {
    if (!missing(a) || !missing(b)){
      message("NOTE: Y is a data set. Regression parameters will be derived from data.")
    }
    n<-length(X[!is.na(X)])
    a<-NULL
    b<-NULL
    Yx<-NULL
    exp_e<-NULL
    if (missing(X0)){
      X0<-mean(X, na.rm=TRUE)
    }
    check_range(X0)
    for (i in seq_len(ncol(Y))){
      lab <- paste0("Column '", names(Y)[i], "': ")
      est <- if (is.null(groups)) fit_single(Y[[i]], lab) else fit_groups(Y[[i]], lab)
      check_slope(est$b, paste0("Column '", names(Y)[i], "': "))
      a_col <- est$a
      b_col <- est$b
      a_i <- if (is.null(groups) || linear) a_col else a_obs(a_col)
      check_shape(Y[[i]], label = paste0("Column '", names(Y)[i], "': "))
      check_linear(a_col, b_col, X, X0)
      a<- cbind(a, a_col)
      b<- cbind(b, b_col)
      a_n <- if (method == "residuals") resid_ref(Y[[i]], a_col, b_col) else a_col
      Yx<- cbind(Yx, normalize(Y[[i]], X, X0, a_n, b_col))
      exp_e<- cbind(exp_e, Y[[i]]/expected(a_i, b_col, X))
    }
    if (is.null(groups) && !linear){
      # keep output identical to allomr <= 0.3.0
      colnames(a) <- NULL
      colnames(b) <- NULL
    } else {
      colnames(a) <- names(Y)
      colnames(b) <- names(Y)
      colnames(Yx) <- names(Y)
      colnames(exp_e) <- names(Y)
    }
  }
  gvec <- NULL
  if (!is.null(groups)){
    # observations without a group are not normalized
    if (is.matrix(Yx)) Yx[is.na(g), ] <- NA else Yx[is.na(g)] <- NA
    gvec <- g
    groups <- levels(g)
  }
  obj <-list(n, a, b, X0, Yx, exp_e, method, fit, groups)
  names(obj) <-c("n","a","b","X0","Yx","exp_e","method","fit","groups")
  attr(obj, "data") <- list(X = X, Y = Y, groups = gvec)
  class(obj) <- "allomr"
  return(obj)
}
