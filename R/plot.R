#' Plot, Print and Convert Results of allomr
#'
#' @description
#' \code{plot} shows, side by side, (1) the data with the fitted allometric curve or linear function and \eqn{X_{0}}, and (2) the normalized values \eqn{Y^*} against \eqn{X}. It is meant to check visually whether a single relationship of the assumed form describes the data, and whether the normalization removed the dependence on \eqn{X}. \code{print} prints the results without the stored input data. \code{as.data.frame} returns one row per observation with \code{X}, the group (if given), \code{Y}, the normalized values and the particular shape factors (for data sets, columns named after each variable of \code{Y} with suffixes \code{_Yx} and \code{_exp_e}).
#'
#' @param x An object of class \code{"allomr"}, as returned by \code{\link{allomr}}.
#' @param which If \code{Y} was a data set: the column to plot, by number or name. Ignored otherwise.
#' @param row.names,optional Passed on to \code{as.data.frame}; \code{optional} is ignored.
#' @param ... Further graphical parameters passed to \code{plot} (for \code{plot}), or arguments passed to \code{print}.
#'
#' @details
#' Left panel: \eqn{Y} against \eqn{X} with the fitted curve (\eqn{a X^{b}} for \code{"Lleonart"} and \code{"Thorpe"}, \eqn{a + b X} for \code{"Seifert"}), drawn within the range of the data. If \code{groups} was given, points are coloured by group; for \code{"Lleonart"} and \code{"Thorpe"} one curve is drawn per group (common slope, group-specific \eqn{a}), for \code{"Seifert"} the single mean function. A dashed vertical line marks \eqn{X_{0}}; where \eqn{X_{0}} lies outside the range of the data, the extrapolated part of the curve is dotted.
#'
#' Right panel: \eqn{Y^*} (on the \eqn{log_{10}} scale for \code{"Thorpe"}, residuals of \eqn{ln(Y)} for \code{"residuals"}, where no \eqn{X_{0}} is shown) against \eqn{X} with a least squares line, per group if \code{groups} was given. After a successful normalization with \code{fit = "OLS"} these lines are approximately flat; with \code{"SMA"} or \code{"MA"} some slope remains by construction. A curved pattern indicates that the assumed relationship does not fit the data. A legend is drawn for up to 12 groups.
#'
#' @return
#' \code{plot} and \code{print}: \code{x}, invisibly. \code{as.data.frame}: a data frame.
#'
#' @author Sämi Schär
#'
#' @seealso \code{\link{allomr}}
#'
#' @keywords hplot
#'
#' @examples
#' X <- c(10.223,11.184,12.251,11.922,11.485,11.625,11.303,11.662,
#'        11.415,11.684,11.668,11.322,12.553,12.213,10.814,10.493)
#' Y <- c(1.184,1.371,1.676,1.662,1.509,1.539,1.481,1.417,
#'        1.364,1.508,1.535,1.387,1.522,1.502,1.256,1.230)
#' G <- rep(c("Group 1", "Group 2"), each = 8)
#'
#' plot(allomr(X, Y, groups = G))
#' plot(allomr(X, Y, method = "Seifert"))
#'
#' head(as.data.frame(allomr(X, Y, groups = G)))
#'
#' @export
plot.allomr <- function(x, which = 1, ...){
  dat <- attr(x, "data")
  if (is.null(dat)){
    stop("No data stored in this object. Re-run allomr() with version >= 0.4.0.", call. = FALSE)
  }
  X <- dat$X
  g <- dat$groups
  method <- x$method
  linear <- method == "Seifert"
  if (is.data.frame(dat$Y) || is.list(dat$Y)){
    if (is.character(which)){
      which <- match(which, names(dat$Y))
      if (is.na(which)) stop(sprintf("'which' is not a column of Y. Columns are: %s.", paste(names(dat$Y), collapse = ", ")), call. = FALSE)
    }
    if (!is.numeric(which) || length(which) != 1 || which < 1 || which > length(dat$Y)){
      stop(sprintf("'which' must be a column name of Y or a number between 1 and %d.", length(dat$Y)), call. = FALSE)
    }
    Y <- dat$Y[[which]]
    ylab <- names(dat$Y)[which]
    a <- if (is.matrix(x$a)) x$a[, which] else x$a
    b <- if (is.matrix(x$b)) x$b[1, which] else x$b
    Yx <- x$Yx[, which]
  } else {
    Y <- dat$Y
    ylab <- "Y"
    a <- x$a
    b <- x$b
    Yx <- x$Yx
  }
  a <- unname(a); b <- unname(b); X0 <- x$X0
  curve_fun <- function(a, xs) if (linear) a + b*xs else a*xs^b

  # colors: one per group
  if (is.null(g)){
    cols <- rep("grey25", length(X))
    pal <- "grey25"
  } else {
    pal <- grDevices::hcl.colors(max(nlevels(g), 2), "Dark 3")[seq_len(nlevels(g))]
    cols <- pal[as.integer(g)]
  }
  pcols <- grDevices::adjustcolor(cols, alpha.f = 0.6)

  op <- graphics::par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
  on.exit(graphics::par(op))
  xr <- range(c(X, if (method != "residuals") X0), na.rm = TRUE)
  rX <- range(X, na.rm = TRUE)

  # Panel 1: data and fitted curve(s)
  graphics::plot(X, Y, col = pcols, pch = 16, xlim = xr, xlab = "X", ylab = ylab,
                 main = paste0("Data and fitted ", if (linear) "linear function" else "allometric curve"), ...)
  resid <- method == "residuals"
  draw_curve <- function(a, lo, hi, col){
    xs <- seq(lo, hi, length.out = 200)
    graphics::lines(xs, curve_fun(a, xs), col = col, lwd = 2)
    if (resid) return(invisible(NULL))
    if (X0 < lo) { xe <- seq(X0, lo, length.out = 50); graphics::lines(xe, curve_fun(a, xe), col = col, lwd = 2, lty = 3) }
    if (X0 > hi) { xe <- seq(hi, X0, length.out = 50); graphics::lines(xe, curve_fun(a, xe), col = col, lwd = 2, lty = 3) }
  }
  if (!is.null(g) && !linear && length(a) == nlevels(g)){
    for (l in seq_len(nlevels(g))){
      rg <- range(X[as.integer(g) == l], na.rm = TRUE)
      if (all(is.finite(rg))) draw_curve(a[l], rg[1], rg[2], pal[l])
    }
  } else {
    draw_curve(a[1], rX[1], rX[2], "black")
  }
  if (!resid){
    graphics::abline(v = X0, lty = 2, col = "grey40")
    graphics::mtext(sprintf("X0 = %g", X0), side = 3, line = 0.2, at = X0, cex = 0.8, col = "grey30")
  }

  # Panel 2: normalized values against X (should show no trend within groups)
  fitlab <- if (is.null(x$fit)) "OLS" else x$fit
  ylab2 <- if (method == "Thorpe") paste0("log10(", ylab, "*)") else if (resid) paste0("residual of ln(", ylab, ")") else paste0(ylab, "*")
  main2 <- if (resid) sprintf("Residuals (%s)", fitlab) else sprintf("Normalized to X0 (%s, %s)", method, fitlab)
  graphics::plot(X, Yx, col = pcols, pch = 16, xlab = "X", ylab = ylab2, main = main2, ...)
  if (is.null(g)){
    ok <- is.finite(X) & is.finite(Yx)
    if (sum(ok) > 2) graphics::abline(lm(Yx[ok] ~ X[ok]), col = "black", lwd = 2)
  } else {
    for (l in seq_len(nlevels(g))){
      sel <- as.integer(g) == l & is.finite(X) & is.finite(Yx)
      if (sum(sel) > 2 && length(unique(X[sel])) > 1){
        xs <- range(X[sel]); cf <- lm(Yx[sel] ~ X[sel])$coefficients
        graphics::lines(xs, cf[1] + cf[2]*xs, col = pal[l], lwd = 2)
      }
    }
    if (nlevels(g) <= 12){
      graphics::legend("topright", legend = levels(g), col = pal, pch = 16, bty = "n", cex = 0.8)
    }
  }
  invisible(x)
}

#' @rdname plot.allomr
#' @export
print.allomr <- function(x, ...){
  y <- x
  attr(y, "data") <- NULL
  print(unclass(y), ...)
  invisible(x)
}

#' @rdname plot.allomr
#' @export
as.data.frame.allomr <- function(x, row.names = NULL, optional = FALSE, ...){
  dat <- attr(x, "data")
  if (is.null(dat)){
    stop("No data stored in this object. Re-run allomr() with version >= 0.4.0.", call. = FALSE)
  }
  out <- data.frame(X = dat$X)
  if (!is.null(dat$groups)) out$group <- dat$groups
  if (is.data.frame(dat$Y)){
    for (i in seq_along(dat$Y)){
      nm <- names(dat$Y)[i]
      out[[nm]] <- dat$Y[[i]]
      out[[paste0(nm, "_Yx")]] <- x$Yx[, i]
      out[[paste0(nm, "_exp_e")]] <- x$exp_e[, i]
    }
  } else {
    out$Y <- dat$Y
    out$Yx <- as.vector(x$Yx)
    out$exp_e <- as.vector(x$exp_e)
  }
  if (!is.null(row.names)) rownames(out) <- row.names
  out
}
