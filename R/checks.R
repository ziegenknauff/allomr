# Internal input checks for allomr(). Each returns the (possibly converted)
# argument or stops with an informative message.

#' @noRd
stop_input <- function(...){
  stop(sprintf(...), call. = FALSE)
}

#' Check a numeric vector argument (X, a column of Y, ...)
#' @noRd
as_num_vector <- function(v, name){
  if (is.null(v)) stop_input("'%s' is NULL.", name)
  if (is.data.frame(v)){
    stop_input("'%s' must be a numeric vector, not a data frame. Select a column, e.g. %s = data$column.", name, name)
  }
  if (is.list(v)) stop_input("'%s' must be a numeric vector, not a list.", name)
  if (is.factor(v)){
    stop_input("'%s' is a factor, not numeric. If it contains numbers, convert it with as.numeric(as.character(...)).", name)
  }
  if (is.matrix(v)){
    if (ncol(v) != 1) stop_input("'%s' must be a numeric vector, not a matrix with %d columns.", name, ncol(v))
    v <- v[, 1]
  }
  if (is.character(v)){
    stop_input("'%s' is of type character, not numeric. If it contains numbers stored as text (e.g. read with decimal commas), convert it with as.numeric().", name)
  }
  if (is.logical(v) && all(is.na(v))) stop_input("'%s' contains only missing values (NA).", name)
  if (!is.numeric(v)) stop_input("'%s' must be numeric, not of class '%s'.", name, class(v)[1])
  if (any(is.infinite(v))) stop_input("'%s' contains infinite values (Inf or -Inf).", name)
  if (all(is.na(v))) stop_input("'%s' contains only missing values (NA).", name)
  nm <- names(v)
  v <- as.vector(v)
  names(v) <- nm
  v
}

#' Check Y: a numeric vector, or a data frame / matrix of numeric columns
#' @noRd
as_Y <- function(Y, nX){
  if (is.null(Y)) stop_input("'Y' is NULL.")
  if (is.matrix(Y)){
    if (!is.numeric(Y)) stop_input("'Y' is a matrix of type %s; it must be numeric.", typeof(Y))
    cn <- colnames(Y)
    Y <- as.data.frame(Y)
    names(Y) <- if (is.null(cn)) paste0("Y", seq_len(ncol(Y))) else cn
  }
  if (is.data.frame(Y)){
    if (ncol(Y) == 0) stop_input("'Y' is a data frame without columns.")
    if (nrow(Y) != nX){
      stop_input("'Y' has %d rows, but 'X' has %d values. Each row of Y must correspond to one value of X.", nrow(Y), nX)
    }
    if (any(names(Y) == "") || anyNA(names(Y))) names(Y)[names(Y) == "" | is.na(names(Y))] <- paste0("Y", which(names(Y) == "" | is.na(names(Y))))
    bad <- !vapply(Y, is.numeric, logical(1))
    if (any(bad)){
      types <- vapply(Y[bad], function(v) class(v)[1], character(1))
      stop_input("All columns of 'Y' must be numeric, but %s %s not: %s. Remove these columns or convert them with as.numeric().",
                 if (sum(bad) == 1) "this column" else "these columns", if (sum(bad) == 1) "is" else "are",
                 paste0(names(Y)[bad], " (", types, ")", collapse = ", "))
    }
    for (nm in names(Y)) Y[[nm]] <- as_num_vector(Y[[nm]], paste0("Column '", nm, "' of Y"))
    return(Y)
  }
  Y <- as_num_vector(Y, "Y")
  if (length(Y) != nX){
    stop_input("'Y' has %d values, but 'X' has %d. X and Y must be measured on the same individuals.", length(Y), nX)
  }
  Y
}

#' Check a single number (X0, b)
#' @noRd
as_num_scalar <- function(v, name){
  if (is.null(v) || length(v) != 1){
    stop_input("'%s' must be a single number, but has length %d.", name, length(v))
  }
  if (is.factor(v) || is.character(v) || !is.numeric(v)){
    stop_input("'%s' must be a number, not of class '%s'.", name, class(v)[1])
  }
  if (!is.finite(v)) stop_input("'%s' must be a finite number, not %s.", name, format(v))
  as.vector(v)
}

#' Positivity of data for methods based on logarithms
#' @noRd
check_positive <- function(v, name, method){
  nonpos <- sum(v <= 0, na.rm = TRUE)
  if (nonpos > 0){
    stop_input("method = \"%s\" takes logarithms, so %s must be positive, but it contains %d zero or negative value%s. For data with zeros (e.g. counts) use method = \"Seifert\".",
               method, name, nonpos, if (nonpos == 1) "" else "s")
  }
}

#' Enough complete observations with variation in X to fit a line
#' @noRd
check_fittable <- function(X, Y, name){
  ok <- !is.na(X) & !is.na(Y)
  if (sum(ok) < 3){
    stop_input("%s has only %d complete observation%s (X and Y not missing); at least 3 are needed to estimate the regression parameters.",
               name, sum(ok), if (sum(ok) == 1) "" else "s")
  }
  if (length(unique(X[ok])) < 2){
    stop_input("X has no variation among the complete observations of %s, so no slope can be estimated.", name)
  }
}
