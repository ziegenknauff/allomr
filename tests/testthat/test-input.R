test_that("non-numeric X and Y give informative errors", {
  expect_error(allomr(as.character(B1$X), B1$Y), "'X' is of type character")
  expect_error(allomr(B1$X, factor(B1$Y)), "'Y' is a factor")
  expect_error(allomr(B1$X, as.character(B1$Y)), "'Y' is of type character")
  expect_error(allomr(data.frame(B1$X), B1$Y), "'X' must be a numeric vector, not a data frame")
  expect_error(allomr(B1$X, list(B1$Y)), "not a list")
  expect_error(allomr(B1$X, data.frame(a = B1$Y, b = B1$Group)), "b \\(character\\)")
  expect_error(allomr(B1$X, matrix(as.character(B1$Y))), "must be numeric")
  expect_error(allomr(cbind(B1$X, B1$X), B1$Y), "matrix with 2 columns")
})

test_that("lengths, missing and infinite values are checked", {
  expect_error(allomr(B1$X, B1$Y[-1]), "'Y' has 15 values, but 'X' has 16")
  expect_error(allomr(B1$X, data.frame(a = B1$Y)[-1, , drop = FALSE]), "15 rows")
  expect_error(allomr(B1$X, rep(NA_real_, 16)), "only missing values")
  expect_error(allomr(B1$X, c(Inf, B1$Y[-1])), "infinite")
  expect_error(allomr(B1$X, B1$Y, groups = B1$Group[-1]), "'groups' has 15 values")
  expect_error(allomr(B1$X, B1$Y, groups = rep(NA, 16)), "only missing values")
})

test_that("values impossible for logarithms are rejected", {
  expect_error(allomr(-B1$X, B1$Y), "X must be positive")
  expect_error(allomr(B1$X, c(0, B1$Y[-1])), "Y must be positive.*1 zero or negative value\\.")
  expect_error(allomr(B1$X, data.frame(k = c(0, B1$Y[-1]))), "column 'k' of Y")
  expect_error(allomr(B1$X, B1$Y, X0 = -1), "'X0' must be positive")
  expect_error(allomr(B1$X, B1$Y, a = -1, b = 1), "'a' must be positive")
})

test_that("X0, a and b must be valid numbers", {
  expect_error(allomr(B1$X, B1$Y, X0 = "11"), "'X0' must be a number")
  expect_error(allomr(B1$X, B1$Y, X0 = c(11, 12)), "single number")
  expect_error(allomr(B1$X, B1$Y, X0 = NA_real_), "finite")
  expect_error(allomr(B1$X, B1$Y, b = "1.6"), "'b' must be a number")
  expect_error(allomr(B1$X, B1$Y, a = c(1, 2), b = 1), "single number")
  expect_error(suppressWarnings(allomr(B1$X, B1$Y, a = c(1, 2, 3), groups = B1$Group)), "one value per level")
})

test_that("data that do not allow a fit are rejected", {
  expect_error(allomr(rep(1, 8), B1$Y[1:8]), "no variation")
  expect_error(allomr(B1$X[1:2], B1$Y[1:2]), "at least 3")
  expect_error(allomr(B1$X, B1$Y, method = "Lleonart", fit = "RMA"), "should be one of")
  expect_error(allomr(B1$X, B1$Y, method = "Huxley"), "should be one of")
})

test_that("valid but unusual input is accepted", {
  r <- allomr(as.integer(round(B1$X * 10)), B1$Y)              # integers
  expect_s3_class(r, "allomr")
  r2 <- allomr(B1$X, structure(B1$Y, units = "mm"))           # attributes
  expect_equal(r2$Yx, allomr(B1$X, B1$Y)$Yx)
  r3 <- allomr(matrix(B1$X), B1$Y)                             # 1-column matrix
  expect_equal(r3$Yx, allomr(B1$X, B1$Y)$Yx)
  r4 <- allomr(B1$X, data.frame(only = B1$Y))                  # 1-column data set
  expect_equal(unname(r4$Yx[, 1]), allomr(B1$X, B1$Y)$Yx)
  expect_equal(unname(allomr(B1$X, B1$Y, groups = factor(B1$Group))$b),
               unname(allomr(B1$X, B1$Y, groups = B1$Group)$b))  # factor groups
})

test_that("further invalid input gives informative errors", {
  expect_error(allomr(NULL, B1$Y), "'X' is NULL")
  expect_error(allomr(B1$X, NULL), "'Y' is NULL")
  expect_error(allomr(B1$X, rep(NA, 16)), "only missing values")
  expect_error(allomr(B1$X, rep(TRUE, 16)), "must be numeric, not of class 'logical'")
  expect_error(allomr(B1$X, data.frame(row.names = 1:16)), "without columns")
  expect_error(allomr(B1$X, B1$Y, a = "1", b = 1), "'a' must be numeric")
  expect_error(allomr(B1$X, B1$Y, a = NA_real_, b = 1), "finite numbers")
  expect_error(allomr(B1$X, B1$Y, groups = data.frame(B1$Group)), "not a data frame")
  expect_error(allomr(B1$X, B1$Y, groups = list(B1$Group)), "not a list")
})

test_that("a slope that cannot be estimated is reported", {
  # X constant within each group: no within-group slope exists
  x <- rep(c(10, 12), each = 4); y <- c(1, 1.1, 0.9, 1.05, 2, 2.2, 1.9, 2.1)
  expect_error(allomr(x, y, groups = rep(c("a", "b"), each = 4)), "slope could not be estimated")
  expect_error(suppressMessages(allomr(x, y, groups = rep(c("a", "b"), each = 4), method = "Seifert")),
               "No group allows a regression")
})

test_that("special cases of groups, a and data sets", {
  # a single group equals no groups
  expect_message(r1 <- allomr(B1$X, B1$Y, groups = rep("all", 16)), "fewer than two levels")
  expect_equal(unname(r1$b), unname(allomr(B1$X, B1$Y)$b))
  expect_equal(unname(r1$Yx), unname(allomr(B1$X, B1$Y)$Yx))
  # a single a with groups is used for all groups; unnamed a in level order
  r2 <- allomr(B1$X, B1$Y, a = 0.03, b = 1.6, groups = B1$Group)
  expect_equal(r2$exp_e, B1$Y / (0.03 * B1$X^1.6))
  r3 <- allomr(B1$X, B1$Y, a = c(0.02, 0.03), b = 1.6, groups = B1$Group)
  expect_equal(r3$exp_e, B1$Y / (c(g1 = 0.02, g2 = 0.03)[B1$Group] * B1$X^1.6), ignore_attr = TRUE)
  # a and b are ignored (with a note) when Y is a data set
  expect_message(r4 <- allomr(B1$X, data.frame(Y = B1$Y), a = 1, b = 1), "derived from data")
  expect_equal(unname(r4$b[1, 1]), unname(allomr(B1$X, B1$Y)$b))
  # unnamed columns of a matrix or data frame get names
  expect_equal(colnames(allomr(B1$X, cbind(B1$Y, B1$Y), groups = B1$Group)$Yx), c("Y1", "Y2"))
  expect_equal(colnames(allomr(B1$X, setNames(data.frame(B1$Y), ""), groups = B1$Group)$Yx), "Y1")
})
