test_that("Lleonart et al. (2000) Table B1 is reproduced", {
  r <- allomr(B1$X, B1$Y, X0 = 11.5)
  expect_equal(unname(r$a), 0.02825, tolerance = 1e-3)   # published, rounded
  expect_equal(unname(r$b), 1.611, tolerance = 1e-3)
  expect_equal(unname(r$Yx), B1$Ystar, tolerance = 1e-4)  # table: 4 decimals
  expect_equal(unname(r$exp_e), B1$expe, tolerance = 1e-4)
})

test_that("Lleonart et al. (2000) Table B2 is reproduced", {
  r <- allomr(B2$X, B2$Y, X0 = 3.4)
  expect_equal(unname(r$a), 0.705, tolerance = 1e-3)
  expect_equal(unname(r$b), 1.092, tolerance = 1e-3)
  expect_equal(unname(r$Yx), B2$Ystar, tolerance = 2e-4)
  expect_equal(unname(r$exp_e), B2$expe, tolerance = 2e-4)
})

test_that("parameters, Y* and shape factor follow eqns (A.5), (13), (9)", {
  co <- ols_log(B1$X, B1$Y)
  r <- allomr(B1$X, B1$Y)
  expect_equal(unname(r$a), exp(co[1]))
  expect_equal(unname(r$b), co[2])
  expect_equal(r$X0, mean(B1$X))
  expect_equal(r$n, nrow(B1))
  expect_equal(r$Yx, B1$Y * (mean(B1$X) / B1$X)^co[2])
  expect_equal(r$exp_e, B1$Y / (exp(co[1]) * B1$X^co[2]))
  expect_equal(log(r$exp_e), unname(resid(lm(log(B1$Y) ~ log(B1$X)))))
  expect_identical(r$method, "Lleonart")
  expect_identical(r$fit, "OLS")
  expect_null(r$groups)
  expect_s3_class(r, "allomr")
})

test_that("mathematical properties hold", {
  r <- allomr(B1$X, B1$Y, X0 = B1$X[3])
  expect_equal(r$Yx[3], B1$Y[3])                          # Y* = Y at X = X0
  # change of units of X (X and X0 scaled) leaves Y* unchanged
  r2 <- allomr(B1$X * 10, B1$Y, X0 = B1$X[3] * 10)
  expect_equal(r2$Yx, r$Yx)
  expect_equal(unname(r2$b), unname(r$b))
  # change of units of Y scales Y* by the same factor
  expect_equal(allomr(B1$X, B1$Y * 1000, X0 = 11)$Yx, allomr(B1$X, B1$Y, X0 = 11)$Yx * 1000)
  # exact power law: all Y* equal a * X0^b and all shape factors are 1
  x <- 1:10; y <- 3 * x^0.7
  e <- allomr(x, y, X0 = 4)
  expect_equal(unname(e$b), 0.7)
  expect_equal(e$Yx, rep(3 * 4^0.7, 10))
  expect_equal(e$exp_e, rep(1, 10))
})

test_that("user-supplied a and b are used; a only affects exp_e", {
  r <- allomr(B2$X, B2$Y, X0 = 3.4, a = 0.705, b = 1.092)
  expect_equal(r$Yx, B2$Y * (3.4 / B2$X)^1.092)
  expect_equal(r$exp_e, B2$Y / (0.705 * B2$X^1.092))
  r2 <- allomr(B2$X, B2$Y, X0 = 3.4, a = 2, b = 1.092)
  expect_equal(r2$Yx, r$Yx)
  # a and b given: no fit needed, works with few observations
  expect_equal(allomr(c(1, 2), c(1, 3), X0 = 1, a = 1, b = 1)$Yx, c(1, 1.5))
})

test_that("groups: common within-group slope from the ANCOVA model", {
  m <- lm(log(Y) ~ 0 + factor(Group) + log(X), data = B1)
  r <- allomr(B1$X, B1$Y, groups = B1$Group)
  expect_equal(unname(r$b), unname(coef(m)["log(X)"]))
  expect_equal(unname(r$a), unname(exp(coef(m)[1:2])))
  expect_equal(names(r$a), c("g1", "g2"))
  expect_equal(unname(r$Yx), B1$Y * (mean(B1$X) / B1$X)^coef(m)["log(X)"])
  expect_equal(unname(log(r$exp_e)), unname(resid(m)))
  expect_identical(r$groups, c("g1", "g2"))
  # per-group a supplied by name or in level order
  a <- c(g2 = 0.03, g1 = 0.02)
  ra <- allomr(B1$X, B1$Y, a = a, b = 1.6, groups = B1$Group)
  expect_equal(ra$exp_e, B1$Y / (a[B1$Group] * B1$X^1.6), ignore_attr = TRUE)
})

test_that("data sets: each column equals the single-vector result", {
  d <- sim_data()
  rs <- allomr(d$X, d[, c("Y1", "Y2")])
  for (i in 1:2){
    rv <- allomr(d$X, d[[c("Y1", "Y2")[i]]])
    expect_equal(unname(rs$Yx[, i]), unname(rv$Yx))
    expect_equal(unname(rs$exp_e[, i]), unname(rv$exp_e))
    expect_equal(unname(rs$a[, i]), unname(rv$a))
    expect_equal(unname(rs$b[, i]), unname(rv$b))
  }
  # same with groups
  rg <- allomr(d$X, d[, c("Y1", "Y2")], groups = d$g)
  expect_equal(unname(rg$Yx[, 2]), unname(allomr(d$X, d$Y2, groups = d$g)$Yx))
  expect_equal(dim(rg$a), c(3L, 2L))
  # a numeric matrix gives the same as a data frame
  rm <- allomr(d$X, as.matrix(d[, c("Y1", "Y2")]))
  expect_equal(unname(rm$Yx), unname(rs$Yx))
})

test_that("missing values are excluded from the fit and kept as NA", {
  d <- sim_data()
  y <- d$Y1; y[c(5, 17)] <- NA
  r <- allomr(d$X, y, X0 = 2)
  ok <- !is.na(y)
  r_ok <- allomr(d$X[ok], y[ok], X0 = 2)
  expect_true(all(is.na(r$Yx[c(5, 17)])))
  expect_equal(r$Yx[ok], r_ok$Yx)
  expect_equal(unname(r$b), unname(r_ok$b))
  rg <- allomr(d$X, y, X0 = 2, groups = d$g)
  rg_ok <- allomr(d$X[ok], y[ok], X0 = 2, groups = d$g[ok])
  expect_equal(rg$Yx[ok], rg_ok$Yx)
})
