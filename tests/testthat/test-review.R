# changes after the simulated review
test_that("only b supplied: a is the least squares intercept for that b", {
  r <- allomr(B1$X, B1$Y, b = 1.5)
  expect_equal(unname(r$a), exp(mean(log(B1$Y)) - 1.5 * mean(log(B1$X))))
  expect_equal(r$exp_e, B1$Y / (unname(r$a) * B1$X^1.5))
  s <- allomr(B1$X, B1$Y, b = 0.1, method = "Seifert")
  expect_equal(s$a, mean(B1$Y) - 0.1 * mean(B1$X))
  g <- allomr(B1$X, B1$Y, b = 1.5, groups = B1$Group)
  expect_equal(unname(g$a), as.vector(exp(tapply(log(B1$Y) - 1.5 * log(B1$X), B1$Group, mean))))
})

test_that("only a supplied gives a warning", {
  expect_warning(allomr(B1$X, B1$Y, a = 0.03), "Only 'a' was supplied")
})

test_that("observations without group are not normalized", {
  g <- B1$Group; g[3] <- NA
  r <- allomr(B1$X, B1$Y, groups = g)
  expect_true(is.na(r$Yx[3]) && is.na(r$exp_e[3]))
  expect_false(anyNA(r$Yx[-3]))
})

test_that("weak correlation warns for SMA and MA, not OLS", {
  x <- c(1, 2, 3, 4, 5, 6, 7, 8); y <- c(3, 1, 2, 1, 3, 2, 1, 3)
  expect_warning(allomr(x, y, fit = "SMA"), "weakly correlated")
  expect_warning(allomr(x, y, fit = "MA"), "weakly correlated")
  expect_no_warning(allomr(x, y))
  expect_no_warning(allomr(B1$X, B1$Y, fit = "SMA"))
})

test_that("MA without covariance gives an informative error", {
  x <- c(1, 2, 3, 4, 5); y <- c(3, 1, 2, 1, 3)
  expect_error(suppressWarnings(allomr(x, y, method = "Seifert", fit = "MA")), "do not covary")
})

test_that("as.data.frame returns one row per observation", {
  d <- as.data.frame(allomr(B1$X, B1$Y, groups = B1$Group))
  expect_equal(names(d), c("X", "group", "Y", "Yx", "exp_e"))
  expect_equal(nrow(d), nrow(B1))
  m <- allomr(B1$X, data.frame(u = B1$Y, v = B1$Y^2))
  dm <- as.data.frame(m)
  expect_equal(names(dm), c("X", "u", "u_Yx", "u_exp_e", "v", "v_Yx", "v_exp_e"))
  expect_equal(dm$v_Yx, m$Yx[, 2])
})
