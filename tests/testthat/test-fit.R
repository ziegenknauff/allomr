test_that("SMA slope = sign(r) sd(ln Y) / sd(ln X) = OLS slope / |r|", {
  lx <- log(B1$X); ly <- log(B1$Y)
  r <- allomr(B1$X, B1$Y, fit = "SMA")
  expect_equal(unname(r$b), sign(cor(lx, ly)) * sd(ly) / sd(lx))
  expect_equal(unname(r$b), ols_log(B1$X, B1$Y)[2] / abs(cor(lx, ly)))
  expect_equal(unname(r$a), exp(mean(ly) - unname(r$b) * mean(lx)))
  # negative allometry keeps the sign
  x <- seq(1, 5, length.out = 30); set.seed(2); y <- x^-0.5 * exp(rnorm(30, 0, 0.05))
  expect_lt(unname(allomr(x, y, fit = "SMA")$b), 0)
})

test_that("MA slope is the first principal axis of (ln X, ln Y)", {
  lx <- log(B1$X); ly <- log(B1$Y)
  v <- eigen(cov(cbind(lx, ly)))$vectors[, 1]
  r <- allomr(B1$X, B1$Y, fit = "MA")
  expect_equal(unname(r$b), v[2] / v[1])
  expect_equal(unname(r$a), exp(mean(ly) - (v[2] / v[1]) * mean(lx)))
})

test_that("common SMA / MA / OLS slopes from pooled within-group sums", {
  d <- sim_data()
  lx <- log(d$X); ly <- log(d$Y1)
  xc <- lx - ave(lx, d$g); yc <- ly - ave(ly, d$g)
  sma <- allomr(d$X, d$Y1, groups = d$g, fit = "SMA")
  expect_equal(unname(sma$b), sign(sum(xc * yc)) * sqrt(sum(yc^2) / sum(xc^2)))
  expect_equal(unname(sma$a), as.vector(exp(tapply(ly, d$g, mean) - unname(sma$b) * tapply(lx, d$g, mean))))
  v <- eigen(crossprod(cbind(xc, yc)))$vectors[, 1]
  expect_equal(unname(allomr(d$X, d$Y1, groups = d$g, fit = "MA")$b), v[2] / v[1])
  expect_equal(unname(allomr(d$X, d$Y1, groups = d$g)$b), sum(xc * yc) / sum(xc^2))
})

test_that("Lleonart + SMA is the scaled mass index of Peig & Green (2009)", {
  lx <- log(B1$X); ly <- log(B1$Y)
  b_sma <- ols_log(B1$X, B1$Y)[2] / abs(cor(lx, ly))
  smi <- B1$Y * (mean(B1$X) / B1$X)^b_sma
  expect_equal(allomr(B1$X, B1$Y, fit = "SMA")$Yx, smi)
})

test_that("Seifert with SMA uses the linear scale", {
  r <- allomr(B1$X, B1$Y, method = "Seifert", fit = "SMA")
  b <- sign(cor(B1$X, B1$Y)) * sd(B1$Y) / sd(B1$X)
  expect_equal(unname(r$b), b)
  expect_equal(unname(r$a), mean(B1$Y) - b * mean(B1$X))
})

test_that("SMA and MA slopes are steeper than OLS when |r| < 1", {
  d <- sim_data()
  b_ols <- abs(unname(allomr(d$X, d$Y1)$b))
  expect_gt(abs(unname(allomr(d$X, d$Y1, fit = "SMA")$b)), b_ols)
  expect_identical(allomr(d$X, d$Y1, fit = "MA")$fit, "MA")
})
