test_that("Thorpe: log10(Y*) = log10(Y) - b (log10 X - log10 X0)", {
  co <- ols_log(B1$X, B1$Y)
  r <- allomr(B1$X, B1$Y, X0 = 11.5, method = "Thorpe")
  expect_equal(r$Yx, log10(B1$Y) - co[2] * (log10(B1$X) - log10(11.5)))
  expect_equal(10^r$Yx, allomr(B1$X, B1$Y, X0 = 11.5)$Yx)
})

test_that("Thorpe with groups equals log10 of Lleonart with groups", {
  d <- sim_data()
  expect_equal(10^allomr(d$X, d$Y1, groups = d$g, method = "Thorpe")$Yx,
               allomr(d$X, d$Y1, groups = d$g)$Yx)
})

test_that("residuals without groups are the OLS residuals of ln(Y) on ln(X)", {
  r <- allomr(B1$X, B1$Y, method = "residuals")
  expect_equal(unname(r$Yx), unname(resid(lm(log(B1$Y) ~ log(B1$X)))))
})

test_that("residuals with groups: common slope, line through the overall means", {
  d <- sim_data()
  m <- lm(log(Y1) ~ factor(g) + log(X), data = d)
  b <- unname(coef(m)["log(X)"])
  c0 <- mean(log(d$Y1)) - b * mean(log(d$X))
  r <- allomr(d$X, d$Y1, groups = d$g, method = "residuals")
  expect_equal(r$Yx, log(d$Y1) - c0 - b * log(d$X))
  expect_equal(mean(r$Yx), 0)
  # group differences are retained: the group means of the residuals differ
  # exactly by the differences between the ANCOVA group intercepts
  gi <- coef(lm(log(Y1) ~ 0 + factor(g) + log(X), data = d))[1:3]
  gm <- tapply(r$Yx, d$g, mean)
  expect_equal(as.vector(gm - gm[1]), as.vector(gi - gi[1]))
  expect_gt(sd(gm), 0.01)
  # same information as Thorpe: ln(10) * Thorpe + constant
  th <- allomr(d$X, d$Y1, groups = d$g, method = "Thorpe")$Yx
  expect_equal(r$Yx - log(10) * th, rep(mean(r$Yx - log(10) * th), nrow(d)))
})
