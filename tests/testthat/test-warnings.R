test_that("X0 outside the range of X gives a warning", {
  expect_warning(allomr(B1$X, B1$Y, X0 = 15), "outside the range of X")
  expect_no_warning(allomr(B1$X, B1$Y, X0 = 11))
  expect_warning(allomr(B1$X, B1$Y, X0 = 10.4, groups = B1$Group), "in 1 group\\(s\\): g2")
  expect_no_warning(allomr(B1$X, B1$Y, X0 = 15, method = "residuals"))
})

test_that("Y not following a single relationship gives a warning", {
  set.seed(2); x <- runif(300, 0.6, 1.4)
  biphasic <- ifelse(x < 1, 1.2 - 0.3 * x, 0.9) * exp(rnorm(300, 0, 0.01))
  expect_warning(allomr(x, biphasic, X0 = 0.9), "single allometric")
  expect_warning(allomr(x, biphasic, X0 = 0.9, method = "Seifert"), "single linear")
  power <- 1.1 * x^-0.2 * exp(rnorm(300, 0, 0.02))
  expect_no_warning(allomr(x, power, X0 = 0.9))
  expect_warning(allomr(x, data.frame(ok = power, two = biphasic), X0 = 0.9), "Column 'two'")
})

test_that("a non-positive linear function gives a warning (Seifert)", {
  expect_warning(allomr(1:5, c(5, 4, 3, 2, 1.5), a = 1, b = -1, X0 = 2, method = "Seifert"),
                 "zero or negative")
})
