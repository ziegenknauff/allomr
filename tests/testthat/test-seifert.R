test_that("Seifert: Y* = Y (a + b X0) / (a + b X) with a, b from lm(Y ~ X)", {
  co <- unname(coef(lm(B1$Y ~ B1$X)))
  r <- allomr(B1$X, B1$Y, X0 = 11.5, method = "Seifert")
  expect_equal(unname(r$a), co[1])
  expect_equal(unname(r$b), co[2])
  expect_equal(r$Yx, B1$Y * (co[1] + co[2] * 11.5) / (co[1] + co[2] * B1$X))
  expect_equal(r$exp_e, B1$Y / (co[1] + co[2] * B1$X))
})

test_that("Seifert (2020) published RAV function is reproduced exactly", {
  CS <- c(0.72, 0.81, 0.88, 0.95, 1.03, 1.12)
  CLCW <- c(1.105, 1.092, 1.081, 1.066, 1.052, 1.041)
  r <- allomr(CS, CLCW, X0 = 0.9, a = 1.2804, b = -0.2290, method = "Seifert")
  # CL/CW900 = CL/CW / (-0.2290 CS + 1.2804) * 1.0743, with 1.0743 = a + 0.9 b
  expect_equal(r$Yx, CLCW / (-0.2290 * CS + 1.2804) * 1.0743)
})

test_that("Seifert with groups: a and b are means of the group regressions", {
  d <- sim_data()
  co <- sapply(split(d, d$g), function(s) coef(lm(Y1 ~ X, data = s)))
  # the simulated data follow a power law, so a curvature warning is expected
  r <- suppressWarnings(allomr(d$X, d$Y1, X0 = 2, groups = d$g, method = "Seifert"))
  expect_equal(unname(r$a), mean(co[1, ]))
  expect_equal(unname(r$b), mean(co[2, ]))
  expect_equal(r$Yx, d$Y1 * (mean(co[1, ]) + mean(co[2, ]) * 2) / (mean(co[1, ]) + mean(co[2, ]) * d$X))
})

test_that("Seifert accepts zeros (counts), log-based methods do not", {
  x <- c(0.7, 0.8, 0.9, 1.0, 1.1, 1.2)
  y <- c(0, 1, 2, 2, 4, 5)
  r <- suppressWarnings(allomr(x, y, X0 = 0.9, method = "Seifert"))  # fit < 0 near x = 0.7
  expect_equal(r$Yx[1], 0)
  expect_error(allomr(x, y), "takes logarithms")
})

test_that("Seifert: groups that cannot be fitted are left out of the mean", {
  d <- sim_data()
  g <- d$g; g[1] <- "single"
  expect_message(r <- suppressWarnings(allomr(d$X, d$Y1, groups = g, method = "Seifert")), "single")
  co <- sapply(split(d[-1, ], d$g[-1]), function(s) coef(lm(Y1 ~ X, data = s)))
  expect_equal(unname(r$b), mean(co[2, ]))
})
