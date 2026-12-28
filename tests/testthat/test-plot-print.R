test_that("plot works for all methods and input types", {
  pdf(NULL); on.exit(dev.off())
  d <- sim_data()
  expect_invisible(plot(allomr(B1$X, B1$Y)))
  expect_silent(plot(allomr(B1$X, B1$Y, groups = B1$Group)))
  expect_silent(plot(allomr(B1$X, B1$Y, method = "Thorpe", groups = B1$Group)))
  expect_silent(plot(allomr(B1$X, B1$Y, method = "Seifert", groups = B1$Group, fit = "SMA")))
  expect_silent(plot(allomr(B1$X, B1$Y, method = "residuals", groups = B1$Group)))
  rs <- allomr(d$X, d[, c("Y1", "Y2")], groups = d$g)
  expect_silent(plot(rs, which = 2))
  expect_silent(plot(rs, which = "Y2"))
  expect_error(plot(rs, which = "Y3"), "not a column of Y")
  expect_error(plot(rs, which = 5), "between 1 and 2")
  expect_warning(plot(suppressWarnings(allomr(B1$X, B1$Y, X0 = 15))), NA)
})

test_that("print shows results without the stored data", {
  r <- allomr(B1$X, B1$Y)
  out <- capture.output(res <- print(r))
  expect_identical(res, r)
  expect_true(any(grepl("\\$Yx", out)))
  expect_false(any(grepl("data", out)))
  expect_false(is.null(attr(r, "data")))
})

test_that("plot handles extrapolation and objects without data", {
  pdf(NULL); on.exit(dev.off())
  expect_silent(plot(suppressWarnings(allomr(B1$X, B1$Y, X0 = 9))))
  expect_silent(plot(suppressWarnings(allomr(B1$X, B1$Y, X0 = 14))))
  r <- allomr(B1$X, B1$Y); attr(r, "data") <- NULL
  expect_error(plot(r), "No data stored")
})
