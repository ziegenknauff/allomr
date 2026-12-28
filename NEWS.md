# allomr 0.4.0

* New `as.data.frame()` method: input and results with one row per observation.
* If only `b` is supplied, `a` is now estimated by least squares for that `b`
  (previously with its own slope, which only affected `exp_e` and the Seifert
  method). Supplying only `a` gives a warning.
* Observations with a missing group get `NA` as normalized value.
* With `fit = "SMA"` or `"MA"`, a warning is given if `X` and `Y` are only
  weakly correlated (p >= 0.05).
* `allomr()` gains a `method` argument. `method = "Lleonart"` (default) keeps
  the previous behavior (Lleonart et al. 2000, eqn 13). `method = "Thorpe"`
  applies the size adjustment of Thorpe (1975, 1976),
  log10(Y*) = log10(Y) - b * (log10(X) - log10(X0)), and returns the
  adjusted values on the log10 scale.
* `allomr()` gains a `groups` argument. If given, `b` is estimated as the
  common within-group regression coefficient (Thorpe 1975), i.e. from
  `log(Y) ~ group + log(X)`, and `a` is estimated per group. Works with both
  methods. Without `groups` the results are unchanged.
* `method = "Seifert"` applies the removal of allometric variance (RAV) of
  Seifert (2008) with a linear function, Y* = Y * (a + b*X0) / (a + b*X),
  where a and b come from `lm(Y ~ X)`. With `groups`, a and b are the means
  of the group-specific regressions, as in Seifert (2020). Y may contain
  zeros (e.g. counts). A warning is given if a + b*X is not positive.
* New argument `fit = c("OLS", "SMA", "MA")`: the slope can be estimated by
  ordinary least squares (default, as before), standardized major axis or
  major axis regression (Warton et al. 2006), for all methods and with
  `groups` (pooled within-group sums of squares and products).
  `method = "Lleonart"` with `fit = "SMA"` is the scaled mass index of
  Peig & Green (2009).
* `method = "residuals"`: residuals of ln(Y) from the allometric line; with
  `groups` from the common-slope line through the overall means, so group
  differences are retained (equivalent to Thorpe, ln instead of log10 scale).
* Documentation: Berner (2011), Peig & Green (2009), Reist (1985) and
  Warton et al. (2006) added to the references.
* `allomr()` warns if `X0` lies outside the range of `X` (overall or within
  any group), and if `Y` does not follow a single relationship of the assumed
  form with `X` (a quadratic term on the scale of the fit is significant at
  p < 0.01 and explains at least 5% of the remaining variation).
* Input checks with informative error messages: non-numeric data (text,
  factors, lists), `X` and `Y` of different length, missing or infinite
  values, zero or negative values with methods based on logarithms,
  invalid `X0`, `a`, `b` or `groups`, too few observations, no variation in
  `X`, and slopes that cannot be estimated. Previously some of these
  returned results silently (e.g. a negative `X0` gave NaN; constant `X`
  returned `Y` unchanged).
* `Y` can also be a numeric matrix; parameters are only estimated when they
  are not all supplied.
* New vignette `vignette("allomr")` walking through all options of the
  package.
* Unit tests with testthat (tests/testthat), checking all results against
  independent calculations and the published values of Lleonart et al.
  (2000, Tables B1 and B2) and Seifert (2020).
* New `plot()` method: data with fitted curve(s) and `X0`, and the normalized
  values against `X`. New `print()` method.
* The returned list now also contains the elements `method`, `fit` and `groups`;
  the input data are stored as attribute `"data"`.
