# Regression tests for TVaR and stop-loss on finite masses and on Panjer /
# convolution grids with an omitted upper tail (0.2.2 audit).
#
# References are independent of the package engines: an explicit (a, b, 0)
# recursion run far into the tail and a brute-force n-fold convolution.

ref_ab0 <- function(a, b, g0, values, probs, max_loss) {
  f <- numeric(max(values)); f[values] <- probs
  g <- numeric(max_loss + 1L); g[1L] <- g0
  for (s in seq_len(max_loss)) {
    j <- seq_len(min(s, length(f)))
    g[s + 1L] <- sum((a + b * j / s) * f[j] * g[s - j + 1L])
  }
  list(loss = 0:max_loss, probability = g)
}

ref_binomial_convolution <- function(size, prob, values, probs) {
  f <- numeric(max(values) + 1L); f[values + 1L] <- probs
  fn <- 1; out <- numeric(size * max(values) + 1L)
  for (n in 0:size) {
    out[seq_along(fn)] <- out[seq_along(fn)] + stats::dbinom(n, size, prob) * fn
    if (n < size) {
      nxt <- numeric(length(fn) + length(f) - 1L)
      for (k in seq_along(f)) {
        idx <- seq_along(fn) + k - 1L
        nxt[idx] <- nxt[idx] + f[k] * fn
      }
      fn <- nxt
    }
  }
  list(loss = seq_along(out) - 1, probability = out)
}

ref_tvar <- function(ref, p) {
  cum <- cumsum(ref$probability)
  v <- ref$loss[which(cum >= p)[1L]]
  v + sum(pmax(ref$loss - v, 0) * ref$probability) / (1 - p)
}

ref_stop_loss <- function(ref, d) sum(pmax(ref$loss - d, 0) * ref$probability)

sev3 <- function(scale = 1) {
  severity_spec("discrete", values = scale * c(1, 2, 3), probs = c(.5, .3, .2))
}

test_that("convolution grid truncated by max_loss uses the exact tail moment", {
  sev <- severity_spec("discrete", values = c(1, 2, 4), probs = c(.5, .3, .2))
  model <- collective_risk_spec(frequency_spec("binomial", size = 20, prob = .3),
                                severity = sev)
  grid <- aggregate_distribution(model, method = "convolution", max_loss = 18)
  expect_gt(grid$tail_probability, 0.05)
  expect_false(grid$metadata$exact)
  ref <- ref_binomial_convolution(20, .3, c(1, 2, 4), c(.5, .3, .2))
  expect_equal(grid$tail_probability, sum(ref$probability[ref$loss > 18]),
               tolerance = 1e-12)
  for (p in c(.5, .9, .92)) {
    expect_equal(tail_value_at_risk(grid, p)$tail_value_at_risk,
                 ref_tvar(ref, p), tolerance = 1e-10)
  }
  expect_error(tail_value_at_risk(grid, .95), "uncomputed aggregate tail")
  L <- max(grid$grid$loss)
  for (d in c(0, 7.5, 12, L)) {
    expect_equal(stop_loss_premium(grid, d)$premium, ref_stop_loss(ref, d),
                 tolerance = 1e-10)
  }
  expect_identical(stop_loss_premium(grid, 0)$method,
                   "aggregate_grid_exact_tail_moment")
})

test_that("retentions at the grid limit: L is valid, anything above refuses", {
  model <- collective_risk_spec(frequency_spec("poisson", lambda = 4),
                                severity = sev3())
  grid <- aggregate_distribution(model, method = "panjer", max_loss = 12)
  L <- max(grid$grid$loss)
  expect_identical(L, 12)
  ref <- ref_ab0(0, 4, exp(-4), 1:3, c(.5, .3, .2), 600)
  expect_equal(stop_loss_premium(grid, L)$premium, ref_stop_loss(ref, L),
               tolerance = 1e-10)
  expect_equal(stop_loss_premium(grid, L - 1e-9)$premium,
               ref_stop_loss(ref, L - 1e-9), tolerance = 1e-10)
  expect_error(stop_loss_premium(grid, L + 1e-9), "uncomputed aggregate tail")
  expect_error(stop_loss_premium(grid, c(0, L + 1)), "uncomputed aggregate tail")
})

test_that("stop-loss at the grid limit refuses when cancellation dominates", {
  # Before 0.2.2 this premium was returned with a relative error near 60%.
  model <- collective_risk_spec(frequency_spec("poisson", lambda = 4),
                                severity = sev3())
  grid <- aggregate_distribution(model, method = "panjer", tol = 1e-14)
  L <- max(grid$grid$loss)
  expect_error(stop_loss_premium(grid, L), "cannot be certified")
  # A retention well inside the same grid remains exact.
  ref <- ref_ab0(0, 4, exp(-4), 1:3, c(.5, .3, .2), 600)
  expect_equal(stop_loss_premium(grid, 10)$premium, ref_stop_loss(ref, 10),
               tolerance = 1e-12)
})

test_that("TVaR at extreme levels avoids cancellation in F(v) - p", {
  # Two-point law: TVaR_p = 1 + q / (1 - p) for 1 - p > q.
  q <- 1e-13
  sev <- severity_spec("discrete", values = c(1, 2), probs = c(1 - q, q))
  for (p in c(1 - 1e-8, 1 - 1e-10, 1 - 1e-12)) {
    expect_equal(tail_value_at_risk(sev, p)$tail_value_at_risk,
                 1 + q / (1 - p), tolerance = 1e-14)
  }
  # An empirical sample with a single large observation.
  x <- c(rep(0, 999999), 5)
  expect_equal(tail_value_at_risk(x, 1 - 1e-6)$tail_value_at_risk, 5,
               tolerance = 1e-9)
  expect_equal(tail_value_at_risk(x, 1 - 2e-6)$tail_value_at_risk, 2.5,
               tolerance = 1e-9)
})

test_that("extreme levels on truncated grids are exact, refused or out of range", {
  model <- collective_risk_spec(frequency_spec("poisson", lambda = 4),
                                severity = sev3())
  grid <- aggregate_distribution(model, method = "panjer", tol = 1e-6)
  ref <- ref_ab0(0, 4, exp(-4), 1:3, c(.5, .3, .2), 600)
  captured <- sum(grid$grid$probability)
  for (p in c(.999, 1 - 1e-6, captured - 1e-9)) {
    expect_equal(tail_value_at_risk(grid, p)$tail_value_at_risk,
                 ref_tvar(ref, p), tolerance = 1e-9)
  }
  # VaR beyond the captured mass lies in the uncomputed tail.
  expect_error(tail_value_at_risk(grid, captured + (1 - captured) / 2),
               "uncomputed aggregate tail")
  # Inside a much finer grid, a level so close to one that rounding in
  # E[S] - sum(s f(s)) would dominate the result is refused, not reported.
  fine <- aggregate_distribution(model, method = "panjer", tol = 1e-14)
  expect_error(tail_value_at_risk(fine, 1 - 1e-13), "cannot be certified")
  expect_equal(tail_value_at_risk(fine, 1 - 1e-6)$tail_value_at_risk,
               ref_tvar(ref, 1 - 1e-6), tolerance = 1e-9)
})

test_that("results are scale invariant at large monetary amounts", {
  freq <- frequency_spec("poisson", lambda = 4)
  unit <- aggregate_distribution(collective_risk_spec(freq, severity = sev3()),
                                 method = "panjer", tol = 1e-8)
  big <- aggregate_distribution(collective_risk_spec(freq, severity = sev3(1e9)),
                                method = "panjer", tol = 1e-8)
  p <- c(.9, .99, .9999)
  expect_equal(tail_value_at_risk(big, p)$tail_value_at_risk,
               1e9 * tail_value_at_risk(unit, p)$tail_value_at_risk,
               tolerance = 1e-12)
  expect_equal(stop_loss_premium(big, 1e9 * c(0, 10, 20))$premium,
               1e9 * stop_loss_premium(unit, c(0, 10, 20))$premium,
               tolerance = 1e-12)
})

test_that("negative binomial Panjer grid agrees with an independent recursion", {
  sev <- severity_spec("discrete", values = 1:4, probs = c(.4, .3, .2, .1))
  model <- collective_risk_spec(
    frequency_spec("negative_binomial", size = 0.5, prob = 0.05), severity = sev)
  grid <- aggregate_distribution(model, method = "panjer", tol = 1e-8)
  expect_gt(grid$tail_probability, 0)
  # Panjer (a, b) for NB(r, p): a = 1 - p, b = (r - 1)(1 - p).
  ref <- ref_ab0(0.95, -0.5 * 0.95, 0.05^0.5, 1:4, c(.4, .3, .2, .1), 6000)
  expect_equal(sum(ref$probability), 1, tolerance = 1e-12)
  for (p in c(.9, .99, .999)) {
    expect_equal(tail_value_at_risk(grid, p)$tail_value_at_risk,
                 ref_tvar(ref, p), tolerance = 1e-9)
  }
  for (d in c(0, 50, 200)) {
    expect_equal(stop_loss_premium(grid, d)$premium, ref_stop_loss(ref, d),
                 tolerance = 1e-9)
  }
})

test_that("FFT grids with an omitted tail are refused for TVaR and stop-loss", {
  model <- collective_risk_spec(frequency_spec("poisson", lambda = 4),
                                severity = sev3())
  fft <- aggregate_distribution(model, method = "fft", tol = 1e-6)
  expect_gt(fft$tail_probability, 0)
  expect_error(tail_value_at_risk(fft, .95), "unresolved upper tail")
  expect_error(stop_loss_premium(fft, 0), "uncomputed aggregate tail")
  # The same model on a Panjer grid is resolved.
  panjer <- aggregate_distribution(model, method = "panjer", tol = 1e-6)
  expect_equal(stop_loss_premium(panjer, 0)$premium, 4 * 1.7, tolerance = 1e-12)
})

test_that("infinite-mean models are infinite or refused, never truncated silently", {
  pareto <- severity_spec("pareto", shape = 0.8, scale = 10)
  expect_identical(tail_value_at_risk(pareto, c(.5, .99))$tail_value_at_risk,
                   c(Inf, Inf))
  expect_identical(stop_loss_premium(pareto, c(0, 1e6))$premium, c(Inf, Inf))
  expect_identical(stop_loss_premium(severity_spec("pareto", shape = 1,
                                                   scale = 10), 5)$premium, Inf)
  burr <- severity_spec("burr", shape1 = 0.5, shape2 = 1.5, scale = 10)
  expect_identical(tail_value_at_risk(burr, .9)$tail_value_at_risk, Inf)
  model <- collective_risk_spec(frequency_spec("poisson", lambda = 2),
                                severity = pareto)
  expect_identical(aggregate_moments(model, order = 1)$status, "infinite")

  # A grid whose model has no finite mean cannot certify its omitted tail.
  capped <- discretize_severity(pareto, step = 1, to = 200)
  grid <- aggregate_distribution(
    collective_risk_spec(frequency_spec("poisson", lambda = 2), severity = capped),
    method = "panjer", tol = 1e-6)
  expect_true(is.finite(tail_value_at_risk(grid, .99)$tail_value_at_risk))
  grid$model <- model
  expect_error(tail_value_at_risk(grid, .99), "unresolved upper tail")
  expect_error(stop_loss_premium(grid, 0), "uncomputed aggregate tail")
})
