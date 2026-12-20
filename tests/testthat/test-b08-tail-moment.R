reference_compound_poisson <- function(lambda, values, probs, max_loss) {
  # Independent Panjer recursion for integer severities, run far into the tail.
  f <- numeric(max(values)); f[values] <- probs
  g <- numeric(max_loss + 1L); g[1L] <- exp(-lambda)
  for (s in seq_len(max_loss)) {
    j <- seq_len(min(s, length(f)))
    g[s + 1L] <- lambda / s * sum(j * f[j] * g[s - j + 1L])
  }
  list(loss = 0:max_loss, probability = g)
}

reference_tvar <- function(ref, p) {
  cum <- cumsum(ref$probability)
  v <- ref$loss[which(cum >= p)[1L]]
  above <- ref$loss > v
  (sum(ref$loss[above] * ref$probability[above]) +
     v * (sum(ref$probability[ref$loss <= v]) - p)) / (1 - p)
}

test_that("Panjer TVaR and stop-loss use the exact omitted-tail moment", {
  sev <- severity_spec("discrete", values = c(1, 2, 3), probs = c(.5, .3, .2))
  model <- collective_risk_spec(frequency_spec("poisson", lambda = 4),
                                severity = sev)
  grid <- aggregate_distribution(model, method = "panjer", tol = 1e-6)
  expect_gt(grid$tail_probability, 0)

  ref <- reference_compound_poisson(4, 1:3, c(.5, .3, .2), 400)
  for (p in c(.9, .95, .99)) {
    expect_equal(tail_value_at_risk(grid, p)$tail_value_at_risk,
                 reference_tvar(ref, p), tolerance = 1e-9)
  }
  for (d in c(0, 5, 10)) {
    expect_equal(stop_loss_premium(grid, d)$premium,
                 sum(pmax(ref$loss - d, 0) * ref$probability), tolerance = 1e-9)
  }
  expect_equal(stop_loss_premium(grid, 0)$premium, 4 * 1.7, tolerance = 1e-12)
  expect_identical(tail_value_at_risk(grid, .95)$method,
                   "aggregate_grid_exact_tail_moment")
})

test_that("stop-loss above the retained grid still refuses the tail", {
  sev <- severity_spec("discrete", values = 1:2, probs = c(.6, .4))
  grid <- aggregate_distribution(
    collective_risk_spec(frequency_spec("poisson", lambda = 2), severity = sev),
    method = "panjer", tol = 1e-4)
  expect_error(stop_loss_premium(grid, max(grid$grid$loss) + 1),
               "uncomputed aggregate tail")
})
