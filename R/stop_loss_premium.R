#' Net stop-loss premium
#'
#' Computes E[(X-d)+], the expected excess loss over retention d, with
#' no loading or discounting. This is a per-risk expectation for X.
#' Equivalently, the premium is the integral of the survival function
#' from the retention to infinity, provided the expectation is finite.
#'
#' @param x A nonnegative loss sample or simulation tibble, a supported
#'   severity specification, or an aggregate-distribution result.
#' @param retention Finite nonnegative retention amount(s).
#' @param value Optional name of a loss column when `x` is a data frame.
#' @return A tibble with `retention`, `premium`, and `method`.
#' @details Closed forms are available for exponential, gamma, lognormal,
#'   Weibull, and Pareto II severity. Burr XII, log-logistic, and bounded
#'   custom distributions with a survival provider use explicitly identified
#'   numerical integration of the survival function. Finite discrete models and observations
#'   are summed exactly over their mass distributions. For Panjer and
#'   convolution grids the omitted tail contributes exactly
#'   E[S] - sum(s f(s)) - d * P(S > L) when d does not exceed the largest
#'   retained loss L; otherwise a missing tail forbids an exact stop-loss
#'   expectation and no renormalization or zero assumption is made. The
#'   subtraction carries a rounding error of order sqrt(n) * eps * (E[S] + d)
#'   on an n-point grid; a premium it would perturb by more than a relative
#'   1e-6, typically for d at or near L, is refused. The Pareto II premium is infinite when shape <= 1.
#'   Per-loss exponential severities transformed by [apply_coverage()] use
#'   closed forms for ordinary and franchise deductibles, including unlimited
#'   coverage. This avoids numerical integration over very large limits.
#' @examples
#' stop_loss_premium(c(0, 100, 200, 500), retention = c(0, 150))
#' stop_loss_premium(severity_spec("exponential", rate = 0.01), retention = 50)
#' @export
stop_loss_premium <- function(x, retention = 0, value = NULL) {
  retention <- .risk_validate_retention(retention)
  if (inherits(x, "tidyact_severity_spec") &&
      !x$dist %in% c("discrete", "empirical", "degenerate")) {
    if (!is.null(value)) stop("`value` only selects a data-frame column.",
                              call. = FALSE)
    premium <- vapply(retention, function(d) .risk_stop_loss_exact(x, d),
                      numeric(1))
    method <- .risk_stop_loss_method(x)
  } else {
    masses <- .risk_masses(x, value)
    tail_moment <- NULL
    if (masses$tail > 0) {
      tail_moment <- .risk_tail_moment(x, masses)
      if (is.null(tail_moment) || any(retention > max(masses$loss))) {
        stop("The stop-loss premium is unavailable: uncomputed aggregate tail.",
             call. = FALSE)
      }
    }
    # Above the grid, E[(S-d) 1(S > L)] = tail moment - d * tail probability.
    premium <- vapply(retention, function(d) {
      excess <- .risk_excess(masses, tail_moment, d)
      if (excess$error > .risk_tail_rel_tol * excess$value) {
        stop("The stop-loss premium at retention ", format(d, digits = 15),
             " cannot be certified: rounding error in the omitted-tail ",
             "moment exceeds a relative 1e-6. Use a smaller `tol` in ",
             "aggregate_distribution() so the retention lies further ",
             "inside the grid.", call. = FALSE)
      }
      excess$value
    }, numeric(1))
    method <- if (masses$tail > 0) "aggregate_grid_exact_tail_moment" else
      masses$method
  }
  tibble::tibble(retention = retention, premium = premium,
                 method = rep(method, length(retention)))
}
