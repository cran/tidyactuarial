#' Tail Value at Risk (Expected Shortfall)
#'
#' Calculates TVaR_p(X) = [E(X 1(X > v)) + v(F(v) - p)] / (1-p), where
#' v = VaR_p(X). This correctly allocates only the necessary fraction of
#' a probability atom at v to the upper tail.
#'
#' @param x Finite nonnegative losses, a tibble of simulations, a supported
#'   severity specification, or an aggregate-distribution result.
#' @param level Probabilities strictly between zero and one.
#' @param value Optional loss column name for data frames.
#' @return A tibble with `level`, `tail_value_at_risk`, and `method`.
#' @details An aggregate distribution with unresolved probability mass cannot
#'   yield exact TVaR, even when its VaR is known: the missing loss
#'   expectation is not assumed to be zero. For Panjer and convolution grids
#'   the omitted tail's first moment is recovered exactly as
#'   E[S] - sum(s f(s)), with E[S] from the model, so TVaR is exact whenever
#'   VaR lies on the retained grid. That subtraction carries a rounding
#'   error of order sqrt(n) * eps * E[S] on an n-point grid, which does not
#'   shrink with the tail; a level whose TVaR it would perturb by more than
#'   a relative 1e-6 is refused. Finite masses are evaluated in the
#'   equivalent form v + E[(X-v)+]/(1-p), which avoids cancellation in
#'   F(v) - p at extreme levels. For continuous severity families
#'   with implemented stop-loss formulas, TVaR = VaR + E[(X-VaR)+]/(1-p).
#' @examples
#' tail_value_at_risk(c(0, 100, 100, 300), level = c(0.5, 0.9))
#' tail_value_at_risk(severity_spec("exponential", rate = 0.01), level = 0.95)
#' @export
tail_value_at_risk <- function(x, level = 0.95, value = NULL) {
  level <- .risk_validate_levels(level)
  if (inherits(x, "tidyact_severity_spec") &&
      !x$dist %in% c("discrete", "empirical", "degenerate")) {
    if (!is.null(value)) stop("`value` only selects a data-frame column.",
                              call. = FALSE)
    v <- .risk_exact_quantile(x, level)
    stop_loss <- stop_loss_premium(x, retention = v)
    tvar <- v + stop_loss$premium / (1 - level)
    method <- stop_loss$method[1L]
  } else {
    masses <- .risk_masses(x, value)
    tail_moment <- NULL
    if (masses$tail > 0) {
      tail_moment <- .risk_tail_moment(x, masses)
      if (is.null(tail_moment)) {
        stop("TVaR is unavailable: the aggregate distribution has an unresolved upper tail.",
             call. = FALSE)
      }
    }
    v <- .risk_discrete_var(masses, level)
    # Acerbi-Tasche form TVaR = v + E[(S - v)+] / (1 - p): algebraically the
    # same as the definition above, without the cancellation in F(v) - p.
    tvar <- vapply(seq_along(level), function(k) {
      excess <- .risk_excess(masses, tail_moment, v[k])
      out <- v[k] + excess$value / (1 - level[k])
      if (excess$error / (1 - level[k]) > .risk_tail_rel_tol * out) {
        stop("TVaR at level ", format(level[k], digits = 15),
             " cannot be certified: rounding error in the omitted-tail ",
             "moment exceeds a relative 1e-6 at this level.", call. = FALSE)
      }
      out
    }, numeric(1))
    method <- if (masses$tail > 0) "aggregate_grid_exact_tail_moment" else
      masses$method
  }
  tibble::tibble(level = level, tail_value_at_risk = tvar,
                 method = rep(method, length(level)))
}
