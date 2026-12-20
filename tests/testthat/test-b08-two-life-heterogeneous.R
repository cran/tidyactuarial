# Two-life valuation with different ages, heterogeneous tables and terminal
# closure declared by qx = 1 (or px = 0) with positive terminal lx (0.2.2).
#
# The reference is an independent ledger built from the lx columns alone,
# with the declared closure written as l(omega + 1) = 0.

closure_ledger <- function(lx_x, lx_y, i) {
  v <- 1 / (1 + i)
  sx <- c(lx_x, 0) / lx_x[1L]
  sy <- c(lx_y, 0) / lx_y[1L]
  H <- max(length(sx), length(sy))
  sx <- c(sx, rep(0, H - length(sx)))
  sy <- c(sy, rep(0, H - length(sy)))
  out <- list()
  for (status in c("joint", "last")) {
    s <- if (status == "joint") sx * sy else sx + sy - sx * sy
    t <- 0:(H - 1L)
    out[[status]] <- list(
      due = sum(v^t * s),
      immediate = sum(v^t[-1L] * s[-1L]),
      insurance = sum(v^(t[-H] + 1) * (s[-H] - s[-1L]))
    )
  }
  out
}

closed_table <- function(x, lx, column = c("qx", "px", "both")) {
  column <- match.arg(column)
  n <- length(lx)
  qx <- c(1 - lx[-1L] / lx[-n], 1)
  out <- data.frame(x = x, lx = lx)
  if (column %in% c("qx", "both")) out$qx <- qx
  if (column %in% c("px", "both")) out$px <- 1 - qx
  out
}

lx_a <- c(1000, 950, 880, 760, 600, 400, 210, 80)        # ages 60-67, q67 = 1
lx_b <- c(5000, 4900, 4700, 4400, 3900, 3000, 1800)     # ages 70-76, q76 = 1

test_that("different ages on heterogeneous qx = 1 tables match the ledger", {
  A <- closed_table(60:67, lx_a, "qx")
  B <- closed_table(70:76, lx_b, "qx")
  i <- 0.05
  d <- i / (1 + i)
  for (x in c(60, 62, 65)) for (y in c(70, 73, 76)) {
    ref <- closure_ledger(lx_a[(x - 59):8], lx_b[(y - 69):7], i)
    for (status in c("joint", "last")) {
      a_due <- annuity_xy(list(A, B), x = x, y = y, i = i, timing = "due",
                          status = status)
      a_imm <- annuity_xy(list(A, B), x = x, y = y, i = i,
                          timing = "immediate", status = status)
      ins <- insurance_xy(list(A, B), x = x, y = y, i = i, status = status)
      expect_equal(a_due, ref[[status]]$due, tolerance = 1e-12)
      expect_equal(a_imm, ref[[status]]$immediate, tolerance = 1e-12)
      expect_equal(ins, ref[[status]]$insurance, tolerance = 1e-12)
      # Whole-life identities A = 1 - d a-due and a-due = 1 + a-immediate.
      expect_equal(ins, 1 - d * a_due, tolerance = 1e-12)
      expect_equal(a_due, 1 + a_imm, tolerance = 1e-12)
      expect_equal(premium_xy(list(A, B), x = x, y = y, i = i, status = status),
                   ref[[status]]$insurance / ref[[status]]$due,
                   tolerance = 1e-12)
    }
  }
})

test_that("an annuity-due at the terminal age pays its first payment", {
  # Before 0.2.2 annuity_xy() returned 0 here although both lives are alive.
  A <- closed_table(60:67, lx_a, "qx")
  B <- closed_table(70:76, lx_b, "qx")
  i <- 0.05
  expect_equal(annuity_xy(list(A, B), 66, 76, i, timing = "due"), 1)
  expect_equal(annuity_xy(list(A, B), 66, 76, i, timing = "immediate"), 0)
  expect_equal(insurance_xy(list(A, B), 66, 76, i), 1 / (1 + i))
  expect_equal(premium_xy(list(A, B), 66, 76, i), 1 / (1 + i))
  # Last survivor: x lives one more year with p = 80 / 210.
  expect_equal(annuity_xy(list(A, B), 66, 76, i, timing = "due", status = "last"),
               1 + (80 / 210) / (1 + i), tolerance = 1e-14)
})

test_that("qx = 1, px = 0 and an explicit lx = 0 row are the same closure", {
  i <- 0.04
  explicit <- list(data.frame(x = 60:68, lx = c(lx_a, 0)),
                   data.frame(x = 70:77, lx = c(lx_b, 0)))
  for (column in c("qx", "px", "both")) {
    tables <- list(closed_table(60:67, lx_a, column),
                   closed_table(70:76, lx_b, column))
    for (status in c("joint", "last")) {
      expect_equal(annuity_xy(tables, 61, 72, i, timing = "due", status = status),
                   annuity_xy(explicit, 61, 72, i, timing = "due", status = status),
                   tolerance = 1e-14)
      expect_equal(annuity_xy(tables, 61, 72, i, timing = "due", status = status,
                              k = 4),
                   annuity_xy(explicit, 61, 72, i, timing = "due", status = status,
                              k = 4), tolerance = 1e-14)
      expect_equal(insurance_xy(tables, 61, 72, i, status = status),
                   insurance_xy(explicit, 61, 72, i, status = status),
                   tolerance = 1e-14)
      expect_equal(premium_xy(tables, 61, 72, i, status = status),
                   premium_xy(explicit, 61, 72, i, status = status),
                   tolerance = 1e-14)
    }
    expect_equal(reserve_xy(tables, 61, 72, i, status = "joint", output = "value"),
                 reserve_xy(explicit, 61, 72, i, status = "joint", output = "value"),
                 tolerance = 1e-14)
  }
})

test_that("joint reserves follow the annual recursion to the terminal year", {
  A <- closed_table(60:67, lx_a, "qx")
  B <- closed_table(70:76, lx_b, "qx")
  i <- 0.05
  P <- premium_xy(list(A, B), 60, 70, i)
  V <- reserve_xy(list(A, B), 60, 70, i, output = "value")
  expect_length(V, 8L)
  expect_equal(unname(V[1L]), 0, tolerance = 1e-12)
  sx <- c(lx_a, 0) / lx_a[1L]
  sy <- c(lx_b, 0, 0) / lx_b[1L]
  s <- sx * sy
  for (t in 0:6) {
    p <- s[t + 2L] / s[t + 1L]
    # (tV + P)(1 + i) = q + p * (t+1)V, conditional on both lives alive.
    expect_equal((unname(V[t + 1L]) + P) * (1 + i),
                 (1 - p) + p * unname(V[t + 2L]), tolerance = 1e-12)
  }
  # In the terminal year death is certain: 6V = v - P (it was 0 before 0.2.2).
  expect_equal(unname(V[7L]), 1 / (1 + i) - P, tolerance = 1e-12)
  expect_equal(unname(V[8L]), 0)
})

test_that("a closed lifetable() and soa08lt combine at different ages", {
  lt <- lifetable(x = 60:70,
                  lx = 1e5 * exp(-0.02 * (exp(0.1 * (0:10)) - 1)))
  expect_equal(utils::tail(lt$qx, 1L), 1)
  expect_gt(utils::tail(lt$lx, 1L), 0)
  i <- 0.04
  d <- i / (1 + i)
  for (status in c("joint", "last")) {
    for (ages in list(c(62, 75), c(70, 60), c(60, 100))) {
      a <- annuity_xy(list(lt, soa08lt), ages[1L], ages[2L], i, timing = "due",
                      status = status)
      A <- insurance_xy(list(lt, soa08lt), ages[1L], ages[2L], i, status = status)
      expect_equal(A, 1 - d * a, tolerance = 1e-12)
    }
  }
  # Order of the lives does not matter for symmetric statuses.
  expect_equal(annuity_xy(list(lt, soa08lt), 62, 75, i, timing = "due"),
               annuity_xy(list(soa08lt, lt), 75, 62, i, timing = "due"),
               tolerance = 1e-14)
  expect_equal(insurance_xy(list(lt, soa08lt), 62, 75, i, status = "last"),
               insurance_xy(list(soa08lt, lt), 75, 62, i, status = "last"),
               tolerance = 1e-14)
})

test_that("last survivor with a life certain to die reduces to single life", {
  A <- closed_table(60:67, lx_a, "qx")
  dead <- data.frame(x = 70:71, lx = c(10, 0))
  i <- 0.05
  expect_equal(annuity_xy(list(A, dead), 60, 70, i, timing = "due",
                          status = "last"),
               annuity_x(A, 60, i, timing = "due"), tolerance = 1e-12)
  expect_equal(insurance_xy(list(A, dead), 60, 70, i, status = "last"),
               insurance_x(A, 60, i), tolerance = 1e-12)
})

test_that("an open marginal still limits whole-life valuations", {
  A <- closed_table(60:67, lx_a, "qx")
  open <- data.frame(x = 70:80, lx = seq(5000, 3000, length.out = 11))
  i <- 0.05
  # Joint status is complete: the closed life is extinct within the horizon.
  ref <- closure_ledger(lx_a, open$lx, i)$joint
  expect_equal(insurance_xy(list(A, open), 60, 70, i), ref$insurance,
               tolerance = 1e-12)
  expect_equal(annuity_xy(list(A, open), 60, 70, i, timing = "due"), ref$due,
               tolerance = 1e-12)
  # Last survivor would need the open life beyond its table.
  expect_error(insurance_xy(list(A, open), 60, 70, i, status = "last"),
               "extinction")
  # Without px or qx the final row closes nothing.
  bare <- data.frame(x = 60:67, lx = lx_a)
  expect_error(insurance_xy(list(bare, bare), 60, 60, i), "extinction")
})
