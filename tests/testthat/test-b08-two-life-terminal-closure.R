test_that("two-life whole-life insurance accepts a table closed by p = 0", {
  lt <- soa08lt
  i <- 0.06
  d <- i / (1 + i)
  for (status in c("joint", "last")) {
    a <- annuity_xy(lt, x = 65, y = 65, i = i, timing = "due", status = status)
    A <- insurance_xy(lt, x = 65, y = 65, i = i, status = status)
    # Whole-life identity A = 1 - d * a-due.
    expect_equal(A, 1 - d * a, tolerance = 1e-12)
    expect_equal(premium_xy(lt, x = 65, y = 65, i = i, status = status), A / a,
                 tolerance = 1e-12)
    expect_equal(unname(reserve_xy(lt, x = 65, y = 65, i = i, status = status,
                                   t = 0, output = "value")), 0, tolerance = 1e-12)
  }
})

test_that("two-life closure agrees with single-life closure for identical lives", {
  # With y = x and one life certain to die first, last-survivor of a table with
  # itself must exceed the single life; with x and an extinct table both agree.
  lt <- data.frame(x = 60:63, lx = c(100, 70, 30, 10), px = c(.7, 3 / 7, 1 / 3, 0))
  dead <- data.frame(x = 60:63, lx = c(100, 0, 0, 0))
  expect_equal(insurance_xy(list(lt, dead), 60, 60, 0.05, status = "last"),
               insurance_x(lt, x = 60, i = 0.05), tolerance = 1e-12)
  expect_equal(insurance_xy(lifetable(x = 60:63, lx = c(100, 70, 30, 10)),
                            60, 60, 0.05, status = "joint"),
               insurance_xy(lt, 60, 60, 0.05, status = "joint"), tolerance = 1e-12)
})

test_that("a bare open lx column still refuses whole-life valuation", {
  open <- data.frame(x = 60:62, lx = c(100, 80, 60))
  expect_error(insurance_xy(open, 60, 60, 0.05), "extinction")
})
