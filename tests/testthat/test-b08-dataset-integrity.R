# Integrity of the international and illustrative mortality datasets against
# their documented construction (0.2.2 audit). The UN values themselves were
# checked offline against wpp2024 1.1-3 (mx1dt); these tests pin the
# documented derivations so that a damaged rebuild cannot pass unnoticed.

test_that("world samples follow their documented mx -> qx -> lx construction", {
  for (name in c("mortality_world_sample_2015_2023",
                 "mortality_world_sample_2023")) {
    w <- as.data.frame(get(name))
    last <- w$x == 100L
    expect_true(all(w$mx > 0 & is.finite(w$mx)), info = name)
    # q = m / (1 + 0.5 m) below the closing age, q = 1 at the closing age.
    expect_equal(w$qx[!last], w$mx[!last] / (1 + 0.5 * w$mx[!last]),
                 tolerance = 1e-14, info = name)
    expect_true(all(w$qx[last] == 1 & w$px[last] == 0), info = name)
    expect_equal(w$px, 1 - w$qx, tolerance = 1e-15, info = name)
    by <- intersect(c("country_code", "year", "sex"), names(w))
    groups <- split(w, w[by], drop = TRUE)
    err <- vapply(groups, function(g) {
      g <- g[order(g$x), ]
      n <- nrow(g)
      if (!identical(g$x, 0:100) || !identical(g$lx[1L], 1e5)) return(Inf)
      max(abs(g$lx[-1L] - g$lx[-n] * g$px[-n]), abs(g$dx - g$lx * g$qx)) / 1e5
    }, numeric(1))
    expect_lt(max(err), 1e-12)
  }
})

test_that("the 2023 world sample is the 2023 slice of the panel", {
  panel <- as.data.frame(mortality_world_sample_2015_2023)
  slice <- panel[panel$year == 2023L, setdiff(names(panel), "pandemic_period")]
  rownames(slice) <- NULL
  single <- as.data.frame(mortality_world_sample_2023)
  expect_identical(names(slice), names(single))
  key <- function(d) order(d$country_code, d$sex, d$x)
  expect_identical(slice[key(slice), ], single[key(single), ],
                   ignore_attr = TRUE)
  expect_setequal(unique(panel$year), 2015:2023)
})

test_that("soa08lt reproduces the Makeham law of the Illustrative Life Table", {
  # Bowers et al. Illustrative Life Table: mu = A + B c^x for ages >= 13,
  # A = 0.0007, B = 5e-5, c = 10^0.04; values are published rounded.
  lt <- as.data.frame(soa08lt)
  x <- lt$x
  A <- 0.0007; B <- 5e-5; cc <- 10^0.04
  q <- 1 - exp(-A - B * cc^x * (cc - 1) / log(cc))
  k <- x >= 13 & x < max(x)
  expect_lt(max(abs(q[k] / lt$qx[k] - 1)), 1e-6)
  expect_identical(lt$lx[1L], 1e5)
  expect_equal(lt$lx[-1L], lt$lx[-nrow(lt)] * lt$px[-nrow(lt)],
               tolerance = 1e-12)
  expect_identical(utils::tail(lt$px, 1L), 0)
  # Published reference values at 6%: a-due(65) = 9.8969, A(65) = 0.4398.
  expect_equal(annuity_x(soa08lt, 65, 0.06, timing = "due"), 9.8969,
               tolerance = 1e-5)
  expect_equal(insurance_x(soa08lt, 65, 0.06), 0.4398, tolerance = 1e-4)
})
