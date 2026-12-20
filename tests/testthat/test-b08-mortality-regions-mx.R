test_that("mortality_regions_mx is complete and shares the areas of mortality_regions", {
  d <- as.data.frame(mortality_regions_mx)
  expect_equal(nrow(d), 95L * 2L * 3L * 101L)
  expect_setequal(unique(d$year), c(2019L, 2021L))
  expect_false(anyDuplicated(d[c("location_code", "year", "sex", "x")]) > 0)
  expect_true(all(is.finite(d$mx) & d$mx > 0))
  expect_identical(d$open_interval, d$x == 100L)
  r <- unique(as.data.frame(mortality_regions)[c("location_code", "location")])
  m <- unique(d[c("location_code", "location")])
  expect_equal(m[order(m$location_code), ], r[order(r$location_code), ],
               ignore_attr = TRUE)
})

test_that("rates build a usable life table with a visible pandemic dip", {
  col <- subset(mortality_regions_mx,
                location == "Colombia" & sex == "both" & x < 100)
  e0 <- vapply(c(2019L, 2021L), function(y) {
    z <- col[col$year == y, ]
    e_x(lifetable(x = z$x, mx = z$mx, radix = 1e5), x = 0)
  }, numeric(1))
  expect_gt(e0[1] - e0[2], 2)
})
