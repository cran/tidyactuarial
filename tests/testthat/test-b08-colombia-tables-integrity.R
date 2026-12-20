test_that("every Colombian table is a complete, consistent annual life table", {
  d <- as.data.frame(mortality_colombia_tables)
  keys <- unique(d[c("table_id", "sex")])
  expect_setequal(unique(d$table_id), c("RV08_Rentistas_2005_2008",
                                        "Asegurados_1998_2003", "BEPS_2014"))
  for (k in seq_len(nrow(keys))) {
    s <- d[d$table_id == keys$table_id[k] & d$sex == keys$sex[k], ]
    s <- s[order(s$x), ]
    label <- paste(keys$table_id[k], keys$sex[k])
    expect_true(all(diff(s$x) == 1), info = label)
    expect_gte(nrow(s), 80)
    expect_true(all(diff(s$lx) <= 0), info = label)
    expect_true(all(s$qx > 0 & s$qx <= 1), info = label)
    expect_equal(s$px, 1 - s$qx, tolerance = 1e-6, info = label)
    # Published qx agree with survivor ratios wherever lx is not tiny.
    j <- which(head(s$lx, -1) >= 10000)
    expect_lt(max(abs(s$qx[j] - (1 - s$lx[j + 1] / s$lx[j]))), 5e-4)
    expect_true(all(diff(s$qx[s$x >= 40]) > -1e-3), info = label)
  }
})
