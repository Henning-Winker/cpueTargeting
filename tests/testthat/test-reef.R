test_that("floss_effort gives FLOSS reef shapes", {
  e <- floss_effort()
  expect_equal(dim(e), c(57L, 3L))
  expect_equal(colnames(e), c("trap", "handline", "gillnet"))
  # gillnet rises late, handline peaks and is cut back
  expect_gt(e["2025", "gillnet"], e["1990", "gillnet"])
  expect_lt(e["2025", "handline"], max(e[, "handline"]))
})

test_that("reef logbook: effort by gear, ranges and landing-site loyalty", {
  s <- reef_logbook_settings(trips = floss_effort(years = 2001:2010, scale = c(trap = 60, handline = 40, gillnet = 50)))
  sim <- simulate_logbook(s, seed = 2, plots = FALSE)
  expect_setequal(unique(sim$trips$vessel_type), c("trap", "handline", "gillnet"))
  # every type fishes only its own gear
  expect_true(all(sim$trips$tactic[sim$trips$vessel_type == "trap"] == "Trap"))
  expect_true(all(sim$trips$tactic[sim$trips$vessel_type == "gillnet"] == "Gillnet"))
  # gillnetters leave their home site most often and fish furthest
  away <- tapply(sim$trips$site != sim$trips$home_site, sim$trips$vessel_type, mean)
  expect_gt(away[["gillnet"]], away[["trap"]])
  d <- tapply(sim$trips$distance, sim$trips$vessel_type, stats::median)
  expect_gt(d[["gillnet"]], d[["trap"]])
  inp <- reef_mmsy_inputs(sim, final = 3)
  expect_true(all(c("cells", "distribution", "metiers", "sites", "fleet", "status") %in% names(inp)))
  expect_equal(nrow(inp$distribution), nrow(inp$cells))
})

test_that("site loyalty 1 keeps every trip at its home site", {
  s <- reef_logbook_settings(trips = floss_effort(years = 2001:2006, scale = c(trap = 40, handline = 30, gillnet = 30)),
                             site_loyalty = c(trap = 1, handline = 1, gillnet = 1))
  sim <- simulate_logbook(s, seed = 3, plots = FALSE)
  expect_true(all(sim$trips$site == sim$trips$home_site))
})

test_that("range expansion moves hook and line deeper; efficiency trend is accepted", {
  yrs <- 2001:2010
  trips <- floss_effort(years = yrs, scale = c(trap = 40, handline = 60, gillnet = 40))
  s <- reef_logbook_settings(trips = trips,
                             expansion = list(handline = list(start = 2, from = 2002, to = 2008)),
                             efficiency = list(gillnet = list(end = 1.5, from = 2001, to = 2010)))
  expect_true(is.matrix(s$landing$range))
  expect_equal(unname(s$landing$range["2001", "handline"]), 2)
  expect_equal(unname(s$landing$range["2010", "handline"]), 8)
  expect_equal(unname(s$efficiency_type["2010", "gillnet"]), 1.5)
  sim <- simulate_logbook(s, seed = 4, plots = FALSE)
  d <- tapply(sim$trips$distance[sim$trips$vessel_type == "handline"],
              sim$trips$year[sim$trips$vessel_type == "handline"], mean)
  expect_gt(d[["2010"]], d[["2001"]])
  expect_equal(reef_mmsy_inputs(sim, final = 2)$fleet$range_km[2], 16)
})

test_that("ramp_by_year holds, ramps and holds", {
  r <- ramp_by_year(2000:2004, start = c(a = 1), end = c(a = 3), from = 2001, to = 2003)
  expect_equal(as.numeric(r[, "a"]), c(1, 1, 2, 3, 3))
})
