#' Effort histories by gear in the shape of FLOSS
#'
#' Up-down-constant effort trends as in FLOSS (`fudc`, after `FLRef::fudc()`),
#' with optional management multipliers from a given year. The defaults
#' reproduce the three fleets of the FLOSS reef example
#' (`inst/extdata/fishery/reef_3fleets.yaml` in FLOSS): traps stable from the
#' 1990s, linefish rising early and cut back from 1998, gillnets rising late
#' and also cut from 1998.
#'
#' For each gear the trend starts at `e0`, rises linearly to `fhi` at the
#' first break (a share of the period), moves linearly to `flo` at the second
#' break and stays there. Management multipliers apply from their year on and
#' accumulate.
#'
#' @param years Years.
#' @param trends Named list by gear of `e0`, `fhi`, `flo` and `breaks`
#'   (two shares of the period).
#' @param management Optional data frame with `gear`, `mult` and `from`.
#' @param scale Named vector of trips at a trend value of 1, by gear.
#' @return A years x gears matrix of trips (rounded), with the years as row
#'   names.
#' @seealso [reef_logbook_settings()]
#' @export
#' @examples
#' e <- floss_effort()
#' matplot(as.numeric(rownames(e)), e, type = "l", lty = 1, xlab = "Year", ylab = "Trips")
floss_effort <- function(years = 1969:2025,
                         trends = list(
                           trap = list(e0 = 0.05, fhi = 1.0, flo = 0.8, breaks = c(0.4, 0.6)),
                           handline = list(e0 = 0.05, fhi = 2.5, flo = 0.9, breaks = c(0.6, 0.8)),
                           gillnet = list(e0 = 0.05, fhi = 0.5, flo = 1.5, breaks = c(0.5, 0.8))),
                         management = data.frame(
                           gear = c("gillnet", "gillnet", "handline", "handline"),
                           mult = c(0.7071067812, 0.7071067812, 0.7416198487, 0.7416198487),
                           from = c(1998, 2002, 1998, 2002)),
                         scale = c(trap = 400, handline = 250, gillnet = 300)) {
  fudc <- function(x, tr) {
    n <- length(x)
    y0 <- x[1]
    y1 <- x[max(2, floor(n * tr$breaks[1]))]
    y2 <- x[min(n, max(ceiling(n * tr$breaks[2]), match(y1, x) + 1))]
    out <- rep(tr$e0, n)
    up <- x > y0 & x <= y1
    dn <- x > y1 & x <= y2
    out[up] <- (tr$fhi - tr$e0) / (y1 - y0) * (x[up] - y0) + tr$e0
    out[dn] <- tr$fhi - (tr$fhi - tr$flo) / (y2 - y1) * (x[dn] - y1)
    out[x > y2] <- tr$flo
    out
  }
  gears <- names(trends)
  e <- vapply(gears, function(g) fudc(years, trends[[g]]), numeric(length(years)))
  e <- matrix(e, length(years), length(gears), dimnames = list(years, gears))
  if (!is.null(management) && nrow(management)) {
    for (i in seq_len(nrow(management))) {
      g <- management$gear[i]
      if (g %in% gears) e[years >= management$from[i], g] <- e[years >= management$from[i], g] * management$mult[i]
    }
  }
  if (!all(gears %in% names(scale))) stop("`scale` needs a value for every gear.", call. = FALSE)
  round(sweep(e, 2, scale[gears], `*`))
}

#' Settings for a multi-gear reef logbook (FLOSS reef example)
#'
#' A coral-reef small-scale fishery with the four species and three gears of
#' the FLOSS reef example, for [simulate_logbook()]:
#'
#' * **Seabed.** A narrow shelf: lagoon and seagrass inshore (< 10 m), reef
#'   and reef edge (10-40 m) and reef slope and banks offshore, on a 30 x 40
#'   grid of 2 km cells (60 km offshore, 80 km of coast). Reef patches cover
#'   35% of the cells; the rest is sand and seagrass (`sediment`).
#' * **Species.** Whitespotted rabbitfish (*Siganus sutor*: lagoon and
#'   seagrass, fast), mahsena emperor (*Lethrinus mahsena*: broadest
#'   habitat), two-spot red snapper (*Lutjanus bohar*: reef slope and banks)
#'   and blacktip reef shark (*Carcharhinus melanopterus*: reef edge, very
#'   slow). B0 = K = 4 MSY / r, with the FLOSS MSY values (750, 1000, 600,
#'   75); r is indicative (fast, intermediate, low-intermediate, very low).
#' * **Gears (tactics).** `Trap`, `Line` (hook and line) and `Gillnet`, with
#'   the FLOSS relative catchability (`relq`) of each species by gear as gear
#'   selectivity, so the shark is gillnet and line by-catch.
#' * **Fleet.** One vessel type per gear (`trap`, `handline`, `gillnet`),
#'   loyal to its gear (loyalty 1): gear is a property of the vessel, and
#'   targeting happens within the gear, by where it fishes. Trips by year and
#'   gear are known (`trips_type`, from [floss_effort()]): traps stable,
#'   hook and line early, gillnets late.
#' * **Landing sites and range.** Eight sites along the coast (beaches,
#'   markets, jetties). Trap and handline canoes have short ranges and fish
#'   in front of their home site; gillnetters range widest and are the least
#'   loyal to their landing site (migrant netters follow fish along the
#'   coast).
#' * **Range expansion (targeting).** Hook and line doubles its range over
#'   1985-2010 (8 to 16 km), moving from the lagoon and reef onto the slope
#'   and the snapper; gillnets double theirs over 1995-2020 (15 to 30 km),
#'   reaching hotspots further along the coast. Catch composition within the
#'   gear shifts, and catch per trip rises without any change in the effort
#'   recorded.
#'
#' The catchability defaults are tuned for these ranges, site loyalties and
#' trips; after changing them, retune with [tune_logbook_q()] (start from
#' `q_species = NULL`) if the depletion should stay the same.
#'
#' Prices are constant by default, so targeting follows abundance within
#' each gear; give `price` (years x species) to emulate market-driven
#' targeting, e.g. an export premium for snapper.
#'
#' @param q Catchability scale per set.
#' @param q_species Multipliers of each species' catchability (all gears).
#'   The defaults were tuned with [tune_logbook_q()] (seed 1) to a mean
#'   B/B0 over 2016-2025 of 0.35 (rabbitfish), 0.30 (emperor), 0.40
#'   (snapper) and 0.25 (shark), indicative values for the FLOSS reef
#'   reference scenario, with the default range expansion; `NULL` for the
#'   untuned gear selectivity.
#' @param range Range by vessel type, in cells of 2 km: the final range when
#'   `expansion` is given.
#' @param expansion Range expansion over time (`NULL` for none): a named list
#'   by vessel type of `start` (range at the start, cells), `from` and `to`
#'   (years over which it grows linearly to `range`). The default lets hook
#'   and line double its range over 1985-2010 (onto the slope and the
#'   snapper) and gillnets over 1995-2020 (hotspots further along the coast):
#'   a shift in catch composition within the gear (targeting) and a hidden
#'   increase in fishing power, with the 2025 ranges unchanged.
#' @param efficiency Optional hidden increase in catchability by gear, a
#'   named list by vessel type of `end` (multiplier reached), `from` and `to`
#'   (years), passed to `settings$efficiency_type`. Not identifiable from the
#'   logbook (see [simulate_logbook()]); `NULL` (default) for none.
#' @param site_loyalty Share of trips from the home landing site, by type.
#' @param trips Trips by year and type, as from [floss_effort()].
#' @param price Optional years x species price matrix.
#' @return Settings for [simulate_logbook()].
#' @seealso [floss_effort()], [tune_logbook_q()], [reef_mmsy_tables()]
#' @export
#' @examples
#' \dontrun{
#' s <- reef_logbook_settings()
#' sim <- simulate_logbook(s, seed = 1)
#' sim$Plots$density
#' plot_landing_sites(sim)
#' }
reef_logbook_settings <- function(q = 0.1, q_species = c(7.11, 2.90, 3.23, 1.02),
                                  range = c(trap = 4, handline = 8, gillnet = 15),
                                  site_loyalty = c(trap = 0.95, handline = 0.9, gillnet = 0.6),
                                  expansion = list(handline = list(start = 4, from = 1985, to = 2010),
                                                   gillnet = list(start = 7.5, from = 1995, to = 2020)),
                                  efficiency = NULL,
                                  trips = floss_effort(),
                                  price = NULL) {
  msy <- c(750, 1000, 600, 75)
  r <- c(1.0, 0.5, 0.4, 0.1)
  species <- data.frame(
    species = c("Siganus sutor", "Lethrinus mahsena", "Lutjanus bohar",
                "Carcharhinus melanopterus"),
    group = "demersal",
    habitat = c("lagoon and seagrass", "reef, seagrass, sand and banks",
                "reef slope and banks", "reef edge"),
    depth_mu = c(5, 20, 50, 12),
    depth_cv = c(0.6, 0.9, 0.5, 0.8),
    reef = c(1, 1, 1, 1),
    sediment = c(0.7, 0.8, 0.1, 0.4),
    sst_mu = NA_real_, sst_sd = NA_real_,
    season_amp = 0, season_peak = 1,
    dispersal = c(0.5, 0.8, 0.8, 1.5),
    B0 = 4 * msy / r,
    r = r,
    B_start = 1,
    price = c(3, 6, 7, 5),
    stringsAsFactors = FALSE)
  # FLOSS relq (relative catchability by gear) as gear selectivity
  tactics <- rbind(
    Trap    = c(0.58, 0.30, 0.10, 0.02),
    Line    = c(0.02, 1.00, 0.90, 0.40),
    Gillnet = c(0.18, 1.20, 0.70, 1.40))
  colnames(tactics) <- species$species
  if (!is.null(q_species)) {
    if (length(q_species) != nrow(species)) stop("`q_species` needs one value per species.", call. = FALSE)
    tactics <- sweep(tactics, 2, as.numeric(q_species), `*`)
  }
  ny <- nrow(trips)
  years <- as.numeric(rownames(trips))
  if (is.null(price)) price <- matrix(species$price, ny, nrow(species), byrow = TRUE)
  types <- c(trap = 30, handline = 25, gillnet = 15)
  rng <- range[names(types)]
  if (!is.null(expansion)) {
    rng <- ramp_by_year(years, start = rng, end = rng)
    for (ty in names(expansion)) {
      e <- expansion[[ty]]
      rng[, ty] <- ramp_by_year(years, start = c(x = e$start), end = c(x = range[[ty]]),
                                from = e$from, to = e$to)[, 1]
    }
  }
  eff <- NULL
  if (!is.null(efficiency)) {
    eff <- ramp_by_year(years, start = stats::setNames(rep(1, length(types)), names(types)),
                        end = stats::setNames(rep(1, length(types)), names(types)))
    for (ty in names(efficiency)) {
      e <- efficiency[[ty]]
      eff[, ty] <- ramp_by_year(years, start = c(x = 1), end = c(x = e$end), from = e$from, to = e$to)[, 1]
    }
  }
  site_types <- c("Beach", "Market", "Jetty")
  mix <- rbind(Beach = c(3, 1, 0.5), Market = c(1, 2, 2), Jetty = c(1, 2, 1))
  colnames(mix) <- names(types)
  list(
    n_years = ny,
    start_year = years[1],
    grid = c(30, 40),
    shelf_depth = c(1, 200), shelf_power = 2,
    depth_sd = 4, depth_scale = 3,
    reef_share = 0.35, reef_scale = 2,
    species = species,
    tactics = tactics,
    q = q,
    price = price,
    vessel_types = types,
    home = list(trap = "Trap", handline = "Line", gillnet = "Gillnet"),
    loyalty = c(trap = 1, handline = 1, gillnet = 1),
    vessel_cv = 0.25,
    entry_share = 0.3, creep = 0.01, exit_share = 0.2,
    trips_type = trips,
    efficiency_type = eff,
    trips_cv = 0.15,
    effort_season_amp = 0.3,
    hours_mean = 6, hours_cv = 0.3,
    preference = 1.5,
    closure = NULL,
    shallow_depth = 10,
    logbook = list(obs_res = 2, origin = c(lon = 39.6, lat = -4.8), cell_size = 0.018,
                   missing_position = 0.02, two_sets = 0.2, switch_tactic = 0,
                   kg_trip = 15, round_to = 0.5, underreport = NULL,
                   synonyms = character(0), synonym_rate = 0),
    landing = list(
      sites = data.frame(site = sprintf("LS%d", 1:8), type = rep(site_types, length.out = 8),
                         x = 0.5, y = round(seq(3, 38, length.out = 8)),
                         stringsAsFactors = FALSE),
      site_mix = mix,
      range = rng,
      site_loyalty = site_loyalty[names(types)],
      range_shape = "decay",
      cell_km = 2,
      calendar = list(days_off = 5, depart = c(5, 7), speed_kmh = 10))
  )
}

#' Tune species catchability of the logbook simulator to target depletion
#'
#' Finds one multiplier per species on its catchability (all gears) so that
#' the mean true B/B0 over `years` hits `target`, keeping effort by gear as
#' it is. Uses the Schaefer equilibrium as a guide: B/B0 = 1 - F/r, so each
#' step multiplies a species' catchability by
#' ((1 - target) / (1 - achieved))^damp. Every run uses the same seed, but a
#' change in catchability changes the random path of the fleet, so B/B0
#' carries simulation noise of a few hundredths: `tol` should not be tighter
#' than that. The best iterate (smallest largest error) is returned.
#'
#' @param settings Settings for [simulate_logbook()], e.g. from
#'   [reef_logbook_settings()].
#' @param target Named or ordered vector of target B/B0 by species.
#' @param years Calendar years over which B/B0 is averaged.
#' @param seed Seed for every run.
#' @param n_iter Maximum iterations.
#' @param tol Tolerance on |B/B0 - target|.
#' @param damp Damping exponent.
#' @param verbose Print progress.
#' @return A list with `mult` (multipliers, to pass as `q_species` or to
#'   multiply into `settings$tactics`), `achieved`, `target` and `settings`
#'   (tuned).
#' @export
tune_logbook_q <- function(settings, target, years, seed = 1, n_iter = 10, tol = 0.03,
                           damp = 0.8, verbose = TRUE) {
  s <- merge_logbook_settings(settings)
  spn <- s$species$species
  target <- if (is.null(names(target))) stats::setNames(target, spn) else target[spn]
  mult <- stats::setNames(rep(1, length(spn)), spn)
  tac0 <- s$tactics
  best <- list(err = Inf)
  for (it in seq_len(n_iter)) {
    s$tactics <- sweep(tac0, 2, mult[colnames(tac0)], `*`)
    sim <- simulate_logbook(s, seed = seed, plots = FALSE)
    tr <- sim$truth
    b0 <- s$species$B0[match(as.character(tr$species), spn)]
    tr$dep <- tr$biomass / b0
    ach <- tapply(tr$dep[tr$year %in% years], as.character(tr$species[tr$year %in% years]), mean)[spn]
    if (verbose) {
      cat(sprintf("iter %d: %s\n", it, paste(sprintf("%s %.3f (x%.3f)", abbreviate(spn, 6),
                                                       ach, mult), collapse = ", ")))
    }
    err <- max(abs(ach - target), na.rm = TRUE)
    if (err < best$err) best <- list(err = err, mult = mult, ach = ach)
    if (err < tol) break
    step <- ((1 - target) / pmax(1 - ach, 1e-3))^damp
    step[is.na(target)] <- 1
    mult <- mult * pmin(pmax(step, 0.2), 5)
  }
  s$tactics <- sweep(tac0, 2, best$mult[colnames(tac0)], `*`)
  list(mult = best$mult, achieved = best$ach, target = target, settings = s)
}

#' Inputs for a multispecies fleet model (mmsyFM) from a logbook simulation
#'
#' Summarises a [simulate_logbook()] run with landing sites into the tables
#' that `mmsyFM::ms_landscape()` and `mmsyFM::ms_system()` need, so that a
#' strategic fleet model can be built on the same seabed, stocks, gears,
#' landing sites and ranges as the logbook (e.g. for the reef example of
#' [reef_logbook_settings()]):
#'
#' * `cells`: depth, substrate and area of every cell (area 1);
#' * `distribution`: each species' carrying capacity by cell (cells x
#'   species), for `ms_landscape(distribution = )`;
#' * `metiers`: gear x depth ground, with the depth limits of the ground,
#'   the gear's selectivity row (from the simulator's `tactics`), and the
#'   ground's position offshore (`x`, km; `y` = `NA`, a band along the coast)
#'   as the mean distance offshore of the trips that fished it; métiers with
#'   less than `min_share` of their gear's trips in the final years are
#'   dropped;
#' * `selectivity`: métiers x species;
#' * `sites`: landing sites (x, y in km) with the vessels of each type based
#'   there (a frame survey);
#' * `fleet`: by vessel type, vessels, trips in the final years (as days),
#'   range (km), site loyalty and home métiers;
#' * `status`: true B/B0 by species, mean over the final years.
#'
#' @param sim A [simulate_logbook()] run with landing sites.
#' @param grounds Upper depth limits (m) of the depth grounds, named; the
#'   last ground extends to the deepest cell.
#' @param final Number of final years for effort, métier use and status.
#' @param min_share Smallest share of a gear's trips for a métier to be kept.
#' @return A named list of data frames and matrices (see above).
#' @export
reef_mmsy_inputs <- function(sim, grounds = c(lagoon = 10, reef = 40, slope = Inf),
                             final = 5, min_share = 0.02) {
  if (is.null(sim$landings)) stop("`sim` needs landing sites (settings$landing).", call. = FALSE)
  s <- sim$settings
  km <- s$landing$cell_km
  spn <- s$species$species
  env <- sim$env
  lim <- c(0, grounds)
  gname <- names(grounds)
  cells <- data.frame(x_km = (env$x - 0.5) * km, y_km = (env$y - 0.5) * km,
                      depth = env$depth, substrate = env$substrate, area = 1)
  dist <- vapply(spn, function(sp) sim$density$density[sim$density$species == sp],
                 numeric(nrow(env)))
  colnames(dist) <- spn
  yrs <- sort(unique(sim$trips$year))
  last <- utils::tail(yrs, final)
  tr <- sim$trips[sim$trips$year %in% last, ]
  tr$ground <- gname[findInterval(tr$depth, lim, left.open = TRUE, rightmost.closed = TRUE)]
  tr$ground[is.na(tr$ground)] <- gname[1]
  tr$metier <- paste(tr$tactic, tr$ground, sep = "_")
  types <- names(s$vessel_types)
  met <- do.call(rbind, lapply(types, function(ty) {
    d <- tr[tr$vessel_type == ty, ]
    sh <- table(d$metier) / nrow(d)
    keep <- names(sh)[sh >= min_share]
    do.call(rbind, lapply(keep, function(m) {
      g <- sub(".*_", "", m)
      k <- match(g, gname)
      data.frame(metier = m, gear = d$tactic[d$metier == m][1], ground = g, vessel_type = ty,
                 depth_min = lim[k], depth_max = lim[k + 1],
                 x = mean((d$X[d$metier == m] - 0.5) * km), y = NA_real_,
                 share = as.numeric(sh[m]), stringsAsFactors = FALSE)
    }))
  }))
  met$depth_max[!is.finite(met$depth_max)] <- ceiling(max(env$depth)) + 1
  rownames(met) <- NULL
  sel <- s$tactics[met$gear, spn, drop = FALSE]
  sel <- sel / max(sel)
  rownames(sel) <- met$metier
  st <- s$landing$sites
  vs <- sim$vessels
  vs <- vs[vs$entry <= max(yrs) & vs$exit >= max(yrs), ]
  sites <- data.frame(site = st$site, type = st$type, x = 0, y = (st$y - 0.5) * km)
  for (ty in types) sites[[ty]] <- as.numeric(table(factor(vs$site[vs$vessel_type == ty], st$site)))
  fleet <- data.frame(
    segment = types,
    vessels = as.numeric(table(factor(vs$vessel_type, types))),
    days = as.numeric(table(factor(tr$vessel_type, types))) / length(last),
    range_km = as.numeric(if (is.matrix(s$landing$range)) s$landing$range[nrow(s$landing$range), types]
                          else s$landing$range[types]) * km,
    site_loyalty = if (is.null(s$landing$site_loyalty)) 1 else as.numeric(s$landing$site_loyalty[types]),
    home = vapply(types, function(ty) paste(met$metier[met$vessel_type == ty], collapse = ";"), ""),
    stringsAsFactors = FALSE)
  b <- sim$truth[sim$truth$year %in% last, ]
  dep <- tapply(b$biomass, as.character(b$species), mean)[spn] / s$species$B0
  status <- data.frame(species = spn, r = s$species$r, K = s$species$B0,
                       price = colMeans(as.matrix(sim$prices[sim$prices$year %in% last, spn, drop = FALSE])),
                       dep = as.numeric(dep), stringsAsFactors = FALSE)
  list(cells = cells, distribution = dist, metiers = met, selectivity = sel, sites = sites,
       fleet = fleet, status = status, years = last)
}

#' Linear ramp of a setting by year
#'
#' A years x names matrix that holds `start` until `from`, changes linearly
#' to `end` at `to` and holds it after: for a fishing range that expands
#' (`landing$range`) or a hidden efficiency trend (`efficiency_type`) in
#' [simulate_logbook()].
#'
#' @param years Calendar years (rows).
#' @param start,end Named vectors of the values at the start and the end.
#' @param from,to Years over which the value changes (default: the whole
#'   period).
#' @return A matrix with years as row names and `names(start)` as columns.
#' @export
#' @examples
#' ramp_by_year(1990:2000, start = c(handline = 4), end = c(handline = 8),
#'              from = 1992, to = 1998)
ramp_by_year <- function(years, start, end, from = min(years), to = max(years)) {
  if (!identical(names(start), names(end))) stop("`start` and `end` need the same names.", call. = FALSE)
  w <- pmin(pmax((years - from) / max(to - from, 1e-9), 0), 1)
  m <- outer(1 - w, start) + outer(w, end)
  dimnames(m) <- list(years, names(start))
  m
}
