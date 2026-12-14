# Coral-reef multi-gear logbook (FLOSS reef example) ------------------------------------
# A training example: traps, hook and line and gillnets with known effort histories by
# gear (FLOSS shapes), landing sites, gear-specific fishing ranges and landing-site
# loyalty. The same fishery is the reef_system() of mmsyFM.
#
#   1. effort by gear and the seabed;
#   2. tune catchability to the depletion targets (B/B0, 2016-2025);
#   3. simulate, look at landing sites and ranges;
#   4. standardise CPUE of one species by gear, with and without targeting.

library(cpueTargeting)

# 1. effort by gear ------------------------------------------------------------------------
eff <- floss_effort()                   # trips by year and gear, FLOSS reef shapes
matplot(as.numeric(rownames(eff)), eff, type = "l", lty = 1, lwd = 2,
        xlab = "Year", ylab = "Trips", col = 1:3)
legend("topleft", colnames(eff), col = 1:3, lty = 1, bty = "n")

# 2. catchability ------------------------------------------------------------------------------
# The defaults are tuned to B/B0 2016-2025 of 0.35, 0.30, 0.40, 0.25 (rabbitfish, emperor,
# snapper, shark). To retune, e.g. after changing ranges or effort (about 2 min):
#   target <- c(`Siganus sutor` = 0.35, `Lethrinus mahsena` = 0.30, `Lutjanus bohar` = 0.40,
#               `Carcharhinus melanopterus` = 0.25)
#   tu <- tune_logbook_q(reef_logbook_settings(q_species = NULL), target, years = 2016:2025)
#   s <- tu$settings
s <- reef_logbook_settings()

# 3. simulate --------------------------------------------------------------------------------
sim <- simulate_logbook(s, seed = 1)
sim$Plots$density                       # where the four species live
plot_landing_sites(sim)                 # sites and where each gear fishes
plot_logbook_om(sim)

# landing-site loyalty: share of trips away from the home site, by gear
with(sim$trips, round(tapply(site != home_site, vessel_type, mean), 2))
# distance from the landing site (km), by gear: ranges trap < hook and line < gillnet
with(sim$trips, round(tapply(distance, vessel_type, quantile, c(0.5, 0.9)), 1))

# 4. CPUE by gear --------------------------------------------------------------------------
# The logbook reports trips, not tactics; here the gear is known from the vessel.
lb <- merge(sim$logbook, sim$trips[c("trip", "vessel_type", "site")], by = "trip")
lb$gear <- lb$vessel_type
hl <- subset(lb, gear == "handline" & year >= 1995)
x <- cpue_data(hl, year = "year", species = "species", catch = "kg", effort = "hours",
               id = "trip", vessel = "vessel", lon = "lon", lat = "lat",
               covariates = c("month", "site"))
x <- add_targeting(x)
fit <- fit_cpue(x, species = "Lutjanus bohar", terms = c('s(month, bs = "cc", k = 6)', "site"))
plot_index(fit, true = logbook_truth(sim, "Lutjanus bohar"))
