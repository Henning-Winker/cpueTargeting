# Coral-reef multi-gear logbook (FLOSS reef example) ------------------------------------
# Traps, hook and line and gillnets with known effort histories by gear (FLOSS shapes),
# landing sites, gear-specific fishing ranges (expanding for hook and line and gillnets:
# a targeting effect) and landing-site loyalty. The same fishery
# is the reef_system() of mmsyFM. Worked example: vignettes/reef-example.Rmd.
#
# This script runs the replicates of Part 3 of the vignette: every species with its main
# gear(s), four models, seeds 1-10, years 1990-2025 (about 2 min per seed). Results go to
# rdata/reef_replicates.rds (or getOption("cpueTargeting.rdata")). Run from the package
# folder: source("inst/scripts/run_reef.R")

library(cpueTargeting)
rdata_dir <- getOption("cpueTargeting.rdata", "rdata")
dir.create(rdata_dir, showWarnings = FALSE, recursive = TRUE)

reef_cases <- data.frame(
  species = c("Siganus sutor", "Lethrinus mahsena", "Lethrinus mahsena", "Lutjanus bohar",
              "Carcharhinus melanopterus"),
  gear = c("trap", "handline", "gillnet", "handline", "gillnet"))

eval_seed <- function(seed, years = 1990:2025,
                      models = c("Base", "Covariates", "DPC+S", "Cluster+S")) {
  sim <- simulate_logbook(reef_logbook_settings(), seed = seed, plots = FALSE)
  lb <- merge(sim$logbook, sim$trips[c("trip", "vessel_type", "site")], by = "trip")
  out <- list()
  for (g in unique(reef_cases$gear)) {
    x <- cpue_data(lb[lb$vessel_type == g & lb$year %in% years & !is.na(lb$lon), ],
                   year = "year", species = "species", catch = "kg", effort = "hours",
                   id = "trip", vessel = "vessel", lon = "lon", lat = "lat",
                   covariates = c("month", "site"))
    x <- suppressWarnings(add_targeting(x))
    for (sp in reef_cases$species[reef_cases$gear == g]) {
      fit <- suppressWarnings(fit_cpue(x, species = sp, models = models,
                                       terms = c('s(month, bs = "cc", k = 6)', "site")))
      ix <- fit$indices[c("model", "year", "relative", "se_log")]
      nom <- fit$nominal
      nom_year <- if (!is.null(nom$year)) nom$year else sort(unique(ix$year))
      ix <- rbind(ix, data.frame(model = "Nominal", year = nom_year,
                                 relative = nom$nominal / mean(nom$nominal), se_log = NA))
      tru <- logbook_truth(sim, sp)
      ix$true <- tru$true[match(ix$year, tru$year)]
      ix$true_rel <- ix$true / mean(tru$true[tru$year %in% nom_year])
      ix$species <- sp; ix$gear <- g; ix$seed <- seed
      out[[paste(g, sp)]] <- ix
    }
  }
  do.call(rbind, out)
}

reps <- do.call(rbind, lapply(1:10, eval_seed))
saveRDS(reps, file.path(rdata_dir, "reef_replicates.rds"))

# Median RMSE of the log index by species, gear and model
reps$err <- log(reps$relative) - log(reps$true_rel)
rmse <- aggregate(err ~ species + gear + model + seed, reps, function(e) sqrt(mean(e^2)))
print(aggregate(err ~ species + gear + model, rmse, median))
