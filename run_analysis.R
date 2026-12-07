# Run from the repository root.
library(data.table)
library(survival)
source("01_data_preparation.R")
source("02_models.R")
source("03_figures.R")

# Baseline covariates and stratification for the main models.
strata <- c("ageband", "gender", "imd_quintile", "region", "index_year")
adjust <- c("frailty_category", "cci_category", "prior_hospital_admission",
            "gp_contacts", "rural_urban")
# Index year accounts for a COVID indicator defined solely by calendar year.
ps_vars <- c(strata, adjust)

input <- Sys.getenv("CPRD_INPUT_DIR")
output <- Sys.getenv("CPRD_OUTPUT_DIR")
if (!nzchar(input) || !dir.exists(input) || !nzchar(output)) stop("Set approved input/output directories")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
read <- function(file, dates = character()) read_input(file.path(input, file), dates)
export <- function(x, name) write.csv(x, file.path(output, paste0(name, ".csv")), row.names = FALSE)

patients <- read("patients.csv", c("birth_date", "registration_start", "practice_uts",
  "registration_end", "practice_end", "carehome_date", "death_date"))
if (file.exists(file.path(input, "homecare.csv"))) {
  homecare <- read("homecare.csv", "event_date")
} else {
  homecare <- select_homecare(read("observations.csv", "event_date"),
                              read("homecare_codelist.csv"))
}
prescriptions <- read("prescriptions.csv", "issue_date")
products <- read("products.csv")
covariates <- read("covariates.csv")
events <- read("events.csv", "event_date")

d <- build_cohort(patients, homecare, as.Date("2015-01-01"), as.Date("2023-03-31"))
d <- count_medications(d, prescriptions, products)
d <- prepare_covariates(d, covariates)
d <- build_outcomes(d, events)
check_id(d)
export(data.frame(N = nrow(d), poly5 = sum(d$poly5), no_poly5 = sum(1 - d$poly5)), "cohort_counts")
if (nrow(d) != 82919L || sum(d$poly5) != 36939L) {
  warning("Cohort counts differ from manuscript; investigate before interpreting models")
}
# Baseline counts, with missing categories retained explicitly for reporting.
vars <- c("ageband", "gender", "frailty_category", "cci_category", "imd_quintile", "rural_urban", "region", "index_year", "prior_hospital_admission")
baseline <- do.call(rbind, lapply(vars, function(v) {
  t <- as.data.frame(table(category = d[[v]], poly5 = d$poly5, useNA = "ifany"))
  cbind(variable = v, t)
}))
export(baseline, "baseline_counts")

outcomes <- c("ade", "hosp", "compA", "compB", "compC", "compD")
counts <- do.call(rbind, lapply(c(90L, 730L), function(h) {
  do.call(rbind, lapply(c(outcomes, "death"), function(o) {
    x <- endpoint(d, o, h)
    data.frame(outcome = o, days = h, events = sum(x$event), N = nrow(x))
  }))
}))
export(counts, "event_counts")

fits <- setNames(lapply(outcomes, function(o) fit_cox(d, o, adjust, strata)), outcomes)
cox <- do.call(rbind, lapply(fits, `[[`, "result"))
export(cox, "cox")
for (o in outcomes) capture.output(fits[[o]]$ph, file = file.path(output, paste0("PH_", o, ".txt")))
landmarks <- do.call(rbind, lapply(c(30L, 90L), function(k) fit_cox(d, "death", adjust, strata, landmark = k)$result))
export(landmarks, "mortality_landmarks")
if (file.exists(file.path(input, "assessments.csv"))) {
  tv <- fit_time_updated(d, read("assessments.csv", "first_poly_date"), adjust, strata)
  export(tv, "mortality_time_updated")
} else message("Time-updated mortality skipped: validated assessment dates not supplied")

w <- make_weights(d, ps_vars)
export(balance_table(w$data, ps_vars), "covariate_balance")
export(data.frame(lower = w$limits[1], upper = w$limits[2]), "weight_limits")
export(weight_summary(w$data), "weight_diagnostics")
ors <- do.call(rbind, lapply(c(outcomes, "death"), function(o) fit_iptw(w$data, o)))
export(ors, "iptw")
export(threshold_models(d, adjust, strata), "thresholds")
components <- do.call(rbind, lapply(c("fall", "constipation", "incontinence"), function(o) fit_cox(d, o, adjust, strata)$result))
export(components, "ade_components")

save_forest(cox, "Adjusted HR (95% CI)", file.path(output, "cox_forest.pdf"))
save_forest(ors, "Weighted OR (95% CI)", file.path(output, "iptw_forest.pdf"))
capture.output(list(adjust = adjust, strata = strata,
                    ps_vars = ps_vars, window_policy = "recorded_event"),
               file = file.path(output, "model_specification.txt"))
capture.output(sessionInfo(), file = file.path(output, "sessionInfo.txt"))
