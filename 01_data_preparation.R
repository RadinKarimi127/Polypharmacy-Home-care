# Cohort, baseline prescribing and clinical outcomes.

require_columns <- function(x, columns) {
  missing <- setdiff(columns, names(x))
  if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
}

check_id <- function(x) {
  require_columns(x, "patid")
  if (anyNA(x$patid) || any(x$patid == "") || anyDuplicated(x$patid)) stop("Invalid patient key")
}

read_input <- function(file, dates = character()) {
  x <- read.csv(file, colClasses = "character", na.strings = c("", "NA"))
  require_columns(x, dates)
  for (v in dates) x[[v]] <- as.Date(x[[v]])
  x
}

binary <- function(x) {
  x <- as.character(x)
  if (any(!is.na(x) & !x %in% c("0", "1"))) stop("Expected 0/1 coding")
  as.integer(x)
}

min_date <- function(...) {
  values <- lapply(list(...), as.numeric)
  x <- do.call(pmin, c(values, na.rm = TRUE))
  as.Date(x, origin = "1970-01-01")
}

max_date <- function(...) {
  values <- lapply(list(...), as.numeric)
  x <- do.call(pmax, c(values, na.rm = TRUE))
  as.Date(x, origin = "1970-01-01")
}

build_cohort <- function(patients, homecare, study_start, study_end) {
  check_id(patients)
  require_columns(patients, c("birth_date", "registration_start", "practice_uts",
    "registration_end", "practice_end", "carehome_date", "death_date", "eligible"))
  require_columns(homecare, c("patid", "event_date"))

  # First qualifying recorded home-care event within the study period.
  h <- subset(homecare, !is.na(event_date) & event_date >= study_start & event_date <= study_end)
  h <- h[order(h$event_date), ]
  h <- h[!duplicated(h$patid), c("patid", "event_date")]
  names(h)[2] <- "index_date"
  d <- merge(patients, h, by = "patid")
  d$age <- as.integer(format(d$index_date, "%Y")) -
    as.integer(format(d$birth_date, "%Y")) -
    as.integer(format(d$index_date, "%m%d") < format(d$birth_date, "%m%d"))
  d$history_start <- max_date(d$registration_start, d$practice_uts)
  d$admin_end <- min_date(d$registration_end, d$practice_end, d$carehome_date,
                          rep(study_end, nrow(d)))
  # Require at least 365 days of usable registration history.
  keep <- binary(d$eligible) == 1 & d$age >= 65 &
    !is.na(d$registration_start) & !is.na(d$practice_uts) &
    as.numeric(d$index_date - d$history_start) >= 365 &
    d$admin_end >= d$index_date &
    (is.na(d$death_date) | d$death_date >= d$index_date)
  d[which(keep), ]
}

# BNF paragraph-level grouping.
# The product inclusion flag must come from the approved study dictionary.
count_medications <- function(d, prescriptions, products) {
  require_columns(prescriptions, c("patid", "issue_id", "prodcodeid", "issue_date"))
  require_columns(products, c("prodcodeid", "BNFChapter", "include"))
  p <- products[binary(products$include) %in% 1L, ]
  p$BNF_level3 <- substr(p$BNFChapter, 1, 6)
  if (anyNA(p$BNF_level3) || any(nchar(p$BNF_level3) != 6)) {
    stop("Check eligible product BNF codes")
  }
  p <- unique(p[, c("prodcodeid", "BNF_level3")])
  if (anyNA(p$prodcodeid) || anyDuplicated(p$prodcodeid)) stop("Ambiguous product mapping")

  rx <- merge(prescriptions, d[, c("patid", "index_date")], by = "patid")
  gap <- as.numeric(rx$index_date - rx$issue_date)
  rx <- rx[which(gap >= 1 & gap <= 180), ]
  unmatched <- sum(!rx$prodcodeid %in% products$prodcodeid)
  if (unmatched) warning("Baseline prescription rows without product mapping: ", unmatched)
  rx <- merge(rx, p, by = "prodcodeid")
  if (anyNA(rx$issue_id)) stop("Missing prescription issue identifier")
  rx <- unique(rx[, c("patid", "issue_id", "BNF_level3", "issue_date", "index_date")])
  # Aggregate across all prescription files before applying the repeat-issue rule.
  d$med_count <- integer(nrow(d))
  if (nrow(rx)) {
    rx <- data.table::as.data.table(rx)
    groups <- rx[, .(issues = data.table::uniqueN(issue_id),
                     recent = any(issue_date >= index_date - 90L)),
                 by = .(patid, BNF_level3)]
    counts <- groups[issues >= 2L & recent, .(med_count = .N), by = patid]
    d$med_count <- counts$med_count[match(d$patid, counts$patid)]
    d$med_count[is.na(d$med_count)] <- 0L
  }
  d$poly5 <- as.integer(d$med_count >= 5)
  d
}

# Score preclassified clinical deficit and condition flags.
# eFI: a validated 0/1 flag for each of the 35 non-polypharmacy deficits.
score_efi <- function(flags, deficit_columns) {
  check_id(flags)
  stopifnot(length(deficit_columns) == 35, !anyDuplicated(deficit_columns))
  require_columns(flags, deficit_columns)
  x <- as.matrix(data.frame(lapply(flags[deficit_columns], binary)))
  if (anyNA(x)) stop("Resolve missing deficit flags upstream")
  score <- rowSums(x) / 35
  data.frame(patid = flags$patid, efi_score = score,
    frailty_category = cut(score, c(-Inf, .12, .24, .36, Inf),
                           labels = c("Fit", "Mild", "Moderate", "Severe")))
}

# CCI: flags and weights must be derived using the approved CPRD primary-care
# codelist, 12-month window, and applicable hierarchy rules before this step.
score_cci <- function(flags, weights) {
  check_id(flags)
  if (!is.numeric(weights) || is.null(names(weights)) || anyDuplicated(names(weights)) ||
      !length(weights) || any(!is.finite(weights)) || any(weights < 0 | weights != floor(weights))) stop("Supply validated named CCI weights")
  require_columns(flags, names(weights))
  x <- as.matrix(data.frame(lapply(flags[names(weights)], binary)))
  if (anyNA(x)) stop("Resolve missing condition flags upstream")
  score <- drop(x %*% weights)
  data.frame(patid = flags$patid, cci_score = score,
             cci_category = factor(ifelse(score >= 3, "3+", as.character(score)),
                                   levels = c("0", "1", "2", "3+")))
}

prepare_covariates <- function(d, covariates) {
  check_id(covariates)
  vars <- c("gender", "ageband", "frailty_category", "cci_category",
    "prior_hospital_admission", "gp_contacts", "imd_quintile", "rural_urban", "region")
  require_columns(covariates, vars)
  d <- merge(d, covariates[, c("patid", vars)], by = "patid", all.x = TRUE)
  # Retain the full cohort for descriptive counts. Models exclude nonbinary/missing labels.
  d$gender <- factor(d$gender, levels = c("Male", "Female"))
  for (v in setdiff(vars, c("gender", "gp_contacts", "prior_hospital_admission"))) {
    d[[v]] <- factor(d[[v]])
  }
  d$prior_hospital_admission <- binary(d$prior_hospital_admission)
  d$gp_contacts <- as.numeric(as.character(d$gp_contacts))
  if (any(!is.na(d$gp_contacts) & (!is.finite(d$gp_contacts) | d$gp_contacts < 0)))
    stop("Invalid GP contact count")
  d$index_year <- factor(format(d$index_date, "%Y"))
  d
}

build_outcomes <- function(d, events, horizon = 730L) {
  require_columns(events, c("patid", "event_date", "event_type"))
  d$admin_end <- min_date(d$admin_end, d$index_date + horizon)
  e <- merge(events, d[, c("patid", "index_date", "admin_end", "death_date")], by = "patid")
  e <- e[which(e$event_date > e$index_date & e$event_date <= e$admin_end &
                 (is.na(e$death_date) | e$event_date <= e$death_date)), ]
  for (type in c("hosp", "fall", "constipation", "incontinence")) {
    a <- e[e$event_type == type & !is.na(e$event_type), c("patid", "event_date")]
    a <- a[order(a$event_date), ]
    a <- a[!duplicated(a$patid), ]
    d[[paste0(type, "_date")]] <- a$event_date[match(d$patid, a$patid)]
  }
  d$ade_date <- min_date(d$fall_date, d$constipation_date, d$incontinence_date)
  d$compA_date <- min_date(d$hosp_date, d$death_date)
  d$compB_date <- min_date(d$hosp_date, d$ade_date)
  d$compC_date <- min_date(d$ade_date, d$death_date)
  d$compD_date <- min_date(d$hosp_date, d$ade_date, d$death_date)
  d
}

endpoint <- function(d, outcome, horizon = 730L) {
  date <- d[[paste0(outcome, "_date")]]
  if (is.null(date)) stop("Unknown outcome: ", outcome)
  admin <- min_date(d$admin_end, d$index_date + horizon)
  end <- min_date(admin, d$death_date)
  event <- !is.na(date) & date >= d$index_date & date <= end
  stop_date <- end
  stop_date[event] <- date[event]
  d$time <- as.numeric(stop_date - d$index_date)
  d$event <- as.integer(event)
  d$competing_status <- ifelse(event, 1L,
    ifelse(!is.na(d$death_date) & d$death_date <= admin, 2L, 0L))
  # Keep zero-time rows for fixed-window counts; Cox functions exclude them.
  d
}

# Select coded home-care observations using the study-specific home-care codelist.
select_homecare <- function(observations, codelist) {
  require_columns(observations, c("patid", "event_date", "medcodeid"))
  require_columns(codelist, "medcodeid")
  codes <- unique(as.character(codelist$medcodeid))
  codes <- codes[!is.na(codes) & nzchar(codes)]
  if (!length(codes)) stop("Empty home-care codelist")
  unique(observations[!is.na(observations$event_date) &
                        observations$medcodeid %in% codes,
                      c("patid", "event_date"), drop = FALSE])
}
