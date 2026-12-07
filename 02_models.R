# Survival and inverse probability of treatment weighting analyses.

model_rows <- function(d, vars) {
  require_columns(d, vars)
  droplevels(d[complete.cases(d[, vars, drop = FALSE]), , drop = FALSE])
}

estimate <- function(beta, se) {
  data.frame(estimate = exp(unname(beta)), lower = exp(unname(beta - 1.96 * se)),
             upper = exp(unname(beta + 1.96 * se)), p = 2 * pnorm(-abs(unname(beta / se))))
}

cox_formula <- function(exposure, adjust, strata, response = "Surv(time, event)") {
  terms <- c(exposure, adjust, if (length(strata)) paste0("strata(", paste(strata, collapse = ", "), ")"))
  as.formula(paste(response, "~", paste(terms, collapse = " + ")))
}

fit_cox <- function(d, outcome, adjust, strata, exposure = "poly5", landmark = 0L) {
  x <- endpoint(d, outcome)
  x <- x[x$time > landmark, ]
  x$time <- x$time - landmark
  x <- model_rows(x, c("time", "event", exposure, adjust, strata, "gender"))
  if (length(unique(x[[exposure]])) != 2 || !sum(x$event)) stop("No contrast/events: ", outcome)
  f <- survival::coxph(cox_formula(exposure, adjust, strata), data = x,
                       ties = "efron", x = TRUE)
  se <- sqrt(vcov(f)[exposure, exposure])
  if (!is.finite(coef(f)[exposure]) || !is.finite(se) || se <= 0)
    stop("Exposure effect not estimable: ", outcome)
  result <- cbind(data.frame(outcome = outcome, landmark = landmark, N = nrow(x),
                             events = sum(x$event)), estimate(coef(f)[exposure], se))
  list(model = f, result = result, ph = survival::cox.zph(f))
}

# Time-updated mortality: baseline users exposed from entry, others switch at
# the first qualifying assessment. The assessment dates are validated inputs.
fit_time_updated <- function(d, assessments, adjust, strata) {
  check_id(assessments)
  require_columns(assessments, "first_poly_date")
  if (!setequal(d$patid, assessments$patid)) stop("Incomplete longitudinal assessment coverage")
  x <- endpoint(d, "death")
  x <- x[x$time > 0, ]
  x$first_poly_date <- assessments$first_poly_date[match(x$patid, assessments$patid)]
  switch <- as.numeric(x$first_poly_date - x$index_date)
  if (any(x$poly5 == 0 & !is.na(switch) & switch <= 0)) stop("Inconsistent baseline exposure")
  switch[x$poly5 == 1] <- 0
  i <- which(is.na(switch) | switch > 0)
  before <- x[i, ]
  before$start <- rep(0, nrow(before))
  before$poly_tv <- rep(0L, nrow(before))
  before$time <- pmin(before$time, ifelse(is.na(switch[i]), Inf, switch[i]))
  before$event <- ifelse(before$time < x$time[i], 0L, before$event)
  j <- which(!is.na(switch) & switch < x$time)
  after <- x[j, ]
  after$start <- switch[j]
  after$poly_tv <- rep(1L, nrow(after))
  z <- rbind(before, after)
  z <- model_rows(z, c("start", "time", "event", "poly_tv", adjust, strata, "gender"))
  f <- survival::coxph(cox_formula("poly_tv", adjust, strata, "Surv(start, time, event)"),
                       data = z, ties = "efron", cluster = patid, robust = TRUE)
  cbind(data.frame(outcome = "death_time_updated", N = length(unique(z$patid)),
                   events = sum(z$event)),
        estimate(coef(f)["poly_tv"], sqrt(vcov(f)["poly_tv", "poly_tv"])))
}

make_weights <- function(d, vars) {
  x <- model_rows(d, c("poly5", vars, "gender"))
  f <- glm(reformulate(vars, "poly5"), family = binomial(), data = x)
  if (!f$converged) stop("Propensity-score model did not converge")
  ps <- fitted(f)
  if (any(!is.finite(ps) | ps <= 0 | ps >= 1)) stop("Extreme propensity scores (0 or 1)")
  p <- mean(x$poly5)
  x$ps <- ps
  x$sw <- ifelse(x$poly5 == 1, p / ps, (1 - p) / (1 - ps))
  q <- quantile(x$sw, c(.01, .99), names = FALSE)
  x$sw_trim <- pmin(pmax(x$sw, q[1]), q[2])
  list(data = x, model = f, limits = q)
}

# Maximum absolute SMD across levels of a categorical covariate. Uses the
# unweighted pooled SD as the denominator for all three weight specifications.
balance_table <- function(x, vars) {
  exposed <- x$poly5 == 1
  smd <- function(v, w) {
    sd <- sqrt((var(v[exposed]) + var(v[!exposed])) / 2)
    if (!is.finite(sd) || sd == 0) return(NA_real_)
    abs(weighted.mean(v[exposed], w[exposed]) - weighted.mean(v[!exposed], w[!exposed])) / sd
  }
  maximum <- function(values) if (all(is.na(values))) NA_real_ else max(values, na.rm = TRUE)
  do.call(rbind, lapply(vars, function(v) {
    a <- x[[v]]
    X <- if (is.factor(a)) sapply(levels(a), function(k) as.numeric(a == k)) else matrix(a, ncol = 1)
    data.frame(covariate = v,
      unweighted = maximum(apply(X, 2, smd, w = rep(1, nrow(x)))),
      stabilised = maximum(apply(X, 2, smd, w = x$sw)),
      truncated = maximum(apply(X, 2, smd, w = x$sw_trim)))
  }))
}

fit_iptw <- function(d, outcome) {
  x <- endpoint(d, outcome, horizon = 90L)
  # Flag incomplete observation separately from a known competing death.
  unknown <- x$event == 0 & x$time < 90 & x$competing_status != 2
  n_unknown <- sum(unknown)
  do.call(rbind, lapply(c("sw", "sw_trim"), function(w) {
    f <- glm(event ~ poly5, family = quasibinomial(), weights = x[[w]], data = x)
    V <- sandwich::vcovHC(f, type = "HC0")
    cbind(data.frame(outcome = outcome, weight = w, N = nrow(x),
                     events = sum(x$event), early_unknown = n_unknown),
          estimate(coef(f)["poly5"], sqrt(V["poly5", "poly5"])))
  }))
}

threshold_models <- function(d, adjust, strata) {
  do.call(rbind, lapply(c(5L, 6L, 7L, 8L, 10L, 15L), function(k) {
    d$exposure <- as.integer(d$med_count >= k)
    do.call(rbind, lapply(c("hosp", "ade", "compB"), function(o) {
      r <- fit_cox(d, o, adjust, strata, exposure = "exposure")$result
      cbind(threshold = k, exposed_full_cohort = sum(d$exposure), r)
    }))
  }))
}

weight_summary <- function(x) {
  do.call(rbind, lapply(0:1, function(a) {
    z <- x[x$poly5 == a, ]
    do.call(rbind, lapply(c("sw", "sw_trim"), function(v) {
      w <- z[[v]]
      data.frame(poly5 = a, weight = v, N = length(w),
                 min_ps = min(z$ps), max_ps = max(z$ps),
                 min_weight = min(w), max_weight = max(w),
                 mean_weight = mean(w), ESS = sum(w)^2 / sum(w^2))
    }))
  }))
}
