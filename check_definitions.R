# Unit checks using fictional data.
library(data.table)
source("01_data_preparation.R")
d <- data.frame(patid = c("a", "b"), index_date = as.Date(c("2020-07-01", "2020-07-01")))
p <- data.frame(prodcodeid = c("a1", "a2", "b1"),
                BNFChapter = c("010101001", "010101002", "020201001"), include = 1)
rx <- data.frame(patid = c("a", "a", "a", "a", "a", "b"),
                 issue_id = c("i1", "i2", "i2", "i3", "i4", "i5"),
                 prodcodeid = c("a1", "a2", "a2", "b1", "b1", "a1"),
                 issue_date = as.Date("2020-07-01") - c(150, 30, 30, 150, 100, 20))
# a: two different products in one BNF group, plus a second group without recent issue.
# b: one issue only. Duplicate rows must not inflate issue counts.
stopifnot(identical(count_medications(d, rx, p)$med_count, c(1L, 0L)))
flags <- data.frame(patid = c("a", "b"))
for (i in 1:35) flags[[paste0("d", i)]] <- c(as.integer(i <= 4), as.integer(i <= 13))
efi <- score_efi(flags, paste0("d", 1:35))
stopifnot(all.equal(efi$efi_score, c(4/35, 13/35)),
          identical(as.character(efi$frailty_category), c("Fit", "Severe")))
# Arbitrary illustrative weights; not the study CCI codelist/weights.
cci <- score_cci(data.frame(patid = c("a", "b"), x = c(1, 1), y = c(0, 1)), c(x = 1, y = 2))
stopifnot(identical(as.character(cci$cci_category), c("1", "3+")))
message("Definition checks passed")

# Check administrative censoring and competing death at a 90-day horizon.
x <- data.frame(patid = c("a", "b", "c"), index_date = rep(as.Date("2020-01-01"), 3),
                admin_end = as.Date("2020-01-01") + c(100, 100, 20),
                death_date = as.Date("2020-01-01") + c(NA, 40, NA),
                hosp_date = as.Date("2020-01-01") + c(30, 50, NA))
y <- endpoint(x, "hosp", 90L)
stopifnot(identical(y$event, c(1L, 0L, 0L)),
          identical(y$competing_status, c(1L, 2L, 0L)),
          identical(y$time, c(30, 40, 20)))
