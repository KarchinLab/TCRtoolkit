#!/usr/bin/env Rscript
#
# Contract for bin/sample_metadata_inference.R.  Run:  Rscript bin/test_sample_metadata_inference.R
#
# The negative cases matter as much as the positive ones. The rule is allowed to read what
# a name states; it is not allowed to work out what a name probably means. Anything it
# declines is reported and dropped from the patient / timepoint analyses, which is the
# intended outcome - so a change that makes one of the "must not infer" cases start
# returning a value is a regression, however reasonable the value looks.

src <- file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])),
                 "sample_metadata_inference.R")
if (!file.exists(src)) src <- "bin/sample_metadata_inference.R"
source(src)

fails <- 0L
ok <- function(cond, what) {
  if (!isTRUE(cond)) { fails <<- fails + 1L; cat("FAIL: ", what, "\n", sep = "") }
  else cat("ok   ", what, "\n", sep = "")
}
one <- function(nm) infer_sample_metadata(nm)[1, c("patient_inferred", "timepoint_inferred")]
same <- function(nm, p, t) {
  r <- one(nm)
  ok(identical(r$patient_inferred, p) && identical(r$timepoint_inferred, t),
     sprintf("%-34s -> %s / %s", nm, p %||% "NA", t %||% "NA"))
}
`%||%` <- function(a, b) if (is.null(a) || is.na(a)) b else a

cat("-- reads what the name states --\n")
same("GBM1-DFCI3-S5-L1-TCR-LIB",        "DFCI3", "5")   # the shape the cohort's labels use
same("GBM1-DFCI2_S6_L1-TCR-LIB",        "DFCI2", "6")   # underscores
same("BTC-GBM1-DFCI5-S1-74-S1-TCR-LIB", "DFCI5", "1")   # extra run code, S repeated
same("BTC-DFCI-6-S3-TCR-LIB",           "DFCI6", "3")   # site and number as separate tokens
same("GBM1-MSK1_S4-TCR-LIB",            "MSK1",  "4")
same("JHU1-S4--TCR-LIB",                "JHU1",  "4")   # empty token from the doubled dash
same("GBM1-DFCI3-S4-L1Deeper-TCR-LIB",  "DFCI3", "4")   # lane suffix is not a timepoint
same("gbm1-dfci3-s5-l1-tcr-lib",        "DFCI3", "5")   # case-insensitive

cat("\n-- must NOT infer --\n")
# One labelled sibling (BTC-GBM-001-002 = DFCI1, timepoint 2) does not license the family.
same("BTC-GBM-001-002-TCR", NA_character_, NA_character_)
same("BTC-GBM-001-004-TCR", NA_character_, NA_character_)
same("D26-1604",            NA_character_, NA_character_)   # accession id, carries nothing
same("GBM1-TCR-LIB",        NA_character_, NA_character_)   # cohort code only
same("DFCI3-S2-vs-DFCI4-S2-TCR", NA_character_, "2")        # two patients -> no patient
same("GBM1-DFCI3-S2-S5-TCR-LIB", "DFCI3", NA_character_)    # S tokens disagree -> no timepoint
# A lane number is never a timepoint, even when it is the only number present.
same("GBM1-DFCI3-L4-TCR-LIB", "DFCI3", NA_character_)

cat("\n-- the agreement check --\n")
s <- c("GBM1-DFCI3-S5-L1-TCR-LIB", "GBM1-DFCI4-S3-L1-TCR-LIB", "D26-1604")
inf <- infer_sample_metadata(s)
good <- data.frame(sample = s,
                   patient_given = c("DFCI3", "DFCI4", NA),
                   timepoint_given = c("5", "3", NA), stringsAsFactors = FALSE)
r <- check_inferred_metadata(good, inf)
ok(isTRUE(r$trustworthy) && r$n_checked == 4L && r$n_agree == 4L,
   "agrees with supplied metadata -> trustworthy")

# A sample the rule declines is not a disagreement: it is the rule refusing to guess.
decl <- good; decl$patient_given[3] <- "DFCI9"; decl$timepoint_given[3] <- "7"
ok(isTRUE(check_inferred_metadata(decl, inf)$trustworthy),
   "a declined sample with supplied metadata is not counted against the rule")

bad <- good; bad$patient_given[1] <- "DFCI9"
rb <- check_inferred_metadata(bad, inf)
ok(!isTRUE(rb$trustworthy) && nrow(rb$disagreements) == 1L,
   "one contradiction -> not trustworthy")

z <- good; z$timepoint_given <- c("05", "03", NA)
ok(isTRUE(check_inferred_metadata(z, inf)$trustworthy),
   "leading-zero timepoints compare numerically")

cat("\n-- params may arrive as one comma-separated string --\n")
ok(identical(infer_sample_metadata(s), infer_sample_metadata(s, patient_sites = "DFCI,MSK,JHU")),
   "comma string and character vector give the same answer")

cat(sprintf("\n%s\n", if (fails == 0L) "all passed" else sprintf("%d FAILED", fails)))
quit(status = if (fails == 0L) 0L else 1L)
