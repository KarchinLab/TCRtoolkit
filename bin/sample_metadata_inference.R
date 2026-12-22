#!/usr/bin/env Rscript
#
# Read patient_id and timepoint out of a library name, for cohorts whose sample metadata
# was never filled in.
#
# This is a last resort. The order is always: the GEX object, then the sample sheet, then
# this - and this only ever fills a gap, never overwrites a value that was given.
#
# The rule reads what is written in the name. It does not extrapolate a naming scheme from
# a labelled sibling and it does not guess: a name that does not match cleanly yields
# nothing, and the caller is expected to say so in the report and leave that sample out of
# the patient / timepoint analyses rather than carry an invented value into them.
#
#   patient    a site code from `patient_sites` followed by a number, as one token:
#              GBM1-DFCI3-S5-L1-TCR-LIB -> DFCI3,  BTC-DFCI-6-S3-TCR-LIB -> DFCI6,
#              GBM1-MSK1_S4-TCR-LIB -> MSK1. Two different patients in one name, or none,
#              yields nothing.
#   timepoint  an S<number> token: S5 -> 5. A name may repeat it
#              (BTC-GBM1-DFCI5-S1-74-S1-TCR-LIB); the copies must agree or it yields
#              nothing. L<number> is a lane, not a timepoint, and is ignored.
#
# Library-type tokens (TCR, GEX, LIB ...) and the cohort prefixes are stripped first, so
# the "1" in a GBM1 prefix is never read as a patient or a timepoint.
#
# Every inference is reported per sample with the evidence that produced it, and
# check_inferred_metadata() re-derives the samples that DO have metadata and compares. A
# single disagreement means the rule does not describe this cohort's names, and the caller
# is expected to drop the whole inference rather than trust the rest of it.

INFER_SITES_DEFAULT <- c("DFCI", "MSK", "JHU", "MGH", "NYU", "MDA", "UCSF")
INFER_DROP_DEFAULT  <- c("TCR", "TCRB", "VDJ", "VDJT", "GEX", "GE", "RNA", "BCR",
                         "LIB", "LIBRARY", "BTC")

# Prefixes that name the cohort/study rather than the patient, e.g. the GBM1 in
# GBM1-DFCI3-S5. Stripped only when something follows them, so a name that is nothing but
# the cohort code is left alone.
INFER_COHORT_DEFAULT <- c("GBM", "BTC")

.infer_norm <- function(x, drop_tokens, cohort_prefixes) {
  s <- as.character(x)
  s <- gsub("[^A-Za-z0-9]+", "-", s)          # _ and . behave like -
  s <- gsub("(^-+)|(-+$)", "", s)
  parts <- strsplit(s, "-", fixed = TRUE)[[1]]
  parts <- parts[nzchar(parts)]
  keep <- !toupper(parts) %in% toupper(drop_tokens)
  parts <- parts[keep]
  # A leading cohort code, with or without a trailing number (GBM, GBM1), but only if it
  # is not the only thing left.
  cp <- paste0("^(", paste(toupper(cohort_prefixes), collapse = "|"), ")[0-9]*$")
  while (length(parts) > 1L && grepl(cp, toupper(parts[1]))) parts <- parts[-1]
  parts
}

.infer_patient <- function(parts, patient_sites) {
  sp <- paste0("^(", paste(toupper(patient_sites), collapse = "|"), ")([0-9]*)$")
  hits <- character(0)
  i <- 1L
  while (i <= length(parts)) {
    m <- regmatches(toupper(parts[i]), regexec(sp, toupper(parts[i])))[[1]]
    if (length(m) == 3L) {
      site <- m[2]; num <- m[3]
      # DFCI6 as one token, or DFCI followed by 6 as the next token.
      if (!nzchar(num) && i < length(parts) && grepl("^[0-9]+$", parts[i + 1L])) {
        num <- parts[i + 1L]; i <- i + 1L
      }
      if (nzchar(num)) hits <- c(hits, paste0(site, as.integer(num)))
    }
    i <- i + 1L
  }
  hits <- unique(hits)
  if (length(hits) == 1L) hits else NA_character_
}

.infer_timepoint <- function(parts) {
  m <- regmatches(toupper(parts), regexpr("^S([0-9]+)$", toupper(parts)))
  m <- m[nzchar(m)]
  if (!length(m)) return(NA_character_)
  n <- unique(as.integer(sub("^S", "", m)))
  if (length(n) == 1L) as.character(n) else NA_character_
}

#' Derive patient_id and timepoint from sample names.
#'
#' @return data.frame(sample, patient_inferred, timepoint_inferred, evidence)
infer_sample_metadata <- function(samples,
                                  patient_sites = INFER_SITES_DEFAULT,
                                  drop_tokens = INFER_DROP_DEFAULT,
                                  cohort_prefixes = INFER_COHORT_DEFAULT) {
  # Nextflow passes these as one comma-separated string; a report may pass a vector.
  .split <- function(x, fallback) {
    v <- trimws(unlist(strsplit(as.character(x), "[,;[:space:]]+")))
    v <- v[nzchar(v)]
    if (length(v)) v else fallback
  }
  patient_sites   <- .split(patient_sites, INFER_SITES_DEFAULT)
  drop_tokens     <- .split(drop_tokens, INFER_DROP_DEFAULT)
  cohort_prefixes <- .split(cohort_prefixes, INFER_COHORT_DEFAULT)

  samples <- unique(as.character(samples))
  out <- data.frame(sample = samples,
                    patient_inferred = NA_character_,
                    timepoint_inferred = NA_character_,
                    evidence = NA_character_,
                    stringsAsFactors = FALSE)
  for (i in seq_along(samples)) {
    parts <- .infer_norm(samples[i], drop_tokens, cohort_prefixes)
    out$patient_inferred[i]   <- .infer_patient(parts, patient_sites)
    out$timepoint_inferred[i] <- .infer_timepoint(parts)
    out$evidence[i] <- paste(parts, collapse = "-")
  }
  out
}

#' Re-derive the samples that already have metadata and compare.
#'
#' A sample the rule declines is not a disagreement - it is the rule refusing to guess.
#' Only a value it derives that contradicts a given one counts, and one of those means the
#' rule does not describe these names.
#'
#' @return list(n_checked, n_agree, disagreements (data.frame), trustworthy (logical))
check_inferred_metadata <- function(known, inferred) {
  k <- known[!is.na(known$sample), , drop = FALSE]
  m <- merge(k, inferred, by = "sample", all.x = TRUE, sort = FALSE)
  bad <- list()
  n_checked <- 0L
  norm <- function(x) {
    x <- trimws(as.character(x))
    ifelse(is.na(x) | x == "", NA_character_, x)
  }
  for (fld in c("patient", "timepoint")) {
    given <- norm(m[[paste0(fld, "_given")]])
    derived <- norm(m[[paste0(fld, "_inferred")]])
    cmp <- !is.na(given) & !is.na(derived)
    n_checked <- n_checked + sum(cmp)
    # A timepoint is compared as a number where both sides look numeric, so "3" and "03"
    # and 3 are the same answer.
    num <- cmp & grepl("^[0-9]+$", given) & grepl("^[0-9]+$", derived)
    ne <- cmp & ifelse(num, suppressWarnings(as.integer(given) != as.integer(derived)),
                       toupper(given) != toupper(derived))
    ne[is.na(ne)] <- FALSE
    if (any(ne)) {
      bad[[fld]] <- data.frame(sample = m$sample[ne], field = fld,
                               given = given[ne], derived = derived[ne],
                               stringsAsFactors = FALSE)
    }
  }
  dis <- if (length(bad)) do.call(rbind, bad) else
    data.frame(sample = character(0), field = character(0),
               given = character(0), derived = character(0), stringsAsFactors = FALSE)
  list(n_checked = n_checked,
       n_agree = n_checked - nrow(dis),
       disagreements = dis,
       trustworthy = nrow(dis) == 0L)
}
