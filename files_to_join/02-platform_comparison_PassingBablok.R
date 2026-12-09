#!/usr/bin/env Rscript
#' ---------------------------
#'
#' Script name: 02-platform_comparison_PassingBablok.R
#'
#' Version: 0.0.2
#'
#' Purpose of script: Fit Passing-Bablok regression between Quanterix Simoa
#'   and Fujirebio Lumipulse for paired plasma GFAP, NfL, and pTau181
#'   measures in the ADRC baseline cohort, to support platform harmonization
#'   for external replication cohorts measured on Simoa only (issue #79).
#'
#' Author: Robert R Butler III
#'
#' Date Created: 2025-12-01
#'
#' Copyright (c) 2025
#' Email: rrbutler@stanford.edu
#'
#' ---------------------------
#'
#' Notes:
#'   Re-derives the paired Simoa/Lumipulse subset from the same raw sources
#'   joined in 01-merge_datasets.R (lines merging Plasma_NFL/Plasma_GFAP and
#'   PlasmaNfL/PlasmaGFAP), since the final merged output keeps only the
#'   Lumipulse-preferred columns and drops the Simoa values used for QC.
#'   pTau181 instead uses the dedicated Wilson Simoa validation subset
#'   (n=43), matched to the existing PlasmaPTau181 (Lumipulse) column by
#'   exact SampleID, since that is the same physical draw rather than a
#'   nearest-visit approximation.
#'   Run with working directory set to this file's directory.
#'
#'   v0.0.1: initial Passing-Bablok fits for GFAP and NfL (pTau181/pTau217
#'   intentionally not attempted here; see issue #79 discussion)
#'   v0.0.2: add pTau181 fit from the Wilson Simoa validation subset (#85);
#'   kit catalog number for this subset not yet confirmed against BLSA's
#'
#' ---------------------------

library(data.table)
library(plyr)
library(dplyr)
library(mcr)

# Reconstruct paired Simoa/Lumipulse subset -----------------------------
# (mirrors files_to_join/01-merge_datasets.R through the NfL/GFAP merges)
prot_rename <- fread(paste('in2csv', file.path("../genomic", "Somalogic_renamed_samples.xlsx")))

metafile <- '../dataProt_SS-205063.hybNorm.medNormInt.plateScale.calibrate.anmlQC.qcCheck.anmlSMP_ADRC_Feb2021_plasmaptauadded_Ted.csv'
a <- fread(metafile)

a$PIDN <- mapvalues(
  a$PIDN,
  from = prot_rename[keep == TRUE, original_id],
  to = prot_rename[keep == TRUE, updated_id]
)

prots <- readLines("../prot_names.txt")
drops <- which(duplicated(names(a)[!names(a) %in% prots]))
a[, (drops) := NULL]

a <- a[SampleType == "Sample"]
a <- a[Study != "Control"]
a <- a[RowCheck == "PASS"]

pd_folks <- c(unique(a$Diagnosis_group[a$Diagnosis_group %like% "PD"]), "")
lbd_folks <- c(unique(a$Diagnosis_group[a$Diagnosis_group %like% "LBD"]), "")
a <- a[!Diagnosis_group %in% c(pd_folks, lbd_folks)]

set.seed(123)
a <- a[a[, .I[sample(.N, 1)], by = SampleID]$V1]
set.seed(123)
a <- a[a[, .I[sample(.N, 1)], by = c("PIDN", "Visit", "Date.of.draw")]$V1]

a[, Date.of.draw := as.Date(Date.of.draw, format = "%m/%d/%Y")]

# Simoa (Quanterix, Neuro 2-Plex B, Gothenburg; pg/mL)
b <- fread(paste('in2csv', "ADRC_Plasma_pTau217_GFAP_NLF_part2_06272024.xlsx"))
vis_names <- paste0("P", 1:5)
vist_list <- lapply(vis_names, function(i) {
  cols <- names(b)[names(b) %like% i]
  x <- b[, ..cols]
  setnames(x, gsub(paste0(i, "_"), "", cols))
})
setattr(vist_list, 'names', vis_names)
c_tab <- rbindlist(vist_list, idcol = "Visit")
c_tab <- c_tab[!is.na(ADRCID)]
c_tab[, Date.of.draw := as.Date(Date_of_Draw, format = "%m/%d/%y")]
thresh <- max(a$Date.of.draw, na.rm = TRUE)
c_tab <- c_tab[Date.of.draw <= thresh]

a <- merge(a,
  c_tab[Plasma_NFL_within_range_YN == TRUE, .(ADRCID, Date.of.draw, Plasma_NFL)],
  by.x = c("ADRC_ID", "Date.of.draw"), by.y = c("ADRCID", "Date.of.draw"),
  all.x = TRUE, sort = FALSE
)
a <- merge(a,
  c_tab[Plasma_GFAP_within_range_YN == TRUE, .(ADRCID, Date.of.draw, Plasma_GFAP)],
  by.x = c("ADRC_ID", "Date.of.draw"), by.y = c("ADRCID", "Date.of.draw"),
  all.x = TRUE, sort = FALSE
)

# Lumipulse (Fujirebio G1200; pg/mL)
b_names <- c("ADRC_Lumipulse_PTau217_nfl_gfap.xlsx", "SAMS_Lumipulse_PTau217_GFAP_NfL.xlsx")
b <- lapply(b_names, function(i) fread(paste('in2csv', i)))
setattr(b, 'names', c('ADRC', 'SAMS'))
b <- rbindlist(b, idcol = "study", fill = TRUE)
b$Patient_ID <- as.character(b$Patient_ID)
b <- b[Blood_Draw_Date <= thresh]

a <- merge(a,
  b[, .(Patient_ID, Blood_Draw_Date, PlasmaNfL, PlasmaGFAP)],
  by.x = c("PIDN", "Date.of.draw"), by.y = c("Patient_ID", "Blood_Draw_Date"),
  all.x = TRUE, sort = FALSE
)

# One paired visit per participant (earliest draw), to avoid repeated-
# measures pseudoreplication in the Passing-Bablok bootstrap CIs
nfl_pair <- a[!is.na(PlasmaNfL) & !is.na(Plasma_NFL),
  .(PIDN, Date.of.draw, Simoa = Plasma_NFL, Lumipulse = PlasmaNfL)
][order(Date.of.draw)][, head(.SD, 1), by = PIDN]

gfap_pair <- a[!is.na(PlasmaGFAP) & !is.na(Plasma_GFAP),
  .(PIDN, Date.of.draw, Simoa = Plasma_GFAP, Lumipulse = PlasmaGFAP)
][order(Date.of.draw)][, head(.SD, 1), by = PIDN]

# pTau181: Wilson Simoa validation subset (n=43), matched on exact SampleID
# (same physical draw) rather than nearest visit, against the existing
# PlasmaPTau181 (Lumipulse) column
system('in2csv "Wilson Simoa Results_v08142024.xlsx" > /tmp/wilson_simoa.csv')
wilson <- fread("/tmp/wilson_simoa.csv")
wilson[, sid_num := as.integer(gsub("#", "", `Sample ID`))]
a[, sid_num := suppressWarnings(as.integer(SampleID))]

ptau181_pair <- merge(
  wilson[, .(sid_num, Simoa = `pTau181 (pg/mL)`)],
  a[!is.na(PlasmaPTau181), .(sid_num, PIDN, Date.of.draw, Lumipulse = PlasmaPTau181)],
  by = "sid_num"
)

#' Fit Passing-Bablok regression and report in original units
#'
#' @param df Data frame with `Simoa` and `Lumipulse` paired columns
#' @param label Character label used in printed output
#'
#' @return An `mcr::mcreg` fit object (invisible)
fit_passing_bablok <- function(df, label) {
  fit <- mcreg(df$Simoa, df$Lumipulse, method.reg = "PaBa", method.ci = "bootstrap", na.rm = TRUE)
  co <- getCoefficients(fit)
  cat("---", label, "( n =", nrow(df), ") ---\n")
  print(co)
  cat(sprintf(
    "\nLumipulse = %.4f (%.4f to %.4f) + %.4f (%.4f to %.4f) x Simoa\n\n",
    co["Intercept", "EST"], co["Intercept", "LCI"], co["Intercept", "UCI"],
    co["Slope", "EST"], co["Slope", "LCI"], co["Slope", "UCI"]
  ))
  invisible(fit)
}

#' Summarize Bland-Altman agreement between paired platforms
#'
#' @param df Data frame with `Simoa` and `Lumipulse` paired columns
#' @param label Character label used in printed output
bland_altman_summary <- function(df, label) {
  diff <- df$Lumipulse - df$Simoa
  pct_diff <- 100 * diff / ((df$Lumipulse + df$Simoa) / 2)
  cat(sprintf(
    "%s Bland-Altman: mean diff = %.3f (SD %.3f), LoA [%.3f, %.3f]; mean %%diff = %.2f%%\n",
    label, mean(diff), sd(diff), mean(diff) - 1.96 * sd(diff), mean(diff) + 1.96 * sd(diff), mean(pct_diff)
  ))
}

set.seed(123)
fit_nfl <- fit_passing_bablok(nfl_pair, "NfL (Simoa -> Lumipulse)")
set.seed(123)
fit_gfap <- fit_passing_bablok(gfap_pair, "GFAP (Simoa -> Lumipulse)")
set.seed(123)
fit_ptau181 <- fit_passing_bablok(ptau181_pair, "pTau181 (Simoa -> Lumipulse)")

cat("Pearson r, NfL:", cor(nfl_pair$Simoa, nfl_pair$Lumipulse, use = "complete.obs"), "\n")
cat("Pearson r, GFAP:", cor(gfap_pair$Simoa, gfap_pair$Lumipulse, use = "complete.obs"), "\n")
cat("Pearson r, pTau181:", cor(ptau181_pair$Simoa, ptau181_pair$Lumipulse, use = "complete.obs"), "\n")

bland_altman_summary(nfl_pair, "NfL")
bland_altman_summary(gfap_pair, "GFAP")
bland_altman_summary(ptau181_pair, "pTau181")
