#!/usr/bin/env Rscript
# Batch correction of the merged genus table with MMUPHin (Wang et al. 2026: MMUPHin 1.20.0),
# with PCoA (Bray-Curtis) + adonis R2 of the study before and after, as the paper checks it.
#
#   Rscript mmuphin_correct.R --input merged_genus_counts_filtered.csv --out adjusted.csv \
#           [--covariate Diagnosis_provisional | --covariate none] [--report report.csv]
#
# --covariate Diagnosis_provisional (default) protects the diagnosis signal, as in the paper; this
# uses every sample's label. --covariate none uses no labels (the leakage-free variant).
suppressPackageStartupMessages({library(optparse); library(MMUPHin); library(vegan)})
opt <- parse_args(OptionParser(option_list = list(
  make_option("--input"), make_option("--out"), make_option("--report", type = "character", default = NA),
  make_option("--covariate", default = "Diagnosis_provisional"),
  make_option("--batch", default = "Project"), make_option("--permutations", type = "integer", default = 999))))
set.seed(42)
meta_cols <- c("sample-id", "Dataset", "Project", "Diagnosis_provisional")
d <- read.csv(opt$input, check.names = FALSE)
d <- d[d$Diagnosis_provisional %in% c("AD", "MCI", "NC"), ]
meta <- d[, meta_cols]; rownames(meta) <- meta[["sample-id"]]
abd <- t(as.matrix(d[, setdiff(names(d), meta_cols)])); colnames(abd) <- meta[["sample-id"]]
meta[[opt$batch]] <- factor(meta[[opt$batch]])
meta$Diagnosis_provisional <- factor(meta$Diagnosis_provisional, levels = c("NC", "MCI", "AD"))
cov <- if (opt$covariate == "none") NULL else opt$covariate

fit <- adjust_batch(feature_abd = abd, batch = opt$batch, covariates = cov, data = meta,
                    control = list(verbose = FALSE))
adj <- fit$feature_abd_adj

r2 <- function(m) {
  rel <- t(m) / colSums(m)
  a <- adonis2(vegdist(rel, "bray") ~ meta[[opt$batch]], permutations = opt$permutations)
  c(R2 = a$R2[1], p = a$`Pr(>F)`[1])
}
before <- r2(abd); after <- r2(adj)
rep <- data.frame(covariate = opt$covariate, batch = opt$batch, n_samples = ncol(abd), n_genera = nrow(abd),
                  R2_before = before[["R2"]], p_before = before[["p"]], R2_after = after[["R2"]], p_after = after[["p"]],
                  mmuphin = as.character(packageVersion("MMUPHin")), vegan = as.character(packageVersion("vegan")))
print(rep)
if (!is.na(opt$report)) write.csv(rep, opt$report, row.names = FALSE)
out <- cbind(d[, meta_cols], as.data.frame(t(adj), check.names = FALSE))
write.csv(out, opt$out, row.names = FALSE)
