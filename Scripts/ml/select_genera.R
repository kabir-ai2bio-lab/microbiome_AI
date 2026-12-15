#!/usr/bin/env Rscript
# Candidate genera with the 7 microbiomeMarker methods of Wang et al. 2026 (microbiomeMarker 1.4.0):
# Kruskal-Wallis, DESeq2, edgeR, limma-voom, LEfSe, metagenomeSeq, ANCOM (3 groups AD/MCI/NC,
# package defaults). Writes, per genus, which methods selected it.
#
#   Rscript select_genera.R --input adjusted.csv --out selection.csv [--folds folds.csv --fold k]
#
# With --folds/--fold only the samples outside fold k are used (selection inside the training data).
suppressPackageStartupMessages({library(optparse); library(phyloseq); library(microbiomeMarker)})
opt <- parse_args(OptionParser(option_list = list(
  make_option("--input"), make_option("--out"), make_option("--folds", type = "character", default = NA),
  make_option("--fold", type = "integer", default = 0))))
set.seed(42)
meta_cols <- c("sample-id", "Dataset", "Project", "Diagnosis_provisional")
d <- read.csv(opt$input, check.names = FALSE)
d <- d[d$Diagnosis_provisional %in% c("AD", "MCI", "NC"), ]
if (!is.na(opt$folds) && opt$fold > 0) {
  f <- read.csv(opt$folds, check.names = FALSE)
  d <- d[d[["sample-id"]] %in% f[["sample-id"]][f$fold != opt$fold], ]
}
genera <- setdiff(names(d), meta_cols)
ids <- sprintf("g%04d", seq_along(genera))
cnt <- round(as.matrix(d[, genera]))
cnt[cnt < 0] <- 0
colnames(cnt) <- ids; rownames(cnt) <- d[["sample-id"]]
keep <- colSums(cnt > 0) > 0
sd <- data.frame(group = factor(d$Diagnosis_provisional), row.names = d[["sample-id"]])
tt <- matrix(ids, ncol = 1, dimnames = list(ids, "Genus"))
ps <- phyloseq(otu_table(t(cnt[, keep]), taxa_are_rows = TRUE), sample_data(sd), tax_table(tt[keep, , drop = FALSE]))
cat(sprintf("fold %d: %d samples, %d genera\n", opt$fold, nsamples(ps), ntaxa(ps)))

methods <- list(
  Kruskal       = function() run_test_multiple_groups(ps, "group", taxa_rank = "none", method = "kruskal"),
  DESeq2        = function() run_deseq2(ps, "group", taxa_rank = "none"),
  edgeR         = function() run_edger(ps, "group", taxa_rank = "none"),
  voom          = function() run_limma_voom(ps, "group", taxa_rank = "none"),
  LEfSe         = function() run_lefse(ps, "group", taxa_rank = "none"),
  # the default ZILN model only compares two groups; ZIG is metagenomeSeq's multi-group model
  metagenomeSeq = function() run_metagenomeseq(ps, "group", taxa_rank = "none", method = "ZIG"),
  ANCOM         = function() run_ancom(ps, "group", taxa_rank = "none")
)
sel <- data.frame(id = ids, genus = genera)
# each method's selection is saved, so a rerun only repeats methods that have not finished
cache <- paste0(sub("\\.csv$", "", opt$out), "_methods"); dir.create(cache, showWarnings = FALSE)
for (m in names(methods)) {
  t0 <- Sys.time(); f <- file.path(cache, paste0(m, ".txt"))
  if (file.exists(f)) {
    feats <- readLines(f)
  } else {
    res <- tryCatch(methods[[m]](), error = function(e) stop(m, " FAILED: ", conditionMessage(e)))
    feats <- if (is.null(marker_table(res))) character(0) else as.character(marker_table(res)$feature)
    writeLines(feats, f)
  }
  sel[[m]] <- sel$id %in% feats
  cat(sprintf("  %-14s %4d genera  (%.0f s)\n", m, sum(sel[[m]]), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
sel$n_methods <- rowSums(sel[, names(methods)])
cat(sprintf("  all 7: %d genera; >= 5: %d genera\n", sum(sel$n_methods == 7), sum(sel$n_methods >= 5)))
write.csv(sel[, -1], opt$out, row.names = FALSE)
