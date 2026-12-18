# Real-fit check for scripts/timecourse.R on simulated counts. Needs DESeq2; no real data.
# Compares the three result tables with independently coded fits, with and without
# outlier replacement (8 samples per cell) and with per-gene normalization factors.
if (!requireNamespace("DESeq2", quietly = TRUE)) {
  message("DESeq2 not installed; skipping real-fit timecourse checks")
  quit(status = 0)
}
suppressPackageStartupMessages(library(DESeq2))
source("scripts/timecourse.R")
params <- list(timepoints = "T30min,T2hr", group_col = "condition",
               ref_level = "control", treated_level = "protein", test = "Wald")
simulate <- function(n, genes = 1500) {
  md <- expand.grid(rep = seq_len(n), condition = c("control", "protein"),
                    timepoint = c("T30min", "T2hr"), stringsAsFactors = FALSE)
  rownames(md) <- with(md, paste(condition, timepoint, rep, sep = "_"))
  md <- md[sample(nrow(md)), ]
  late <- md$timepoint == "T2hr"; treated <- md$condition == "protein"
  effect <- ifelse(runif(genes) < 0.2, rnorm(genes, 0, 1.5), 0)
  delta <- ifelse(runif(genes) < 0.2, rnorm(genes, 0, 1.5), 0)
  mu <- 2^(runif(genes, 4, 11) + outer(rnorm(genes, 0, 0.5), late) +
             outer(effect, treated) + outer(delta, treated & late))
  k <- matrix(rnbinom(length(mu), mu = mu, size = 20), genes,
              dimnames = list(paste0("g", seq_len(genes)), rownames(md)))
  for (g in 1:40) { j <- sample(ncol(k), 1); k[g, j] <- k[g, j] * 60L }  # planted outliers
  storage.mode(k) <- "integer"
  list(counts = k, md = md, delta = delta)
}
gap <- function(x, y) max(abs(x - y), na.rm = TRUE)
set.seed(1)
for (case in list(c(n = 3, nf = 0), c(n = 8, nf = 0), c(n = 8, nf = 1))) {
  s <- simulate(case[["n"]]); plan <- prepare_timecourse(s$md, params)
  nf <- matrix(runif(length(s$counts), 0.5, 2), nrow(s$counts))
  nf <- nf / exp(rowMeans(log(nf)))
  make <- function(md, design) {
    x <- DESeqDataSetFromMatrix(s$counts, md, design)
    if (case[["nf"]] == 1) normalizationFactors(x) <- nf
    x
  }
  fit <- suppressMessages(DESeq(make(plan$metadata, plan$full)))
  got <- suppressMessages(timecourse_results(fit, plan, 0.05))
  replaced <- sum(mcols(fit)$replace, na.rm = TRUE)
  if (case[["n"]] >= 7) stopifnot(replaced > 0)  # the case this test exists for
  # Independent 1: the standard one-call LRT.
  lrt <- suppressMessages(DESeq(make(plan$metadata, plan$full), test = "LRT", reduced = plan$reduced))
  want <- results(lrt, name = tail(resultsNames(lrt), 1), alpha = 0.05)
  stopifnot(gap(want$log2FoldChange, got$interaction$log2FoldChange) < 1e-8,
            gap(want$pvalue, got$interaction$pvalue) < 1e-8,
            identical(is.na(want$pvalue), is.na(got$interaction$pvalue)),
            identical(is.na(want$padj), is.na(got$interaction$padj)))
  # Independent 2: one factor with four groups, for the two simple effects.
  md4 <- plan$metadata; md4$grp <- factor(paste(md4$condition, md4$timepoint, sep = "_"))
  cells <- suppressMessages(DESeq(make(md4, ~ grp)))
  for (tp in plan$times) {
    ref <- results(cells, contrast = c("grp", paste0("protein_", tp), paste0("control_", tp)), alpha = 0.05)
    stopifnot(gap(ref$log2FoldChange, got[[tp]]$log2FoldChange) < 1e-3,
              gap(ref$pvalue, got[[tp]]$pvalue) < 1e-3)
  }
  # Interaction is the late effect minus the early effect, and tracks the simulated truth.
  stopifnot(gap(got$interaction$log2FoldChange,
                got$T2hr$log2FoldChange - got$T30min$log2FoldChange) < 1e-8,
            cor(got$interaction$log2FoldChange, s$delta, use = "complete.obs") > 0.6)
  message(sprintf("ok: %d per cell, normalization factors %d, %d genes outlier-replaced",
                  case[["n"]], case[["nf"]], replaced))
}
message("Timecourse real-fit checks passed")
