# A saturated 2 x 2 model. Order is explicit so neither sign depends on sorting.
prepare_timecourse <- function(metadata, params) {
  times <- strsplit(params$timepoints, ",", fixed = TRUE)[[1]]
  arms <- c(params$ref_level, params$treated_level)
  valid_pair <- function(x) {
    length(x) == 2L && !anyNA(x) && !anyDuplicated(tolower(x)) &&
      all(grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", x))
  }
  if (!valid_pair(times) || "interaction" %in% tolower(times) ||
      endsWith(params$timepoints, ",") || !valid_pair(arms))
    stop("Supply two distinct timepoints and explicit reference and treated levels.")
  if (!is.null(params$contrast) || !is.null(params$design) ||
      !is.null(params$reduced) || !identical(params$test, "Wald"))
    stop("timepoints supplies its own design, contrasts and LRT. Leave design, contrast and reduced null and test Wald.")
  arm <- params$group_col
  if (!arm %in% names(metadata) || !identical(make.names(arm), arm) ||
      arm %in% c("timepoint", ".cell") || !"timepoint" %in% names(metadata))
    stop("Provide a timepoint column and a separate treatment group_col.")
  metadata$timepoint <- factor(metadata$timepoint, levels = times)
  metadata[[arm]] <- factor(metadata[[arm]], levels = arms)
  if (anyNA(metadata$timepoint) || anyNA(metadata[[arm]]) ||
      any(table(metadata$timepoint, metadata[[arm]]) < 2L))
    stop("Check levels and replication. Expected at least two samples in each of the four cells.")
  metadata$.cell <- interaction(metadata$timepoint, metadata[[arm]], sep = " / ")
  list(metadata = metadata, times = times, arms = arms,
       full = reformulate(paste("timepoint *", arm)),
       reduced = reformulate(c("timepoint", arm)))
}

timecourse_results <- function(dds, plan, alpha) {
  # With treatment coding: intercept, time, treatment, time:treatment.
  # Check the fitted basis before using positional contrasts.
  x <- attr(dds, "modelMatrix")
  expected <- model.matrix(plan$full, plan$metadata,
                           contrasts.arg = setNames(rep(list("contr.treatment"), 2),
                                                   all.vars(plan$full)))
  if (!identical(dim(x), dim(expected)) || !all(x == expected) || ncol(x) != 4L)
    stop("Unexpected DESeq2 model matrix for timecourse contrasts.")
  early <- results(dds, contrast = c(0, 0, 1, 0), alpha = alpha)
  late <- results(dds, contrast = c(0, 0, 1, 1), alpha = alpha)
  # Full LRT pipeline, so outlier replacement (7 or more samples per cell) is applied
  # exactly as in the Wald fits. nbinomLRT() alone would go back to the unreplaced counts.
  # Size factors or normalization factors already on dds are reused.
  lrt <- DESeq(dds, test = "LRT", reduced = plan$reduced, quiet = TRUE)
  delta <- results(lrt, name = resultsNames(lrt)[4], alpha = alpha)
  setNames(list(early, late, delta), c(plan$times, "interaction"))
}
