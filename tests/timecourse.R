# Base R contract test. No biological data, DESeq2 fitting or network calls.
source("scripts/timecourse.R")
md <- read.csv("examples/sample_table_c2c12.csv", row.names = 1)
params <- list(timepoints = "T30min,T2hr", group_col = "condition",
               ref_level = "control", treated_level = "protein", test = "Wald")
stopifnot(all(table(md$condition, md$timepoint) == 3L))
# Stand-ins capture the exact weights, reduced formula and LRT coefficient.
results <- function(object, contrast, name, alpha) {
  stopifnot(alpha == 0.05)
  if (!missing(contrast)) return(sum(object * contrast))
  stopifnot(identical(name, "interaction"), isTRUE(attr(object, "lrt")))
  object[4]
}
resultsNames <- function(object) c("intercept", "time", "protein", "interaction")
# The interaction must come from the full DESeq() LRT pipeline (see tests/timecourse_deseq2.R).
nbinomLRT <- function(...) stop("use DESeq(test = \"LRT\") so outlier replacement is kept")
DESeq <- function(object, test, reduced, quiet) {
  stopifnot(identical(test, "LRT"),
            identical(attr(terms(reduced), "term.labels"), c("timepoint", "condition")))
  attr(object, "lrt") <- TRUE
  object
}
# Cell means on the log2 scale. 30 min effect +2, 2 hr effect -1.
md <- md[c(12:7, 1:6), ]
values <- with(md, ifelse(timepoint == "T30min", 3, 9) +
                (condition == "protein") * ifelse(timepoint == "T30min", 2, -1))
check <- function(params, expected) {
  plan <- prepare_timecourse(md, params)
  x <- model.matrix(plan$full, plan$metadata)
  stopifnot(qr(x)$rank == 4L, qr(model.matrix(plan$reduced, plan$metadata))$rank == 3L)
  beta <- structure(as.numeric(qr.solve(x, values)), modelMatrix = x)
  actual <- unlist(timecourse_results(beta, plan, 0.05))
  stopifnot(isTRUE(all.equal(actual, expected)))
}
check(params, c(T30min = 2, T2hr = -1, interaction = -3))
check(modifyList(params, list(timepoints = "T2hr,T30min")),
      c(T2hr = -1, T30min = 2, interaction = 3))
check(modifyList(params, list(ref_level = "protein", treated_level = "control")),
      c(T30min = -2, T2hr = 1, interaction = 3))
reject <- function(metadata, overrides = list()) {
  stopifnot(inherits(try(prepare_timecourse(metadata, modifyList(params, overrides)),
                         silent = TRUE), "try-error"))
}
reject(md[-(1:3), ])
reject(md, list(timepoints = "T2hr,T2hr"))
reject(md, list(contrast = "condition,protein,control"))
reject(md, list(design = "~ plate + timepoint * condition"))
reject(md, list(treated_level = "wrong"))
message("Timecourse checks passed")
