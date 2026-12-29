# Screen prespecified module members on the saved, sample-balanced CUMS networks.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
here <- dirname(normalizePath(script, mustWork = TRUE))
project <- dirname(dirname(here))
local_lib <- file.path(project, "01_data_prep", "r-library")
if (.Platform$OS.type == "windows") local_lib <- shortPathName(local_lib)
.libPaths(c(local_lib, .libPaths()))
RhpcBLASctl::omp_set_num_threads(1L)
RhpcBLASctl::blas_set_num_threads(1L)

args <- commandArgs(trailingOnly = TRUE)
lineages <- c("astrocyte_primary", "mature_oligodendrocyte_comparator")
stopifnot(length(args) == 1L, args[[1L]] %in% lineages)
lineage <- args[[1L]]
original <- file.path(dirname(here), "protein_folding")
read_tsv <- function(path) read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
genes <- read_tsv(file.path(project, "15_manuscript", "gene_sets.tsv"))
module <- genes$ensembl_id[genes$shared_15]
fixed <- genes$ensembl_id[genes$fixed_155]
symbols <- c("Hsp90b1", "Pdia3", "Dnajc3", "Hspa5", "Fkbp5")
targets <- setNames(genes$ensembl_id[match(symbols, genes$gene_symbol)], symbols)
stopifnot(length(module) == 15L, length(fixed) == 155L, all(targets %in% module))

match_references <- function(id, metrics) {
  target <- metrics[match(id, metrics$feature_id), ]
  pool <- metrics[!metrics$feature_id %in% fixed &
                    metrics$mean_cpm > 0 & metrics$outgoing_strength > 0, ]
  if (target$outgoing_strength <= 0 || target$mean_cpm <= 0) return(character())
  log_cpm <- log2(pool$mean_cpm / target$mean_cpm)
  detection <- pool$detection - target$detection
  log_strength <- log2(pool$outgoing_strength / target$outgoing_strength)
  eligible <- abs(log_cpm) <= 1.5 & abs(detection) <= 0.12 & abs(log_strength) <= 1.5
  distance <- sqrt((log_cpm / 1.5)^2 + (detection / 0.12)^2 + (log_strength / 1.5)^2)
  refs <- pool$feature_id[eligible]
  head(refs[order(distance[eligible], refs)], 24L)
}

evaluate_run <- function(run) {
  run_dir <- file.path(original, "data", lineage, "runs", run$run_id)
  wt <- readRDS(file.path(run_dir, "wt_network.rds"))
  metrics <- read_tsv(file.path(run_dir, "network_metrics.tsv"))
  ids <- rownames(wt)
  stopifnot(all(module %in% ids), identical(ids, colnames(wt)),
            identical(ids, metrics$feature_id))
  matched <- lapply(targets, match_references, metrics = metrics)
  eligible <- lengths(matched) >= 19L
  perturbed <- unique(c(unname(targets[eligible]), unlist(matched[eligible], use.names = FALSE)))
  distances <- setNames(lapply(perturbed, function(id) {
    ko <- wt
    ko[id, ] <- 0
    set.seed(run$seed + 97L)
    aligned <- scTenifoldNet::manifoldAlignment(wt, ko, d = 2L, nCores = 1L)
    n <- nrow(wt)
    before <- aligned[seq_len(n), , drop = FALSE]
    after <- aligned[seq_len(n) + n, , drop = FALSE]
    stopifnot(all(is.finite(aligned)), identical(rownames(before), paste0("X_", ids)),
              identical(rownames(after), paste0("Y_", ids)))
    setNames(sqrt(rowSums((before - after)^2)), ids)
  }), perturbed)

  anchor <- unname(targets[["Hspa5"]])
  if (anchor %in% perturbed) {
    saved <- read.delim(gzfile(file.path(run_dir, "candidate_distances.tsv.gz")))
    saved <- saved[saved$candidate_id == anchor, ]
    expected <- saved$distance[match(ids, saved$feature_id)]
    stopifnot(all(is.finite(expected)),
              cor(distances[[anchor]], expected, method = "spearman") > 0.99)
  }

  result <- lapply(seq_along(targets), function(i) {
    id <- targets[[i]]
    refs <- matched[[i]]
    comparison <- c(id, refs)
    if (eligible[[i]]) {
      background <- setdiff(ids, comparison)
      endpoint <- setdiff(module, id)
      stopifnot(all(endpoint %in% background))
      scores <- vapply(distances[comparison], function(dist) {
        pct <- (rank(dist[background], ties.method = "average") - 1) /
          (length(background) - 1)
        mean(pct[match(endpoint, background)])
      }, numeric(1L))
      reference_scores <- scores[-1L]
      percentile <- mean((reference_scores < scores[[1L]]) +
                           0.5 * (reference_scores == scores[[1L]]))
      excess <- scores[[1L]] - median(reference_scores)
    } else {
      scores <- rep(NA_real_, length(comparison))
      percentile <- excess <- NA_real_
    }
    data.frame(lineage = lineage, run_id = run$run_id, candidate = symbols[[i]],
               candidate_id = id, reference_n = length(refs),
               score_percentile = percentile, excess_over_reference_median = excess,
               perturbation_id = comparison, perturbation_symbol = metrics$gene_symbol[
                 match(comparison, ids)], role = c("candidate", rep("reference", length(refs))),
               module_mean_distance_percentile = unname(scores))
  })
  cat(lineage, run$run_id, length(perturbed), "perturbations", "\n")
  do.call(rbind, result)
}

runs <- read_tsv(file.path(original, "runs.tsv"))
runs <- runs[runs$scenario == "main", ]
stopifnot(nrow(runs) == 5L)
results <- do.call(rbind, lapply(seq_len(nrow(runs)), function(i) evaluate_run(runs[i, ])))
write.table(results, file.path(here, paste0(lineage, "_scores.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
