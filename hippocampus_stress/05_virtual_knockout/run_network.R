# Build one balanced WT network, then simulate every target and reference on it.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
directory <- dirname(script)
local_lib <- normalizePath(file.path(directory, "..", "01_data_prep", "r-library"), mustWork = TRUE)
if (.Platform$OS.type == "windows") local_lib <- shortPathName(local_lib)
.libPaths(c(local_lib, .libPaths()))
RhpcBLASctl::omp_set_num_threads(1L)
RhpcBLASctl::blas_set_num_threads(1L)

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:3)
runs_file <- if (length(args) == 3L) args[3L] else file.path(directory, "runs.tsv")
runs <- read.delim(runs_file, stringsAsFactors = FALSE)
stopifnot(args[1L] %in% runs$run_id, !anyDuplicated(runs$run_id))
run <- runs[runs$run_id == args[1L], ]
data_dir <- if (length(args) >= 2L) args[2L] else file.path(directory, "data")
stopifnot(dir.exists(data_dir))
out <- file.path(data_dir, "runs", run$run_id)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

read_tsv <- function(file) read.delim(file.path(data_dir, file), stringsAsFactors = FALSE, check.names = FALSE)
write_tsv <- function(table, file) {
  path <- file.path(out, file)
  if (endsWith(file, ".gz")) {
    path <- gzfile(path, "wt")
    on.exit(close(path))
  }
  write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE)
}

features <- read_tsv("network_features.tsv")
nuclei <- read_tsv("network_nuclei.tsv")
profiles <- read_tsv("expression_profiles.tsv")
features <- features[features$in_network == 1L, ]
sample_ids <- strsplit(run$samples, ",", fixed = TRUE)[[1L]]
target_ids <- features$feature_id[match(strsplit(run$candidate_symbols, ",", fixed = TRUE)[[1L]], features$gene_symbol)]
all_targets <- features$feature_id[features$target == 1L]
module_ids <- features$feature_id[features$in_module == 1L]
stopifnot(all(target_ids %in% all_targets), length(module_ids) >= 98L)

handle <- hdf5r::H5File$new(file.path(data_dir, "network_counts.h5"), mode = "r")
counts <- handle[["counts_nuclei_by_genes"]][, ]
stopifnot(identical(as.character(handle[["feature_ids"]][]), features$feature_id),
          identical(as.character(handle[["barcodes"]][]), nuclei$barcode),
          all(dim(counts) == c(nrow(features), nrow(nuclei))), all(colSums(counts) <= nuclei$total_umi))
handle$close_all()
rownames(counts) <- features$feature_id
colnames(counts) <- nuclei$barcode

available <- setNames(lapply(sample_ids, function(s) which(nuclei$sample_id == s)), sample_ids)
stopifnot(all(lengths(available) >= run$nuclei_per_sample))
means <- sapply(sample_ids, function(s) {
  sdata <- profiles[profiles$sample_id == s, ]
  stopifnot(identical(sdata$feature_id, features$feature_id))
  sdata$mean_cpm
})
detection <- sapply(sample_ids, function(s) profiles$detected_fraction[profiles$sample_id == s])
stopifnot(all(rowMeans(detection)[match(target_ids, features$feature_id)] >= 0.05))

set.seed(run$seed)
if ("depth_stratum" %in% names(nuclei)) {
  bins <- sort(unique(nuclei$depth_stratum))
  by_bin <- lapply(available, function(ids) lapply(bins, function(bin) ids[nuclei$depth_stratum[ids] == bin]))
  capacity <- apply(vapply(by_bin, lengths, integer(length(bins))), 1L, min)
  stopifnot(sum(capacity) >= run$nuclei_per_sample)
  ideal <- run$nuclei_per_sample * capacity / sum(capacity)
  quota <- floor(ideal)
  remainder <- as.integer(run$nuclei_per_sample - sum(quota))
  extras <- order(-(ideal - quota), bins)[seq_len(remainder)]
  quota[extras] <- quota[extras] + 1L
  stopifnot(all(quota <= capacity), sum(quota) == run$nuclei_per_sample)
  sample_strata <- function(group) unlist(Map(function(ids, n) {
    ids[sample.int(length(ids), n, replace = FALSE)]
  }, group, quota))
  draws <- replicate(6L, unlist(lapply(by_bin, sample_strata)), simplify = FALSE)
  stopifnot(all(vapply(draws, function(d) {
    matrix <- table(factor(nuclei$sample_id[d], levels = sample_ids), factor(nuclei$depth_stratum[d], levels = bins))
    all(sweep(matrix, 2L, quota, "-") == 0)
  }, logical(1L))))
} else {
  draws <- replicate(6L, unlist(lapply(available, sample, size = run$nuclei_per_sample, replace = FALSE)), simplify = FALSE)
}
stopifnot(all(vapply(draws, function(d) all(table(nuclei$sample_id[d]) == run$nuclei_per_sample) &&
                        !anyDuplicated(d), logical(1L))))
networks <- lapply(draws, function(columns) {
  cpm <- sweep(counts[, columns, drop = FALSE], 2L, nuclei$total_umi[columns], "/") * 1e6
  scTenifoldNet::pcNet(cpm, nComp = 3L, scaleScores = TRUE, symmetric = FALSE, q = 0.90, nCores = 1L)
})
tensor <- scTenifoldNet::tensorDecomposition(networks, K = 3L, nDecimal = 3L, maxIter = 1000L,
                                              maxError = 1e-5, seed = run$seed)
wt <- t(as.matrix(tensor$X))
diag(wt) <- 0
stopifnot(identical(rownames(wt), features$feature_id), identical(rownames(wt), colnames(wt)), all(is.finite(wt)))

metrics <- data.frame(feature_id = features$feature_id, gene_symbol = features$gene_symbol,
                      mean_cpm = rowMeans(means), detection = rowMeans(detection),
                      outgoing_strength = rowSums(abs(wt)), outgoing_edges = rowSums(wt != 0),
                      in_module = features$in_module, target = features$target)
pool <- metrics$in_module == 0L & metrics$target == 0L & metrics$outgoing_strength > 0 & metrics$mean_cpm > 0
matched <- setNames(lapply(target_ids, function(id) {
  target <- metrics[metrics$feature_id == id, ]
  refs <- metrics[pool, ]
  refs$target_id <- id
  refs$delta_log2_cpm <- log2(refs$mean_cpm / target$mean_cpm)
  refs$delta_detection <- refs$detection - target$detection
  refs$delta_log2_strength <- log2(refs$outgoing_strength / target$outgoing_strength)
  refs$matching_distance <- sqrt((refs$delta_log2_cpm / 1.5)^2 + (refs$delta_detection / 0.12)^2 +
                                  (refs$delta_log2_strength / 1.5)^2)
  refs <- refs[abs(refs$delta_log2_cpm) <= 1.5 & abs(refs$delta_detection) <= 0.12 &
                 abs(refs$delta_log2_strength) <= 1.5, ]
  refs <- refs[order(refs$matching_distance, refs$feature_id), ]
  head(refs, 24L)
}), target_ids)
references <- do.call(rbind, matched)
test_genes <- unique(c(target_ids, references$feature_id))
background <- setdiff(features$feature_id, c(all_targets, references$feature_id))
stopifnot(all(module_ids %in% background))

distances <- setNames(lapply(test_genes, function(gene) {
  if (all(wt[gene, ] == 0)) return(rep(NA_real_, nrow(wt)))
  ko <- wt
  ko[gene, ] <- 0
  set.seed(run$seed + 97L)
  aligned <- scTenifoldNet::manifoldAlignment(wt, ko, d = 2L, nCores = 1L)
  n <- nrow(wt)
  stopifnot(all(is.finite(aligned)), nrow(aligned) == 2L*n, ncol(aligned) == 2L)
  a <- aligned[seq_len(n), , drop = FALSE]
  b <- aligned[seq_len(n) + n, , drop = FALSE]
  stopifnot(identical(rownames(a), paste0("X_", rownames(wt))), identical(rownames(b), paste0("Y_", rownames(wt))))
  value <- sqrt(rowSums((a - b)^2))
  if (run$scenario == "pilot" && gene %in% target_ids) {
    native <- scTenifoldKnk::dRegulation(aligned, gKO = gene)
    stopifnot(isTRUE(all.equal(unname(value), native$distance[match(rownames(wt), native$gene)], tolerance = 1e-10)))
  }
  unname(value)
}), test_genes)

feature_order <- seq_len(nrow(wt))
names(feature_order) <- rownames(wt)
ranks <- lapply(distances, function(d) {
  value <- rep(NA_real_, length(d))
  indexes <- feature_order[background]
  if (all(is.finite(d[indexes]))) value[indexes] <- (rank(d[indexes], ties.method = "average") - 1) / (length(indexes) - 1)
  setNames(value, names(feature_order))
})
scores <- vapply(ranks, function(p) mean(p[module_ids]), numeric(1L))
references$module_mean_rank <- unname(scores[references$feature_id])
results <- do.call(rbind, lapply(target_ids, function(id) {
  r <- references[references$target_id == id & is.finite(references$module_mean_rank), ]
  score <- scores[[id]]
  r_score <- r$module_mean_rank
  m <- metrics[metrics$feature_id == id, ]
  percentile <- if (length(r_score) && is.finite(score)) mean((r_score < score) + 0.5 * (r_score == score)) else NA_real_
  upper_tail <- if (length(r_score) && is.finite(score)) (1 + sum(r_score >= score)) / (length(r_score) + 1) else NA_real_
  data.frame(run_id = run$run_id, scenario = run$scenario, seed = run$seed, candidate = m$gene_symbol,
             candidate_id = id, nuclei_per_sample = run$nuclei_per_sample, samples = run$samples,
             n_subnetworks = length(draws), module_nodes = length(module_ids), score_background = length(background),
             candidate_outgoing_edges = m$outgoing_edges, candidate_outgoing_strength = m$outgoing_strength,
             candidate_mean_cpm = m$mean_cpm, candidate_detection = m$detection,
             module_mean_rank = score, reference_n = length(r_score),
             reference_mean = if (length(r_score)) mean(r_score) else NA_real_,
             reference_median = if (length(r_score)) median(r_score) else NA_real_,
             reference_percentile = percentile, reference_upper_tail = upper_tail,
             matching_sufficient = length(r_score) >= 19L && is.finite(score))
}))

detail <- do.call(rbind, lapply(target_ids, function(id) {
  data.frame(run_id = run$run_id, candidate_id = id, feature_id = features$feature_id,
             gene_symbol = features$gene_symbol, in_module = features$in_module,
             distance = distances[[id]], rank_percentile = unname(ranks[[id]]))
}))
membership <- do.call(rbind, lapply(seq_along(draws), function(i) {
  data.frame(subnetwork = i, nuclei[draws[[i]], c("barcode", "sample_id")])
}))
write_tsv(membership, "draws.tsv.gz")
write_tsv(metrics, "network_metrics.tsv")
write_tsv(references, "matched_references.tsv")
write_tsv(detail, "candidate_distances.tsv.gz")
saveRDS(wt, file.path(out, "wt_network.rds"), compress = TRUE)
write_tsv(results, "run_result.tsv")
print(results[c("candidate", "module_mean_rank", "reference_n", "reference_percentile", "matching_sufficient")], row.names = FALSE)
