# Fit sample-level, exploratory edgeR models using original pseudobulk UMI.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
directory <- dirname(script)
arguments <- commandArgs(trailingOnly = TRUE)
rank_only <- length(arguments) > 0L
if (rank_only) {
  if (length(arguments) == 2L && arguments[1] == "--astro-ranks-only") {
    rank_lineage <- "astrocyte_primary"
  } else if (length(arguments) == 3L && arguments[1] == "--lineage-ranks-only") {
    rank_lineage <- arguments[2]
  } else {
    stop("Usage: fit_pseudobulk.R [--astro-ranks-only path.tsv.gz | --lineage-ranks-only lineage path.tsv.gz]")
  }
}
local_library <- normalizePath(file.path(directory, "..", "01_data_prep", "r-library"), mustWork = TRUE)
if (.Platform$OS.type == "windows") local_library <- shortPathName(local_library)
.libPaths(c(local_library, .libPaths()))
directory <- file.path(directory, "data")

read_tsv <- function(file) {
  path <- file.path(directory, file)
  if (endsWith(path, ".gz")) path <- gzfile(path)
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
}
write_tsv <- function(table, file) {
  write.table(table, file.path(directory, file), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

counts <- read_tsv("pseudobulk_counts.tsv.gz")
metadata <- read_tsv("pseudobulk_libraries.tsv")
if (rank_only && !rank_lineage %in% metadata$lineage) stop("Rank export lineage missing from library manifest.")
candidate_detection <- read_tsv("candidate_detection.tsv")
stopifnot(!anyDuplicated(counts$feature_id), !anyDuplicated(metadata$library_id),
          identical(colnames(counts)[-(1:2)], metadata$library_id),
          setequal(metadata$condition, c("Control", "CUMS")))
feature_info <- counts[c("feature_id", "gene_symbol")]
counts <- as.matrix(counts[metadata$library_id])
rownames(counts) <- feature_info$feature_id
stopifnot(all(is.finite(counts)), all(counts >= 0), all(counts == floor(counts)),
          all(colSums(counts) == metadata$total_umi))

fit_model <- function(meta) {
  batch <- factor(meta$batch)
  condition <- factor(meta$condition, levels = c("Control", "CUMS"))
  stopifnot(all(table(condition) >= 2L))
  design <- if (nlevels(batch) > 1L) model.matrix(~ batch + condition) else model.matrix(~ condition)
  rownames(design) <- meta$library_id
  stopifnot(qr(design)$rank == ncol(design), nrow(design) > ncol(design))

  y <- edgeR::DGEList(counts[, meta$library_id, drop = FALSE])
  keep <- edgeR::filterByExpr(y, design = design)
  y <- edgeR::normLibSizes(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
  fit <- edgeR::glmQLFit(y, design = design, robust = TRUE)
  results <- edgeR::glmQLFTest(fit, coef = "conditionCUMS")$table
  p_value <- results$PValue
  stopifnot(all(is.finite(p_value)), all(is.finite(results$logFC)), all(p_value >= 0 & p_value <= 1))
  results$FDR <- p.adjust(p_value, method = "BH")
  list(results = results, norm = y$samples, design = design, raw_model = meta)
}

summarize_fit <- function(model, fit_id) {
  results <- model$results
  meta <- model$raw_model
  data.frame(lineage = meta$lineage[1], fit_id = fit_id, n_samples = nrow(meta),
             n_control = sum(meta$condition == "Control"), n_cums = sum(meta$condition == "CUMS"),
             residual_df_design = nrow(model$design) - ncol(model$design),
             biological_unit_status = paste(unique(meta$biological_unit_status), collapse = ","),
             genes_tested = nrow(results), nominal_p_below_0_05 = sum(results$PValue < 0.05),
             fdr_below_0_05 = sum(results$FDR < 0.05), fdr_below_0_10 = sum(results$FDR < 0.10),
             min_fdr = min(results$FDR))
}

summaries <- list()
library_qc <- list()
candidate_overview <- list()
candidate_expression <- list()
for (lineage in unique(metadata$lineage)) {
  if (rank_only && lineage != rank_lineage) next
  meta <- metadata[metadata$lineage == lineage, ]
  stopifnot(!anyDuplicated(meta$sample_id))
  main <- fit_model(meta)
  fits_without <- setNames(lapply(meta$sample_id, function(sample) {
    fit_model(meta[meta$sample_id != sample, ])
  }), paste0("without_", meta$sample_id))
  if (rank_only) {
    fits <- c(list(main = main), fits_without)
    ranks <- do.call(rbind, Map(function(fit, fit_id) {
      r <- fit$results
      stopifnot(all(r$PValue[r$F < 0] == 1))
      data.frame(fit_id = fit_id, feature_id = rownames(r), logFC = r$logFC,
                 signed_ql = sign(r$logFC) * sqrt(pmax(r$F, 0)))
    }, fits, names(fits)))
    stream <- gzfile(tail(arguments, 1L), "wt")
    write.table(ranks, stream, sep = "\t", row.names = FALSE, quote = FALSE)
    close(stream)
    cat("Exported complete rankings for ", lineage, ".\n", sep = "")
    quit(save = "no")
  }
  batch2_meta <- meta[meta$batch == 2L, ]
  batch2 <- fit_model(batch2_meta)

  results <- main$results
  id <- rownames(results)
  align_result <- function(fit, column) fit$results[[column]][match(id, rownames(fit$results))]
  leave_one_out <- do.call(cbind, lapply(fits_without, align_result, column = "logFC"))
  colnames(leave_one_out) <- paste0("logFC_", colnames(leave_one_out))
  sensitivity_fdr <- do.call(cbind, lapply(fits_without, align_result, column = "FDR"))
  colnames(sensitivity_fdr) <- paste0("FDR_", colnames(sensitivity_fdr))
  stability <- data.frame(loo_n_tested = rowSums(!is.na(leave_one_out)),
                          loo_n_same_direction = rowSums(sign(leave_one_out) == sign(results$logFC), na.rm = TRUE))
  results <- data.frame(feature_info[match(id, feature_info$feature_id), ], results, stability,
                        leave_one_out, logFC_batch2_only = align_result(batch2, "logFC"), sensitivity_fdr,
                        FDR_batch2_only = align_result(batch2, "FDR"), check.names = FALSE)
  results <- results[order(results$PValue, results$feature_id), ]
  write_tsv(results, paste0(lineage, "_de.tsv"))

  summaries[[lineage]] <- do.call(rbind, c(list(summarize_fit(main, "main")),
      Map(summarize_fit, fits_without, names(fits_without)), list(summarize_fit(batch2, "batch2_only"))))
  stopifnot(identical(rownames(main$norm), meta$library_id))
  lib <- data.frame(meta, model_library_umi = main$norm$lib.size,
                    tmm_factor = main$norm$norm.factors,
                    effective_library_umi = main$norm$lib.size * main$norm$norm.factors)
  library_qc[[lineage]] <- lib

  panel <- candidate_detection[candidate_detection$library_id %in% meta$library_id, ]
  stopifnot(all(panel$feature_id %in% feature_info$feature_id),
            !anyDuplicated(panel[c("feature_id", "library_id")]),
            setequal(panel$library_id, meta$library_id),
            nrow(panel) == nrow(meta) * length(unique(panel$feature_id)))
  by_sample <- lib[match(panel$library_id, lib$library_id), ]
  raw <- counts[cbind(match(panel$feature_id, rownames(counts)), match(panel$library_id, colnames(counts)))]
  candidate_expression[[lineage]] <- data.frame(lineage = lineage, sample_id = by_sample$sample_id,
      condition = by_sample$condition, batch = by_sample$batch, nuclei = by_sample$nuclei, panel,
      raw_umi = raw, tmm_cpm = raw / by_sample$effective_library_umi * 1e6)

  candidate_ids <- unique(panel[c("feature_id", "gene_symbol")])
  matched <- match(candidate_ids$feature_id, results$feature_id)
  candidate_overview[[lineage]] <- data.frame(lineage = lineage, candidate_ids,
      tested = !is.na(matched), results[matched, setdiff(names(results), names(candidate_ids))])
}

write_tsv(do.call(rbind, summaries), "model_summary.tsv")
write_tsv(do.call(rbind, library_qc), "library_qc.tsv")
write_tsv(do.call(rbind, candidate_overview), "candidate_de.tsv")
write_tsv(do.call(rbind, candidate_expression), "candidate_expression.tsv")
cat("Completed batch-adjusted edgeR models and sample sensitivity analyses using edgeR ",
    as.character(getNamespaceVersion("edgeR")), ".\n", sep = "")
