# Compare a fixed pathway score across reviewed hippocampal lineages.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
project <- "hippocampus_stress"
out <- file.path(project, "07_protein_folding_scope", "data")
lib <- normalizePath(file.path(project, "01_data_prep", "r-library"), mustWork = TRUE)
.libPaths(c(if (.Platform$OS.type == "windows") shortPathName(lib) else lib, .libPaths()))
read_tsv <- function(file) read.delim(file, check.names = FALSE, stringsAsFactors = FALSE)
write_tsv <- function(x, file) write.table(x, file.path(out, file), sep = "\t", quote = FALSE, row.names = FALSE)

meta <- read_tsv(file.path(out, "lineage_libraries.tsv"))
data <- read_tsv(gzfile(file.path(out, "lineage_counts.tsv.gz")))
counts <- as.matrix(data[meta$library_id])
stopifnot(identical(names(data)[-1L], meta$library_id), all(colSums(counts) == meta$total_umi),
          !anyDuplicated(data$feature_id), all(meta$nuclei >= 50L))
meta$condition <- factor(meta$condition, levels = c("Control", "CUMS"))
meta$batch <- factor(meta$batch)
lineages <- unique(meta$lineage)
index <- split(seq_len(nrow(meta)), factor(meta$lineage, levels = lineages))
reference_meta <- meta[index[[1L]], c("sample_id", "condition", "batch")]
core <- unique(meta$lineage[meta$status == "supported"])
reference <- c("astrocytes", "mature_oligodendrocytes")
stopifnot(length(core) == 6L, all(reference %in% core), all(lengths(index) == 6L))
for (idx in index) stopifnot(identical(meta$sample_id[idx], reference_meta$sample_id),
                              identical(meta$condition[idx], reference_meta$condition),
                              identical(meta$batch[idx], reference_meta$batch))
design <- model.matrix(~ batch + condition, reference_meta)

effective <- unlist(lapply(index, function(idx) {
  y <- edgeR::DGEList(counts[, idx, drop = FALSE])
  keep <- edgeR::filterByExpr(y, design = design)
  y <- edgeR::normLibSizes(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
  with(y$samples, lib.size * norm.factors)
}), use.names = FALSE)
membership <- read_tsv(file.path(project, "04_external_validation", "data", "shared_glial_pathway_membership.tsv"))
ids <- with(membership, feature_id[set == "protein_folding" & scale == "common_gene_z_score" & used])
rows <- match(ids, data$feature_id)
stopifnot(length(rows) == 155L, !anyNA(rows))
raw_cpm <- edgeR::cpm(counts, lib.size = effective)[rows, , drop = FALSE]
prior <- mean(effective) / mean(effective[meta$status != "subcluster"])
log_cpm <- edgeR::cpm(counts, lib.size = effective, log = TRUE, prior.count = prior)[rows, , drop = FALSE]
detected <- vapply(index, function(idx) rowSums(raw_cpm[, idx, drop = FALSE] >= 1) >= 2L, logical(length(rows)))
shared <- apply(detected[, core, drop = FALSE], 1L, all)
write_tsv(data.frame(feature_id = ids, detected, detected_in_all_core = shared), "lineage_module_coverage.tsv")

fit_effect <- function(score) {
  d <- data.frame(reference_meta, score)
  fit <- lm(score ~ batch + condition, data = d)
  term <- "conditionCUMS"
  beta <- unname(coef(fit)[term])
  ci <- confint(fit, term)
  by_batch <- vapply(split(d, d$batch), function(z) mean(z$score[z$condition == "CUMS"]) -
                       mean(z$score[z$condition == "Control"]), numeric(1L))
  omitted <- vapply(seq_len(nrow(d)), function(i) unname(coef(lm(score ~ batch + condition, data = d[-i, ]))[term]),
                    numeric(1L))
  data.frame(beta = beta, ci_low = ci[1L], ci_high = ci[2L], p = summary(fit)$coef[term, 4L],
             batch1_difference = by_batch[1L], batch2_difference = by_batch[2L],
             loo_same_direction = sum(sign(omitted) == sign(beta)), loo_min = min(omitted), loo_max = max(omitted))
}

model_scores <- function(mode, keep) {
  expression <- t(log_cpm[keep, , drop = FALSE])
  baseline <- expression[unlist(index[core]), , drop = FALSE]
  if (mode != "mean_log_cpm") {
    sds <- apply(baseline, 2L, sd)
    stopifnot(all(sds > 0))
    expression <- scale(expression, center = colMeans(baseline), scale = sds)
  }
  scores <- rowMeans(expression)
  by_group <- lapply(index, function(idx) scores[idx])
  models <- lapply(lineages, function(label) data.frame(mode = mode, lineage = label,
                    module_genes = sum(keep), detected_genes = sum(keep & detected[, label]),
                    min_nuclei = min(meta$nuclei[index[[label]]]), total_nuclei = sum(meta$nuclei[index[[label]]]),
                    fit_effect(by_group[[label]])))
  comparisons <- rbind(expand.grid(base = reference, comparator = setdiff(core, reference), stringsAsFactors = FALSE),
                       data.frame(base = reference[1L], comparator = reference[2L]))
  effects <- lapply(seq_len(nrow(comparisons)), function(i) {
    r <- comparisons[i, ]
    data.frame(mode = mode, r, fit_effect(by_group[[r$base]] - by_group[[r$comparator]]))
  })
  list(models = do.call(rbind, models), comparisons = do.call(rbind, effects),
       samples = data.frame(mode = mode, meta, score = scores))
}

result <- list(model_scores("fixed_155_common_z", rep(TRUE, length(ids))),
               model_scores("shared_detectable_common_z", shared),
               model_scores("mean_log_cpm", rep(TRUE, length(ids))))
models <- do.call(rbind, lapply(result, `[[`, "models"))
pairs <- do.call(rbind, lapply(result, `[[`, "comparisons"))
models$holm_p_within_mode <- NA_real_
for (mode in unique(models$mode)) {
  k <- models$mode == mode & models$lineage %in% core
  models$holm_p_within_mode[k] <- p.adjust(models$p[k], method = "holm")
}
pairs$holm_p_within_mode <- ave(pairs$p, pairs$mode, FUN = function(p) p.adjust(p, method = "holm"))
write_tsv(models, "lineage_effects.tsv")
write_tsv(pairs, "lineage_paired_effects.tsv")
write_tsv(do.call(rbind, lapply(result, `[[`, "samples")), "lineage_scores.tsv")
subclusters <- unique(meta$lineage[meta$status == "subcluster"])
fixed <- result[[1L]]$samples$score
equal_weight <- rowMeans(vapply(index[subclusters], function(idx) fixed[idx], numeric(nrow(reference_meta))))
write_tsv(data.frame(lineage = "excitatory_clusters_equal_weight", fit_effect(equal_weight)),
          "excitatory_cluster_sensitivity.tsv")
print(models[models$mode == "fixed_155_common_z", ], row.names = FALSE)
print(pairs[pairs$mode == "fixed_155_common_z", ], row.names = FALSE)
