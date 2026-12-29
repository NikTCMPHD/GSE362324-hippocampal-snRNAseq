if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
project <- "hippocampus_stress"
analysis_dir <- file.path(project, "11_external_perturbation", "data")
library_dir <- normalizePath(file.path(project, "01_data_prep", "r-library"), mustWork = TRUE)
.libPaths(c(if (.Platform$OS.type == "windows") shortPathName(library_dir) else library_dir,
              .libPaths()))

save_table <- function(table, name) {
  write.table(table, file.path(analysis_dir, name), sep = "\t", quote = FALSE, row.names = FALSE)
}

meta <- read.delim(file.path(analysis_dir, "samples.tsv"))
x <- as.matrix(read.delim(gzfile(file.path(analysis_dir, "counts.tsv.gz")), row.names = 1L))
stopifnot(identical(colnames(x), meta$sample), all(colSums(x) == meta$total_reads),
          !anyDuplicated(meta$gsm), all(with(meta, table(cell, genotype, treatment)) == 3L))
group <- factor(with(meta, paste(cell, genotype, treatment, sep = "_")))
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
rownames(design) <- meta$sample

locked <- read.delim(file.path(project, "07_protein_folding_scope", "data",
                               "protein_folding_cross_lineage_genes.tsv"))
sets <- list(fixed_155 = locked$feature_id,
             shared_15 = with(locked, feature_id[n_leading_edge == 4 & n_stable_positive == 4]))
stopifnot(identical(unname(lengths(sets)), c(155L, 15L)))

# Estimate compositional offsets within each cell type and keep the same tested genes in both.
y <- edgeR::DGEList(x, group = group)
cell_columns <- split(seq_len(ncol(y)), meta$cell)
detectable <- lapply(cell_columns, function(cols) {
  edgeR::filterByExpr(y[, cols], group = droplevels(group[cols]))
})
common <- Reduce(`&`, detectable)
joint <- y[common, , keep.lib.sizes = FALSE]
normalize <- function(method) {
  result <- joint
  for (cols in cell_columns) {
    fitted <- edgeR::normLibSizes(result[, cols], method = method)
    result$samples$norm.factors[cols] <- fitted$samples$norm.factors
  }
  edgeR::cpm(result, log = TRUE, prior.count = 2)
}
expression <- normalize("TMM")
expression_uq <- normalize("upperquartile")
members <- lapply(sets, function(ids) which(rownames(expression) %in% ids))
stopifnot(all(lengths(members) >= pmax(10L, ceiling(0.7 * lengths(sets)))))

contrasts <- limma::makeContrasts(
  astro_WT = astrocytes_WT_TM - astrocytes_WT_C,
  neuron_WT = neurons_WT_TM - neurons_WT_C,
  astro_minus_neuron_WT = (astrocytes_WT_TM - astrocytes_WT_C) -
    (neurons_WT_TM - neurons_WT_C),
  astro_KO = astrocytes_KO_TM - astrocytes_KO_C,
  neuron_KO = neurons_KO_TM - neurons_KO_C,
  astro_KO_minus_WT = (astrocytes_KO_TM - astrocytes_KO_C) -
    (astrocytes_WT_TM - astrocytes_WT_C),
  neuron_KO_minus_WT = (neurons_KO_TM - neurons_KO_C) -
    (neurons_WT_TM - neurons_WT_C),
  cell_by_genotype_by_stress = ((astrocytes_KO_TM - astrocytes_KO_C) -
    (astrocytes_WT_TM - astrocytes_WT_C)) - ((neurons_KO_TM - neurons_KO_C) -
    (neurons_WT_TM - neurons_WT_C)),
  levels = design
)

module_contrast <- function(score, contrast) {
  samples <- split(score, group)
  n <- lengths(samples)
  means <- vapply(samples, mean, numeric(1))
  variances <- vapply(samples, var, numeric(1))
  parts <- contrast^2 * variances / n
  standard_error <- sqrt(sum(parts))
  df <- sum(parts)^2 / sum(parts^2 / (n - 1L))
  effect <- sum(contrast * means)
  limit <- qt(0.975, df) * standard_error
  c(effect_log2 = effect, low_95 = effect - limit, high_95 = effect + limit,
    df = df, p = 2 * pt(-abs(effect / standard_error), df))
}

gene_fit <- limma::contrasts.fit(limma::lmFit(expression, design), contrasts)
effect <- gene_fit$coefficients
result_rows <- list()
concordance_rows <- list()
score_rows <- list()
for (label in names(sets)) {
  ids <- members[[label]]
  score <- colMeans(expression[ids, , drop = FALSE])
  score_uq <- colMeans(expression_uq[ids, , drop = FALSE])
  score_rows[[label]] <- cbind(meta, set = label, tmm_mean_log2cpm = score,
                               upperquartile_mean_log2cpm = score_uq)
  cums <- locked[match(rownames(expression)[ids], locked$feature_id), ]
  for (comparison in colnames(contrasts)) {
    contrast <- contrasts[, comparison]
    stats <- module_contrast(score, contrast)
    stats_uq <- module_contrast(score_uq, contrast)
    loo <- vapply(seq_along(score), function(i) {
      values <- split(score[-i], group[-i])
      sum(contrast * vapply(values, mean, numeric(1)))
    }, numeric(1))
    competitive <- limma::camera(expression, index = list(module = ids), design = design,
                                 contrast = contrast, inter.gene.cor = NA_real_)
    result_rows[[length(result_rows) + 1L]] <- data.frame(
      set = label, comparison, genes = length(sets[[label]]), tested = length(ids),
      as.list(stats), up = sum(effect[ids, comparison] > 0), down = sum(effect[ids, comparison] < 0),
      effect_upperquartile = unname(stats_uq["effect_log2"]),
      p_upperquartile = unname(stats_uq["p"]),
      loo_min = min(loo), loo_max = max(loo), camera_direction = competitive$Direction,
      camera_p = competitive$PValue, row.names = NULL
    )
  }
  for (pair in list(c("astro_WT", "astrocytes_beta"),
                    c("neuron_WT", "excitatory_neurons_beta"))) {
    reference <- cums[[pair[2]]]
    external <- effect[ids, pair[1]]
    valid <- is.finite(reference)
    concordance_rows[[length(concordance_rows) + 1L]] <- data.frame(
      set = label, comparison = pair[1], our_effect = pair[2], shared_estimable = sum(valid),
      same_direction = sum(sign(external[valid]) == sign(reference[valid])),
      spearman_rho = cor(external[valid], reference[valid], method = "spearman")
    )
  }
}

results <- do.call(rbind, result_rows)
results$holm_p <- p.adjust(results$p, "holm")
results$camera_holm_p <- p.adjust(results$camera_p, "holm")
results$holm_p_upperquartile <- p.adjust(results$p_upperquartile, "holm")
save_table(results, "module_contrasts.tsv")
save_table(do.call(rbind, score_rows), "module_scores.tsv")
save_table(do.call(rbind, concordance_rows), "gene_concordance.tsv")
idx <- match(locked$feature_id, rownames(expression))
save_table(cbind(locked[c("feature_id", "gene_symbol")],
                 shared_15 = locked$feature_id %in% sets$shared_15,
                 tested = !is.na(idx), effect[idx, , drop = FALSE]),
           "module_gene_effects.tsv")
