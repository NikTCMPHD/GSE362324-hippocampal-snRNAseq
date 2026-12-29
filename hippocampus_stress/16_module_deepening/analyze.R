# Evaluate the frozen 15-gene module without modifying the original inputs.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
root <- "hippocampus_stress"
out <- file.path(root, "16_module_deepening")
lib <- normalizePath(file.path(root, "01_data_prep/r-library"), mustWork = TRUE)
.libPaths(c(if (.Platform$OS.type == "windows") shortPathName(lib) else lib, .libPaths()))
read <- function(path) read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
save_table <- function(x, name) {
  write.table(x, file.path(out, name), sep = "\t", row.names = FALSE, quote = FALSE)
}
membership <- read(file.path(root, "15_manuscript/gene_sets.tsv"))
fixed <- membership[membership$fixed_155, ]
module <- fixed[fixed$shared_15, ]
ids <- module$ensembl_id
symbols <- setNames(module$gene_symbol, ids)
stopifnot(nrow(fixed) == 155L, length(ids) == 15L, !anyDuplicated(fixed$ensembl_id))

sample_design <- function(meta) {
  meta$batch <- factor(meta$batch)
  meta$condition <- factor(meta$condition, c("Control", "CUMS"))
  model.matrix(~ batch + condition, meta)
}

library_offsets <- function(counts, design) {
  keep <- edgeR::filterByExpr(counts, design = design)
  y <- edgeR::normLibSizes(edgeR::DGEList(counts[keep, , drop = FALSE]), method = "TMM")
  with(y$samples, lib.size * norm.factors)
}

linear_effect <- function(score, design) {
  fit <- lm.fit(design, score)
  term <- "conditionCUMS"
  beta <- unname(fit$coefficients[term])
  se <- sqrt(sum(fit$residuals^2) / fit$df.residual * solve(crossprod(design))[term, term])
  margin <- qt(0.975, fit$df.residual) * se
  c(effect = beta, ci_low = beta - margin, ci_high = beta + margin)
}

welch_effect <- function(score, group, weights) {
  values <- split(score, group)
  n <- lengths(values)
  parts <- weights[names(values)]^2 * vapply(values, var, numeric(1)) / n
  df <- sum(parts)^2 / sum(parts^2 / (n - 1L))
  beta <- sum(weights[names(values)] * vapply(values, mean, numeric(1)))
  margin <- qt(0.975, df) * sqrt(sum(parts))
  c(effect = beta, ci_low = beta - margin, ci_high = beta + margin)
}

omissions <- c(list(full = character()), setNames(as.list(ids), paste0("omit_", symbols)),
                   list(omit_Fkbp5_and_Pdia3 = names(symbols)[symbols %in% c("Fkbp5", "Pdia3")]))
deletion_effects <- function(dataset, context, scale, expression, fit) {
  sub <- expression[ids, , drop = FALSE]
  stopifnot(all(is.finite(sub)))
  beta <- fit(colMeans(sub))[["effect"]]
  genes <- vapply(seq_len(nrow(sub)), function(i) fit(sub[i, ])[["effect"]], numeric(1))
  stopifnot(isTRUE(all.equal(beta, mean(genes))))
  contributions <- data.frame(dataset, context, scale, gene = unname(symbols),
                              gene_effect = genes, contribution = genes / length(ids))
  effects <- do.call(rbind, lapply(names(omissions), function(label) {
    omitted <- omissions[[label]]
    keep <- setdiff(ids, omitted)
    value <- fit(colMeans(sub[keep, , drop = FALSE]))
    data.frame(dataset, context, scale, scenario = label, genes = length(keep),
               as.list(value), effect_change = value[["effect"]] - beta,
               retained_percent = 100 * value[["effect"]] / beta)
  }))
  list(effects = effects, contributions = contributions)
}

discovery_dir <- file.path(root, "07_protein_folding_scope/data")
meta <- read(file.path(discovery_dir, "lineage_libraries.tsv"))
raw <- read(gzfile(file.path(discovery_dir, "lineage_counts.tsv.gz")))
counts <- as.matrix(raw[meta$library_id])
stopifnot(identical(colnames(counts), meta$library_id), all(colSums(counts) == meta$total_umi))
rownames(counts) <- raw$feature_id
by_lineage <- split(seq_len(nrow(meta)), factor(meta$lineage, levels = unique(meta$lineage)))
offsets <- numeric(nrow(meta))
for (columns in by_lineage) {
  offsets[columns] <- library_offsets(counts[, columns, drop = FALSE],
                                      sample_design(meta[columns, ]))
}
prior <- mean(offsets) / mean(offsets[meta$status != "subcluster"])
log_cpm <- edgeR::cpm(counts[ids, , drop = FALSE], lib.size = offsets, log = TRUE, prior.count = prior)
z_reference <- log_cpm[, meta$status == "supported", drop = FALSE]
z <- sweep(sweep(log_cpm, 1L, rowMeans(z_reference)), 1L, apply(z_reference, 1L, sd), "/")
main_lineages <- c("astrocytes", "mature_oligodendrocytes", "excitatory_neurons",
                   "neurons_subtype_unresolved")
results <- lapply(main_lineages, function(name) {
  i <- by_lineage[[name]]
  design <- sample_design(meta[i, ])
  deletion_effects("CUMS", name, "six_lineage_reference_z", z[, i, drop = FALSE],
                   function(score) linear_effect(score, design))
})

dg_dir <- file.path(root, "09_atlas_programs/data")
dg_counts <- read(gzfile(file.path(dg_dir, "dg_annotation_comparison_counts.tsv.gz")))
dg_meta <- read(file.path(dg_dir, "dg_annotation_comparison_libraries.tsv"))
published_dg <- read(file.path(dg_dir, "dg_annotation_comparison_effects.tsv"))
for (label in unique(dg_meta$annotation)) {
  d <- dg_meta[dg_meta$annotation == label, ]
  design <- sample_design(d)
  x <- as.matrix(dg_counts[d$library])
  rownames(x) <- dg_counts$gene_id
  stopifnot(all(colSums(x) == d$total_umi))
  offsets <- library_offsets(x, design)
  abundance <- edgeR::cpm(x[ids, ], lib.size = offsets)
  stopifnot(all(rowSums(abundance >= 1) >= 2L))
  log_cpm <- edgeR::cpm(x[ids, ], lib.size = offsets, log = TRUE, prior.count = 1)
  new <- deletion_effects("CUMS", label, "annotation_specific_z", t(scale(t(log_cpm))),
                          function(score) linear_effect(score, design))
  original <- subset(published_dg, annotation == label & coverage == "shared_coverage" & set_size == 15)
  stopifnot(isTRUE(all.equal(new$effects$effect[1L], original$beta)))
  results[[length(results) + 1L]] <- new
}

culture_dir <- file.path(root, "11_external_perturbation/data")
culture_meta <- read(file.path(culture_dir, "samples.tsv"))
culture_counts <- as.matrix(read.delim(gzfile(file.path(culture_dir, "counts.tsv.gz")), row.names = 1L))
stopifnot(identical(colnames(culture_counts), culture_meta$sample),
          all(colSums(culture_counts) == culture_meta$total_reads))
culture_group <- factor(with(culture_meta, paste(cell, genotype, treatment, sep = "_")))
cell_columns <- split(seq_len(nrow(culture_meta)), culture_meta$cell)
y <- edgeR::DGEList(culture_counts, group = culture_group)
common <- Reduce(`&`, lapply(cell_columns, function(i) {
  edgeR::filterByExpr(y[, i], group = droplevels(culture_group[i]))
}))
joint <- y[common, , keep.lib.sizes = FALSE]
normalize_culture <- function(method) {
  for (i in cell_columns) {
    part <- edgeR::normLibSizes(joint[, i], method = method)
    joint$samples$norm.factors[i] <- part$samples$norm.factors
  }
  edgeR::cpm(joint, log = TRUE, prior.count = 2)
}
culture <- normalize_culture("TMM")
culture_alt <- normalize_culture("upperquartile")
culture_detected <- edgeR::cpm(y)[rownames(culture), , drop = FALSE] >= 1

ecs_dir <- file.path(root, "14_in_vivo_interventions/data")
ecs_meta <- read(file.path(ecs_dir, "GSE123027_samples.tsv"))
ecs_raw <- read(gzfile(file.path(ecs_dir, "GSE123027_norm_counts.tsv.gz")))
ecs_counts <- as.matrix(ecs_raw[ecs_meta$gsm])
keep <- !duplicated(ecs_raw$symbol) & !duplicated(ecs_raw$symbol, fromLast = TRUE) &
  rowSums(ecs_counts >= 5) >= 4L & ecs_raw$symbol %in% fixed$gene_symbol
ecs_counts <- ecs_counts[keep, , drop = FALSE]
stopifnot(!anyDuplicated(fixed$gene_symbol))
rownames(ecs_counts) <- fixed$ensembl_id[match(ecs_raw$symbol[keep], fixed$gene_symbol)]

comparison <- function(dataset, label, expression, alternate, detection, group, reference, treatment,
                       effect_reference, alternate_reference) {
  stopifnot(all(ids %in% rownames(expression)), identical(dimnames(expression), dimnames(alternate)),
            identical(dimnames(expression), dimnames(detection)))
  weights <- setNames(c(-1, 1), c(reference, treatment))
  fit <- function(score) welch_effect(score, group, weights)
  standard <- if (dataset == "GSE200742") "TMM" else "log2_count_plus_1"
  alt_name <- if (dataset == "GSE200742") "upperquartile" else "log2_count_plus_2"
  out <- list(standard = deletion_effects(dataset, label, standard, expression, fit),
              alternate = deletion_effects(dataset, label, alt_name, alternate, fit))
  stopifnot(isTRUE(all.equal(out$standard$effects$effect[1], effect_reference)),
            isTRUE(all.equal(out$alternate$effects$effect[1], alternate_reference)))
  list(dataset = dataset, label = label, reference = reference, treatment = treatment, group = group,
       expression = expression, alternate = alternate, detection = detection, fit = fit,
       alternate_name = alt_name, results = out)
}

published_culture <- read(file.path(culture_dir, "module_contrasts.tsv"))
external <- lapply(c(astro_WT = "astrocytes", neuron_WT = "neurons"), function(cell) {
  i <- culture_meta$cell == cell & culture_meta$genotype == "WT"
  c_name <- if (cell == "astrocytes") "astro_WT" else "neuron_WT"
  original <- subset(published_culture, set == "shared_15" & comparison == c_name)
  comparison("GSE200742", c_name, culture[, i], culture_alt[, i], culture_detected[, i],
             culture_meta$treatment[i], "C", "TM", original$effect_log2, original$effect_upperquartile)
})
published_ecs <- read(file.path(ecs_dir, "module_effects.tsv"))
ecs_original <- subset(published_ecs, study == "GSE123027" & set == "shared_15" & comparison == "ect_in_stress")
i <- ecs_meta$group %in% c("stress", "stress_ect")
external[["ect_in_stress"]] <- comparison("GSE123027", "ect_in_stress",
                                          log2(ecs_counts[, i] + 1), log2(ecs_counts[, i] + 2),
                                          ecs_counts[, i] >= 5, ecs_meta$group[i], "stress", "stress_ect",
                                          ecs_original$effect, ecs_original$sensitivity_effect)
for (x in external) results <- c(results, x$results)
save_table(do.call(rbind, lapply(results, `[[`, "effects")), "deletion_effects.tsv")
save_table(do.call(rbind, lapply(results, `[[`, "contributions")), "gene_contributions.tsv")

draw_sets <- function(candidates, size, seed) {
  set.seed(seed)
  if (!all(lengths(candidates) > 0)) return(NULL)
  draws <- matrix(NA_integer_, nrow = length(candidates), ncol = size)
  draws_found <- 0L
  for (attempt in seq_len(size * 5L)) {
    chosen <- integer(length(candidates))
    for (j in order(lengths(candidates), runif(length(candidates)))) {
      pool <- setdiff(candidates[[j]], chosen)
      if (!length(pool)) break
      chosen[j] <- pool[sample.int(length(pool), 1L)]
    }
    if (any(chosen == 0L)) next
    draws_found <- draws_found + 1L
    draws[, draws_found] <- chosen
    if (draws_found == size) return(draws)
  }
  NULL
}

matched_analysis <- function(x, log2_caliper, seed) {
  rows <- intersect(rownames(x$expression), fixed$ensembl_id)
  pool <- setdiff(rows, ids)
  eligible <- x$group == x$reference
  baseline <- rowMeans(x$expression[, eligible, drop = FALSE])
  detect_n <- rowSums(x$detection[, eligible, drop = FALSE])
  matched <- lapply(ids, function(id) {
    which(abs(baseline[pool] - baseline[id]) <= log2_caliper &
            abs(detect_n[pool] - detect_n[id]) <= 1L)
  })
  draws <- draw_sets(matched, size = 10000L, seed = seed)
  base <- data.frame(dataset = x$dataset, context = x$label, log2_caliper, candidate_pool = length(pool),
                     baseline_n = sum(eligible), max_detection_n_difference = 1L,
                     min_eligible_per_gene = min(lengths(matched)), feasible = !is.null(draws))
  if (is.null(draws)) return(list(summary = base, draws = NULL))
  stopifnot(all(apply(draws, 2L, anyDuplicated) == 0L))
  drawn <- matrix(pool[draws], nrow = length(ids))
  expression_diffs <- matrix(baseline[drawn], nrow = length(ids)) - baseline[ids]
  detect_diffs <- matrix(detect_n[drawn], nrow = length(ids)) - detect_n[ids]
  stopifnot(max(abs(expression_diffs)) <= log2_caliper, max(abs(detect_diffs)) <= 1L)
  summarize <- function(expression, genes, label, use = seq_len(ncol(drawn))) {
    selected <- drawn[genes, use, drop = FALSE]
    difference <- rowMeans(expression[, x$group == x$treatment, drop = FALSE]) -
      rowMeans(expression[, eligible, drop = FALSE])
    target <- mean(difference[ids[genes]])
    references <- colMeans(matrix(difference[selected], nrow = sum(genes)))
    cbind(base, analysis = label, genes = sum(genes), draws = ncol(selected),
          distinct_sets = length(unique(apply(selected, 2L, function(z) paste(sort(z), collapse = ",")))),
          baseline_delta_mean = mean(expression_diffs[genes, use, drop = FALSE]),
          baseline_abs_delta_mean = mean(abs(expression_diffs[genes, use, drop = FALSE])),
          detection_abs_delta_mean = mean(abs(detect_diffs[genes, use, drop = FALSE])),
          observed = target, reference_median = median(references),
          reference_q025 = unname(quantile(references, 0.025)),
          reference_q975 = unname(quantile(references, 0.975)),
          reference_max = max(references),
          percentile = 100 * mean((references < target) + 0.5 * (references == target)),
          empirical_upper_tail = (sum(references >= target) + 1L) / (length(references) + 1L))
  }
  all_genes <- rep(TRUE, length(ids))
  base_rows <- rbind(summarize(x$expression, all_genes, "primary"),
                     summarize(x$alternate, all_genes, x$alternate_name),
                     summarize(x$expression, symbols != "Hspa5", "omit_Hspa5_in_targets_and_references"))
  balanced <- which(abs(colMeans(expression_diffs)) <= 0.10)
  if (length(balanced) >= 200L) {
    base_rows <- rbind(base_rows,
                      summarize(x$expression, all_genes, "balanced_baseline_mean", balanced))
  }
  list(summary = base_rows, draws = drawn)
}

matches <- list()
for (j in seq_along(external)) {
  for (caliper in c(1, 0.75)) {
    x <- external[[j]]
    z <- matched_analysis(x, caliper, seed = 7010L + j)
    matches[[length(matches) + 1L]] <- z$summary
    if (!is.null(z$draws)) {
      file <- gzfile(file.path(out, paste0(x$label, "_matched_sets_", caliper, ".tsv.gz")), "wt")
      write.table(setNames(as.data.frame(t(z$draws), stringsAsFactors = FALSE), symbols), file,
                  sep = "\t", quote = FALSE, row.names = FALSE)
      close(file)
    }
  }
}
fields <- unique(unlist(lapply(matches, names)))
matched <- do.call(rbind, lapply(matches, function(x) {
  for (field in setdiff(fields, names(x))) x[[field]] <- NA
  x[fields]
}))
main <- which(matched$log2_caliper == 1 & matched$analysis == "primary" & matched$feasible)
matched$holm_three_primary_comparisons <- NA_real_
matched$holm_three_primary_comparisons[main] <- p.adjust(matched$empirical_upper_tail[main], "holm", n = 3L)
save_table(matched, "matched_comparisons.tsv")
print(matched[, c("context", "log2_caliper", "analysis", "feasible", "observed",
                  "reference_median", "percentile", "empirical_upper_tail",
                  "holm_three_primary_comparisons")], row.names = FALSE)
