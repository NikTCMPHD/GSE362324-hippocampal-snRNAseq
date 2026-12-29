if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
project <- "hippocampus_stress"
output <- file.path(project, "14_in_vivo_interventions", "data")
local_library <- normalizePath(file.path(project, "01_data_prep", "r-library"), mustWork = TRUE)
.libPaths(c(if (.Platform$OS.type == "windows") shortPathName(local_library) else local_library,
              .libPaths()))

save_table <- function(table, name) {
  write.table(table, file.path(output, name), sep = "\t", quote = FALSE, row.names = FALSE)
}

locked <- read.delim(file.path(project, "07_protein_folding_scope", "data",
                              "protein_folding_cross_lineage_genes.tsv"))
names_locked <- setNames(locked$gene_symbol, locked$feature_id)
sets <- list(fixed_155 = locked$feature_id,
             shared_15 = with(locked, feature_id[n_leading_edge == 4 & n_stable_positive == 4]))
stopifnot(identical(unname(lengths(sets)), c(155L, 15L)))
mapping <- suppressMessages(AnnotationDbi::select(org.Mm.eg.db::org.Mm.eg.db,
                                                locked$feature_id, "ENTREZID", "ENSEMBL"))
mapping <- unique(mapping[!is.na(mapping$ENTREZID), ])
single <- function(x) !duplicated(x) & !duplicated(x, fromLast = TRUE)
mapping <- mapping[single(mapping$ENSEMBL) & single(mapping$ENTREZID), ]
entrez <- setNames(mapping$ENTREZID, mapping$ENSEMBL)

array_assay <- function() {
  meta <- read.delim(file.path(output, "GSE84183_samples.tsv"))
  meta$group <- factor(meta$group)
  meta$slide <- factor(meta$slide)
  meta$row <- as.integer(meta$array_row == 2L)
  meta$side <- as.integer(meta$array_col > 2L)
  stopifnot(all(with(meta, table(group, slide)) == 2L), !anyDuplicated(meta$animal))
  design <- model.matrix(~ 0 + group + slide, meta)
  colnames(design) <- sub("^group", "", colnames(design))
  identical_positions <- unique(meta[c("group", "row", "side")])
  stopifnot(nrow(identical_positions) == 4L, all(single(identical_positions$group)),
            qr(cbind(design, meta$row, meta$side))$rank == qr(design)$rank)
  save_table(identical_positions, "GSE84183_layout_audit.tsv")

  file <- gzfile(file.path(output, "GSE84183_probes.tsv.gz"))
  raw <- read.delim(file, colClasses = c(entrez = "character"))
  x <- as.matrix(raw[meta$gsm])
  stopifnot(identical(colnames(x), meta$gsm), !anyDuplicated(raw$feature))
  probe_map <- unique(raw[c("probe", "entrez")])
  keep <- raw$probe %in% probe_map$probe[single(probe_map$probe)]
  counts <- table(raw$probe[keep])
  probe_mean <- rowsum(x[keep, , drop = FALSE], raw$probe[keep])
  probe_mean <- sweep(probe_mean, 1L, as.numeric(counts[rownames(probe_mean)]), "/")
  gene_list <- split(seq_len(nrow(probe_mean)), probe_map$entrez[match(rownames(probe_mean), probe_map$probe)])
  expression <- t(vapply(gene_list, function(i) {
    apply(probe_mean[i, , drop = FALSE], 2L, median)
  }, numeric(nrow(meta))))
  contrasts <- limma::makeContrasts(
    stress_vs_control = stress - control,
    flx_in_stress = stress_flx - stress,
    flx_without_stress = flx - control,
    stress_by_flx = (stress_flx - stress) - (flx - control),
    average_stress = ((stress - control) + (stress_flx - flx)) / 2, levels = design
  )
  row_load <- tapply(meta$row, meta$group, mean)
  side_load <- tapply(meta$side, meta$group, mean)
  load <- as.data.frame(t(contrasts[1:4, , drop = FALSE]) %*% cbind(row_load, side_load))
  save_table(data.frame(comparison = rownames(load), load, row.names = NULL), "GSE84183_position_loadings.tsv")
  list(meta = meta, expression = expression, alternate = expression, mapping = entrez,
       design = design, contrasts = contrasts)
}

ect_assay <- function() {
  meta <- read.delim(file.path(output, "GSE123027_samples.tsv"))
  meta$group <- factor(meta$group)
  stopifnot(identical(unname(as.integer(table(meta$group))), c(4L, 5L, 6L)), !anyDuplicated(meta$gsm))
  raw <- read.delim(gzfile(file.path(output, "GSE123027_norm_counts.tsv.gz")))
  x <- as.matrix(raw[meta$gsm])
  keep <- single(raw$symbol) & rowSums(x >= 5) >= 4L
  x <- x[keep, , drop = FALSE]
  rownames(x) <- raw$symbol[keep]
  design <- model.matrix(~ 0 + group, meta)
  colnames(design) <- sub("^group", "", colnames(design))
  contrasts <- limma::makeContrasts(stress_vs_control = stress - control,
                                    ect_in_stress = stress_ect - stress, levels = design)
  list(meta = meta, expression = log2(x + 1), alternate = log2(x + 2), mapping = names_locked,
       design = design, contrasts = contrasts)
}

fit_score <- function(score, design, contrast) {
  fit <- lm.fit(design, score)
  effect <- as.numeric(crossprod(contrast, fit$coefficients))
  variance <- sum(fit$residuals^2) / fit$df.residual
  se <- sqrt(variance * as.numeric(crossprod(contrast, solve(crossprod(design), contrast))))
  margin <- qt(.975, fit$df.residual) * se
  c(effect = effect, low_95 = effect - margin, high_95 = effect + margin,
    p = 2 * pt(-abs(effect / se), fit$df.residual))
}

welch_contrast <- function(score, group, contrast) {
  y <- split(score, group)
  sizes <- lengths(y)
  means <- vapply(y, mean, numeric(1))
  variance <- vapply(y, var, numeric(1))
  parts <- contrast^2 * variance / sizes
  df <- sum(parts)^2 / sum(parts^2 / (sizes - 1L))
  effect <- sum(contrast * means)
  se <- sqrt(sum(parts))
  margin <- qt(.975, df) * se
  c(effect = effect, low_95 = effect - margin, high_95 = effect + margin,
    p = 2 * pt(-abs(effect / se), df))
}

results <- list()
sample_scores <- list()
leave_one_out <- list()
for (study in c("GSE84183", "GSE123027")) {
  message("Analyzing ", study)
  assay <- if (study == "GSE84183") array_assay() else ect_assay()
  group <- assay$meta$group
  group_levels <- levels(group)
  gene_effects <- limma::contrasts.fit(limma::lmFit(assay$expression, assay$design), assay$contrasts)$coefficients
  matched <- unname(assay$mapping[locked$feature_id])
  idx <- match(matched, rownames(gene_effects))
  save_table(cbind(locked[c("feature_id", "gene_symbol")], available = !is.na(idx),
                   gene_effects[idx, , drop = FALSE]), paste0(study, "_gene_effects.tsv"))

  for (label in names(sets)) {
    ids <- intersect(assay$mapping[sets[[label]]], rownames(assay$expression))
    coverage <- length(ids)
    stopifnot(coverage >= max(10L, ceiling(.7 * length(sets[[label]]))))
    score <- colMeans(assay$expression[ids, , drop = FALSE])
    alternate <- colMeans(assay$alternate[ids, , drop = FALSE])
    sample_scores[[length(sample_scores) + 1L]] <- data.frame(
      study, set = label, gsm = assay$meta$gsm, group, score, alternate
    )
    for (name in colnames(assay$contrasts)) {
      contrast <- assay$contrasts[, name]
      group_weights <- contrast[match(group_levels, colnames(assay$design))]
      nominal <- if (study == "GSE84183") fit_score(score, assay$design, contrast) else
        welch_contrast(score, group, group_weights)
      if (study == "GSE123027") {
        for (i in which(group_weights[group] != 0)) {
          omitted <- welch_contrast(score[-i], group[-i], group_weights)
          leave_one_out[[length(leave_one_out) + 1L]] <- data.frame(
            study, set = label, comparison = name, omitted_gsm = assay$meta$gsm[i], as.list(omitted)
          )
        }
      }
      sensitivity <- welch_contrast(alternate, group, group_weights)
      camera <- limma::camera(assay$expression, list(module = match(ids, rownames(assay$expression))),
                              assay$design, contrast = contrast, inter.gene.cor = NA_real_)
      g <- gene_effects[ids, name]
      stopifnot(isTRUE(all.equal(unname(nominal["effect"]), mean(g))))
      results[[length(results) + 1L]] <- data.frame(
        study, set = label, comparison = name, set_size = length(sets[[label]]), covered = coverage,
        as.list(nominal), up = sum(g > 0), down = sum(g < 0),
        camera_direction = camera$Direction, camera_p = camera$PValue,
        sensitivity_type = if (study == "GSE84183") "unblocked_Welch" else "pseudocount_2",
        sensitivity_effect = unname(sensitivity["effect"]), sensitivity_p = unname(sensitivity["p"])
      )
    }
  }
}

summary <- do.call(rbind, results)
summary$holm_p <- p.adjust(summary$p, "holm")
summary$camera_holm_p <- p.adjust(summary$camera_p, "holm")
summary$sensitivity_holm_p <- p.adjust(summary$sensitivity_p, "holm")
save_table(summary, "module_effects.tsv")
save_table(do.call(rbind, sample_scores), "module_scores.tsv")
save_table(do.call(rbind, leave_one_out), "GSE123027_leave_one_out.tsv")
