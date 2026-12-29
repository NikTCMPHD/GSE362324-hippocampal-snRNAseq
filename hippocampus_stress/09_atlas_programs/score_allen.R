# Estimate fixed-set effects after the reference-based subclass reassignment.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
root <- "hippocampus_stress"
out <- file.path(root, "09_atlas_programs/data")
arguments <- commandArgs(trailingOnly = TRUE)
dg_check <- identical(arguments, "--compare-dg-annotations")
if (length(arguments) && !dg_check) stop("Usage: score_allen.R [--compare-dg-annotations]")
lib <- normalizePath(file.path(root, "01_data_prep/r-library"), mustWork = TRUE)
.libPaths(c(if (.Platform$OS.type == "windows") shortPathName(lib) else lib, .libPaths()))
read <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
sets <- read(file.path(root, "07_protein_folding_scope/data/protein_folding_cross_lineage_genes.tsv"))
core <- with(sets, n_leading_edge == 4 & n_stable_positive == 4)
stopifnot(nrow(sets) == 155, sum(core) == 15)
stem <- if (dg_check) "dg_annotation_comparison" else "allen_pseudobulk"
data <- read(gzfile(file.path(out, paste0(stem, "_counts.tsv.gz"))))
meta <- read(file.path(out, paste0(stem, "_libraries.tsv")))
stopifnot(identical(names(data)[-1L], meta$library))
rows <- match(sets$feature_id, data$gene_id)
stopifnot(!anyNA(rows))
grouping <- if (dg_check) meta$annotation else interaction(meta$threshold, meta$subclass, drop = TRUE)
groups <- split(seq_len(nrow(meta)), grouping)

estimate <- function(score, d) {
  d$score <- score
  model <- lm(score ~ batch + condition, d)
  ci <- confint(model, "conditionCUMS")
  omissions <- vapply(seq_len(nrow(d)), function(i) coef(lm(score ~ batch + condition, d[-i, ]))["conditionCUMS"], numeric(1L))
  effect <- coef(model)["conditionCUMS"]
  list(effect = data.frame(beta = unname(effect), lo = ci[1], hi = ci[2], p = summary(model)$coef["conditionCUMS", 4],
                          loo_same_direction = sum(sign(omissions) == sign(effect))),
       omissions = unname(omissions))
}

prepare <- function(ix) {
  d <- meta[ix, ]
  d$condition <- factor(d$condition, c("Control", "CUMS"))
  d$batch <- factor(d$batch)
  design <- model.matrix(~ batch + condition, d)
  stopifnot(nrow(d) == 6L, qr(design)$rank == 3L)
  mat <- as.matrix(data[d$library])
  keep <- edgeR::filterByExpr(mat, design = design)
  y <- edgeR::calcNormFactors(edgeR::DGEList(mat[keep, , drop = FALSE]))
  libs <- with(y$samples, lib.size * norm.factors)
  lcp <- edgeR::cpm(mat[rows, , drop = FALSE], log = TRUE, lib.size = libs, prior.count = 1)
  covered <- rowSums(edgeR::cpm(mat[rows, , drop = FALSE], lib.size = libs) >= 1) >= 2
  z <- scale(t(lcp))
  list(meta = d, z = z, covered = covered & colSums(is.finite(z)) == nrow(z))
}

prepared <- lapply(groups, prepare)
module_sets <- list(fixed155 = rep(TRUE, length(rows)), shared15 = core)
if (dg_check) {
  stopifnot(length(prepared) == 2L, identical(prepared[[1]]$meta$sample, prepared[[2]]$meta$sample))
  shared <- Reduce(`&`, lapply(prepared, `[[`, "covered"))
  results <- lapply(prepared, function(x) {
    d <- x$meta
    stopifnot(all(colSums(as.matrix(data[d$library])) == d$total_umi))
    lapply(list(by_annotation_coverage = x$covered, shared_coverage = shared), function(coverage) {
      lapply(module_sets, function(g) {
        k <- g & coverage
        stopifnot(sum(k) >= max(10, ceiling(0.7 * sum(g))))
        score <- rowMeans(x$z[, k, drop = FALSE])
        result <- estimate(score, d)
        by_batch <- vapply(split(seq_len(nrow(d)), d$batch), function(i) {
          mean(score[i][d$condition[i] == "CUMS"]) - mean(score[i][d$condition[i] == "Control"])
        }, numeric(1L))
        list(effect = data.frame(annotation = d$annotation[1], set_size = sum(g), genes_used = sum(k),
                                 min_nuclei = min(d$nuclei), result$effect, batch1_difference = by_batch[1],
                                 batch2_difference = by_batch[2], loo_min = min(result$omissions),
                                 loo_max = max(result$omissions)),
             scores = data.frame(d[c("annotation", "sample", "condition", "batch", "nuclei")],
                                 set_size = sum(g), score = score, effect_without_sample = result$omissions))
      })
    })
  })
  collect <- function(field) {
    do.call(rbind, lapply(results, function(modes) do.call(rbind, lapply(names(modes), function(mode) {
      cbind(coverage = mode, do.call(rbind, lapply(modes[[mode]], `[[`, field)))
    }))))
  }
  effects <- collect("effect")
  effects$holm_p_two_gene_sets <- ave(effects$p, interaction(effects$annotation, effects$coverage),
                                     FUN = function(p) p.adjust(p, "holm"))
  prior <- read(file.path(out, "allen_subclass_effects.tsv"))
  prior <- prior[prior$subclass == "037 DG Glut" & prior$threshold == 0.8, ]
  atlas <- effects[effects$annotation == "allen_dg_glut_0.80" & effects$coverage == "by_annotation_coverage", ]
  prior <- prior[match(atlas$set_size, prior$set_size), ]
  stopifnot(nrow(atlas) == 2L, all(atlas$genes_used == prior$genes_used),
            isTRUE(all.equal(atlas$beta, prior$beta, check.attributes = FALSE)))
  write.table(effects, file.path(out, "dg_annotation_comparison_effects.tsv"), quote = FALSE, sep = "\t", row.names = FALSE)
  write.table(collect("scores"), file.path(out, "dg_annotation_comparison_scores.tsv"), quote = FALSE, sep = "\t", row.names = FALSE)
} else {
  effects <- lapply(prepared, function(x) {
    d <- x$meta
    lapply(module_sets, function(g) {
      k <- g & x$covered
      if (sum(k) < max(10, ceiling(0.7 * sum(g)))) return(NULL)
      score <- rowMeans(x$z[, k, drop = FALSE])
      result <- estimate(score, d)$effect
      data.frame(threshold = d$threshold[1], subclass = d$subclass[1], min_nuclei = min(d$nuclei),
                 set_size = sum(g), genes_used = sum(k), result)
    })
  })
  result <- do.call(rbind, lapply(effects, function(x) do.call(rbind, x)))
  if (is.null(result)) stop("No reference-assigned subclass passed coverage criteria")
  result$holm_p <- ave(result$p, interaction(result$threshold, result$set_size), FUN = function(p) p.adjust(p, "holm"))
  write.table(result, file.path(out, "allen_subclass_effects.tsv"), quote = FALSE, sep = "\t", row.names = FALSE)
}
