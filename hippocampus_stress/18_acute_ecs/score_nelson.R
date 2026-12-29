# Re-score the fixed gene sets in acute ECS hippocampal neuron pseudobulks.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
project <- "hippocampus_stress"
base <- file.path(project, "18_acute_ecs")
lib <- normalizePath(file.path(project, "01_data_prep", "r-library"), mustWork = TRUE)
.libPaths(c(if (.Platform$OS.type == "windows") shortPathName(lib) else lib, .libPaths()))
output <- file.path(base, "data")
write_tsv <- function(x, name) write.table(x, file.path(output, paste0(name, ".tsv")),
                                          sep = "\t", quote = FALSE, row.names = FALSE)

input <- file.path(base, "reference", "nelson_sce_subset.rda.xz")
stopifnot(file.info(input)$size == 50291492)
objects <- new.env(parent = emptyenv())
loaded <- load(input, envir = objects)
stopifnot("sce.subset" %in% loaded)
sce <- get("sce.subset", objects)
metadata <- attr(attr(sce, "colData"), "listData")
counts <- attr(attr(attr(sce, "assays"), "data"), "listData")[["counts"]]
stopifnot(inherits(counts, "dgCMatrix"), ncol(counts) == 15990L,
          all(is.finite(counts@x)), all(counts@x >= 0), all(counts@x == as.integer(counts@x)))

cell <- as.character(metadata$cellType)
mouse <- as.character(metadata$Sample)
condition <- as.character(metadata$condition)
stopifnot(length(cell) == ncol(counts), length(mouse) == ncol(counts),
          length(condition) == ncol(counts), !anyNA(cell), !anyNA(mouse), !anyNA(condition))
mice <- unique(data.frame(mouse, condition))
mice$condition <- factor(mice$condition, levels = c("Sham", "ECS"))
mice <- mice[order(mice$condition, mice$mouse), ]
stopifnot(nrow(mice) == 4L, !anyNA(mice$condition), !anyDuplicated(mice$mouse),
          all(table(mice$condition) == 2), identical(as.integer(sort(table(mouse))), c(3755L,3777L,3998L,4460L)))

# External row identifiers may be stored in the assay dimnames or the features.
gene_ids <- function(sce, counts) {
  ranges <- attr(sce, "rowRanges")
  info <- attr(attr(ranges, "elementMetadata"), "listData")
  candidates <- c(list(rownames(counts), names(ranges), attr(sce, "NAMES")), info)
  for (values in candidates) {
    ids <- sub("\\.[0-9]+$", "", as.character(values))
    if (length(ids) == nrow(counts) && sum(grepl("^ENSMUSG[0-9]+$", ids)) > 0.9 * length(ids)) {
      return(ids)
    }
  }
  stop("Ensembl IDs could not be resolved from the public count object.")
}
ids <- gene_ids(sce, counts)
stopifnot(!anyDuplicated(ids))
members <- read.delim(file.path(project, "15_manuscript", "gene_sets.tsv"), stringsAsFactors = FALSE)
locked <- list(shared_15 = members[members$shared_15, ], fixed_155 = members[members$fixed_155, ])
stopifnot(identical(unname(vapply(locked, nrow, integer(1))), c(15L, 155L)))

regions <- list(DG = c("GC.1", "GC.2"), CA1 = "CA1", CA3 = c("CA3.1", "CA3.2"),
                CA3_1 = "CA3.1", all_author_nuclei = unique(cell))
stopifnot(all(unlist(regions) %in% cell))
design <- model.matrix(~ condition, mice)
sham <- mice$condition == "Sham"
sample_rows <- list()
score_rows <- list()
effect_rows <- list()
gene_rows <- list()

for (region in names(regions)) {
  idx <- lapply(mice$mouse, function(m) which(mouse == m & cell %in% regions[[region]]))
  n <- lengths(idx)
  stopifnot(all(n >= 50L))
  pb <- vapply(idx, function(i) as.numeric(Matrix::rowSums(counts[, i, drop = FALSE])), numeric(nrow(counts)))
  rownames(pb) <- ids
  colnames(pb) <- mice$mouse
  sample_rows[[region]] <- data.frame(region, mice, nuclei = n, total_umi = colSums(pb))
  raw <- edgeR::DGEList(pb)
  expressed <- edgeR::filterByExpr(raw, design = design)
  eligible_cpm <- rowSums(edgeR::cpm(raw) >= 1) >= 2L
  for (method in c("TMM", "upperquartile")) {
    norm <- edgeR::normLibSizes(raw[expressed, , keep.lib.sizes = TRUE], method = method)
    effective <- with(norm$samples, lib.size * norm.factors)
    expression <- log2(sweep(pb, 2, effective, "/") * 1e6 + .5)
    for (name in names(locked)) {
      set <- locked[[name]]
      rows <- match(set$ensembl_id, ids)
      coverage <- !is.na(rows)
      stopifnot(sum(coverage) >= 0.7 * nrow(set))
      detected <- detected_cpm <- rep(FALSE, length(rows))
      detected[coverage] <- rowSums(pb[rows[coverage], , drop = FALSE]) > 0
      detected_cpm[coverage] <- eligible_cpm[rows[coverage]]
      if (method == "TMM") {
        per_gene <- rep(NA_real_, length(rows))
        x <- expression[rows[coverage], , drop = FALSE]
        per_gene[coverage] <- rowMeans(x[, !sham, drop = FALSE]) - rowMeans(x[, sham, drop = FALSE])
        gene_rows[[length(gene_rows) + 1L]] <- data.frame(
          region, set = name, gene_id = set$ensembl_id, symbol = set$gene_symbol,
          feature_present = coverage, nonzero_any = detected, cpm_ge1_at_least_two = detected_cpm,
          effect = per_gene)
      }
      for (mode in c("all_mapped", "cpm_ge1_at_least_two")) {
        include <- if (mode == "all_mapped") coverage else detected_cpm
        stopifnot(sum(include) >= 0.7 * nrow(set))
        x <- expression[rows[include], , drop = FALSE]
        score <- colMeans(x)
        score_rows[[length(score_rows) + 1L]] <- data.frame(
          region, normalization = method, coverage_rule = mode, set = name, mice,
          nuclei = n, score = score, genes_scored = sum(include))
        fit <- t.test(score[!sham], score[sham])
        per_gene <- rowMeans(x[, !sham, drop = FALSE]) - rowMeans(x[, sham, drop = FALSE])
        pairwise <- outer(score[!sham], score[sham], "-")
        effect_rows[[length(effect_rows) + 1L]] <- data.frame(
          region, normalization = method, coverage_rule = mode, set = name,
          genes_scored = sum(include), genes_positive = sum(per_gene > 0),
          genes_negative = sum(per_gene < 0), effect = mean(score[!sham]) - mean(score[sham]),
          low95 = fit$conf.int[1], high95 = fit$conf.int[2], welch_p = fit$p.value,
          positive_mouse_pairs = sum(pairwise > 0))
      }
    }
  }
}

effects <- do.call(rbind, effect_rows)
main <- with(effects, normalization == "TMM" & coverage_rule == "all_mapped" &
               region %in% c("DG", "CA1", "CA3"))
effects$holm_p_six_primary <- NA_real_
effects$holm_p_six_primary[main] <- p.adjust(effects$welch_p[main], method = "holm")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
write_tsv(do.call(rbind, sample_rows), "mouse_libraries")
write_tsv(do.call(rbind, score_rows), "mouse_scores")
write_tsv(do.call(rbind, gene_rows), "gene_effects")
write_tsv(effects, "effects")
print(effects[main, ], row.names = FALSE)
