# Estimate how much of the protein-folding response is shared between lineages.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
project <- "hippocampus_stress"
arguments <- commandArgs(trailingOnly = TRUE)
plot_ranks_only <- identical(arguments, "--export-plot-ranks")
if (length(arguments) && !plot_ranks_only) stop("Usage: compare_folding_genes.R [--export-plot-ranks]")
output <- file.path(project, "07_protein_folding_scope", "data")
prior <- file.path(project, "04_external_validation", "data")
local_lib <- normalizePath(file.path(project, "01_data_prep", "r-library"), mustWork = TRUE)
.libPaths(c(if (.Platform$OS.type == "windows") shortPathName(local_lib) else local_lib, .libPaths()))
read_table <- function(path) {
  if (endsWith(path, ".gz")) path <- gzfile(path)
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
}
save_table <- function(x, file) write.table(x, file.path(output, file), quote = FALSE, row.names = FALSE, sep = "\t")

meta <- read_table(file.path(output, "lineage_libraries.tsv"))
data <- read_table(file.path(output, "lineage_counts.tsv.gz"))
features <- read_table(file.path(project, "03_pseudobulk", "data", "pseudobulk_counts.tsv.gz"))
membership <- read_table(file.path(prior, "shared_glial_pathway_membership.tsv"))
fixed <- with(membership, feature_id[set == "protein_folding" & scale == "common_gene_z_score" & used])
lineages <- c("astrocytes", "mature_oligodendrocytes", "excitatory_neurons", "neurons_subtype_unresolved")
old_files <- c(astrocytes = "gsea_full.tsv.gz", mature_oligodendrocytes = "mature_oligodendrocyte_go_full.tsv.gz")
stopifnot(identical(data$feature_id, features$feature_id), length(fixed) == 155L)

org <- org.Mm.eg.db::org.Mm.eg.db
stopifnot(AnnotationDbi::metadata(org)$value[AnnotationDbi::metadata(org)$name == "GOSOURCEDATE"] == "2025-07-22")
symbol <- features$gene_symbol
unique_symbol <- symbol != "" & !duplicated(symbol) & !duplicated(symbol, fromLast = TRUE)
symbols_to_id <- setNames(features$feature_id[unique_symbol], symbol[unique_symbol])
mapped <- intersect(names(symbols_to_id), AnnotationDbi::keys(org, keytype = "SYMBOL"))
go <- suppressMessages(AnnotationDbi::select(org, mapped, c("GOALL", "ONTOLOGYALL"), keytype = "SYMBOL"))
bp <- go[which(go$ONTOLOGYALL == "BP"), ]
pathways <- lapply(split(unname(symbols_to_id[bp$SYMBOL]), bp$GOALL), unique)
term <- "GO:0006457"
glial_rank_files <- c(astrocytes = "astrocyte_rankings.tsv.gz",
                     mature_oligodendrocytes = "mature_oligodendrocyte_rankings.tsv.gz")

pack_plot_ranks <- function(label, stat) {
  data.frame(lineage = label, feature_id = names(stat), signed_ql = unname(stat),
             hit = names(stat) %in% pathways[[term]])
}
compartment_ids <- c(endoplasmic_reticulum = "GO:0005783", cytosol = "GO:0005829", mitochondrion = "GO:0005739")
compartments <- lapply(compartment_ids, function(id) intersect(fixed, unname(symbols_to_id[go$SYMBOL[which(go$GOALL == id)]])))
stopifnot(all(lengths(compartments) >= 10))

fit_lineage <- function(label, seed) {
  if (plot_ranks_only && label %in% names(glial_rank_files)) {
    ranks <- read_table(file.path(prior, glial_rank_files[[label]]))
    ranks <- ranks[ranks$fit_id == "main", ]
    return(pack_plot_ranks(label, setNames(ranks$signed_ql, ranks$feature_id)))
  }
  m <- meta[meta$lineage == label, ]
  stopifnot(nrow(m) == 6L, !anyDuplicated(m$sample_id))
  x <- as.matrix(data[m$library_id])
  rownames(x) <- data$feature_id
  stopifnot(all(colSums(x) == m$total_umi))
  model <- function(idx) {
    batch <- factor(m$batch[idx])
    condition <- factor(m$condition[idx], levels = c("Control", "CUMS"))
    design <- model.matrix(~ batch + condition)
    y <- edgeR::DGEList(x[, idx, drop = FALSE])
    keep <- edgeR::filterByExpr(y, design = design)
    y <- edgeR::normLibSizes(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
    fit <- edgeR::glmQLFit(y, design = design, robust = TRUE)
    result <- edgeR::glmQLFTest(fit, coef = "conditionCUMS")$table
    list(result = result, design = design, y = y)
  }
  idx <- seq_len(nrow(m))
  full <- model(idx)
  res <- full$result
  if (plot_ranks_only) {
    stat <- setNames(sign(res$logFC) * sqrt(pmax(res$F, 0)), rownames(res))
    return(pack_plot_ranks(label, stat))
  }
  loo <- vapply(idx, function(i) {
    r <- model(idx[-i])$result
    r$logFC[match(fixed, rownames(r))]
  }, numeric(length(fixed)))
  rows <- match(fixed, rownames(res))
  genes <- data.frame(feature_id = fixed, gene_symbol = symbol[match(fixed, data$feature_id)],
                      lineage = label, beta = res$logFC[rows], gene_fdr = p.adjust(res$PValue, "BH")[rows],
                      loo_estimable = rowSums(is.finite(loo)), loo_positive = rowSums(loo > 0, na.rm = TRUE))

  if (label %in% names(old_files)) {
    prior_fit <- read_table(file.path(prior, old_files[[label]]))
    result <- prior_fit[prior_fit$fit_id == "main" & prior_fit$pathway == term, ]
    leading <- strsplit(result$leadingEdge, ",", fixed = TRUE)[[1L]]
  } else {
    stat <- setNames(sign(res$logFC) * sqrt(pmax(res$F, 0)), rownames(res))
    stat <- stat[order(-stat, names(stat))]
    set.seed(seed)
    all_results <- fgsea::fgseaMultilevel(pathways, stat, minSize = 10L, maxSize = 500L,
                                         eps = 1e-10, nproc = 1L)
    result <- as.data.frame(all_results[all_results$pathway == term, ])
    leading <- result$leadingEdge[[1L]]
  }
  stopifnot(nrow(result) == 1L, all(leading %in% rownames(res)))
  genes$leading_edge <- fixed %in% leading
  genes$stable_positive <- with(genes, !is.na(beta) & beta > 0 & loo_positive == 6L)
  gsea <- data.frame(lineage = label, tested_genes = result$size, nes = result$NES,
                     p = result$pval, fdr = result$padj, leading_edge_genes = length(leading),
                     leading_edge_in_fixed = sum(genes$leading_edge))

  v <- limma::voom(full$y, full$design, plot = FALSE)
  fixed_rows <- which(rownames(v) %in% fixed)
  camera <- limma::camera(v, index = list(fixed_protein_folding = fixed_rows), design = full$design,
                          contrast = "conditionCUMS", inter.gene.cor = NA_real_)
  vs <- v[fixed_rows, ]
  subs <- lapply(compartments, function(set) which(rownames(vs) %in% set))
  sub_camera <- limma::camera(vs, index = subs, design = full$design,
                              contrast = "conditionCUMS", inter.gene.cor = NA_real_)
  sub_camera$mean_log2fc <- vapply(rownames(sub_camera), function(s) mean(genes$beta[fixed %in% compartments[[s]]], na.rm = TRUE),
                                   numeric(1L))
  list(genes = genes, gsea = gsea,
       camera = data.frame(lineage = label, camera, row.names = NULL),
       compartments = data.frame(lineage = label, compartment = rownames(sub_camera), sub_camera, row.names = NULL))
}

result <- Map(fit_lineage, lineages, 7150L + seq_along(lineages))
combine <- function(name) do.call(rbind, lapply(result, `[[`, name))
if (plot_ranks_only) {
  ranks <- do.call(rbind, result)
  stopifnot(!anyDuplicated(ranks[c("lineage", "feature_id")]), all(is.finite(ranks$signed_ql)))
  target <- gzfile(file.path(project, "15_manuscript", "figure_2_rank_source.tsv.gz"), "wt")
  write.table(ranks, target, sep = "\t", quote = FALSE, row.names = FALSE)
  close(target)
  quit(save = "no")
}
genes <- combine("genes")
gsea <- combine("gsea")
camera <- combine("camera")
camera$holm_p_four_lineages <- p.adjust(camera$PValue, "holm")
compartment_tests <- combine("compartments")
compartment_tests$holm_p_all <- p.adjust(compartment_tests$PValue, "holm")
gene_table <- data.frame(feature_id = fixed, gene_symbol = result[[1L]]$genes$gene_symbol)
for (i in seq_along(lineages)) {
  m <- result[[i]]$genes[c("beta", "stable_positive", "leading_edge")]
  names(m) <- paste(lineages[i], names(m), sep = "_")
  gene_table <- cbind(gene_table, m)
}
gene_table$n_stable_positive <- rowSums(gene_table[endsWith(names(gene_table), "_stable_positive")])
gene_table$n_leading_edge <- rowSums(gene_table[endsWith(names(gene_table), "_leading_edge")])
for (name in names(compartments)) gene_table[[name]] <- fixed %in% compartments[[name]]
paired <- combn(seq_along(lineages), 2L, simplify = FALSE, FUN = function(pair) {
  a <- result[[pair[1L]]]$genes
  b <- result[[pair[2L]]]$genes
  hits <- sum(a$leading_edge & b$leading_edge)
  overlap <- sum(a$leading_edge | b$leading_edge)
  data.frame(first = lineages[pair[1L]], second = lineages[pair[2L]],
             shared_leading_edge_in_fixed = hits, leading_edge_union_in_fixed = overlap, jaccard = hits / overlap,
             spearman_log2fc = cor(a$beta, b$beta, method = "spearman", use = "complete.obs"),
             shared_stable_positive = sum(a$stable_positive & b$stable_positive))
})
save_table(gene_table, "protein_folding_cross_lineage_genes.tsv")
save_table(genes, "protein_folding_gene_effects.tsv")
save_table(gsea, "protein_folding_gsea.tsv")
save_table(camera, "protein_folding_camera.tsv")
save_table(compartment_tests, "protein_folding_compartments.tsv")
save_table(do.call(rbind, paired), "protein_folding_gene_overlap.tsv")
print(gsea, row.names = FALSE)
print(camera, row.names = FALSE)
print(compartment_tests, row.names = FALSE)
print(do.call(rbind, paired), row.names = FALSE)
cat("Shared leading edge across four:", sum(gene_table$n_leading_edge == 4L), "\n")
cat("Stable positive across four:", sum(gene_table$n_stable_positive == 4L), "\n")
cat("Both across four:", paste(gene_table$gene_symbol[gene_table$n_leading_edge == 4L &
                                                     gene_table$n_stable_positive == 4L], collapse = ", "), "\n")
