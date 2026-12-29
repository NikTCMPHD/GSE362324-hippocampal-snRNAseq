args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
root <- args[1]
external <- file.path(root, "10_external_proteomics")
results_dir <- file.path(external, "data")

genes <- read.delim(file.path(root, "07_protein_folding_scope", "data",
                              "protein_folding_cross_lineage_genes.tsv"))
sets <- list(fixed_155 = unique(genes$gene_symbol),
             shared_15 = unique(genes$gene_symbol[genes$n_leading_edge == 4 &
                                                 genes$n_stable_positive == 4]))
stopifnot(identical(unname(lengths(sets)), c(155L, 15L)))

# Extract the published serialized slots without requiring Bioconductor.
experiment <- readRDS(file.path(external, "reference", "4HFST_LFQ.SE.rds"))
quant <- experiment@assays@.xData$data@listData$lognorm
metadata <- as.data.frame(experiment@colData@listData)
proteins <- as.data.frame(experiment@elementMetadata@listData)
stopifnot(identical(colnames(quant), experiment@colData@rownames),
          identical(rownames(quant), proteins$ID))
metadata$Animal <- sub(".*_4HFST_([0-9]+)[dv](CA[13]|DG).*", "\\1", metadata$file)
stopifnot(all(grepl("^[0-9]+$", metadata$Animal)),
          length(unique(metadata$Animal)) == 16,
          all(with(metadata, table(Animal, Region, SubRegion)) == 1),
          !anyDuplicated(unique(metadata[c("Animal", "Condition", "Block")])$Animal))
metadata$Condition <- factor(metadata$Condition, levels = c("Homecage", "Swim"))
metadata$Block <- factor(metadata$Block)

block_permutation_p <- function(score, design) {
  groups <- split(seq_along(score), design$Block)
  contrasts <- lapply(groups, function(i) {
    stress_pairs <- combn(i, 2)
    apply(stress_pairs, 2, function(sel) mean(score[sel]) - mean(score[setdiff(i, sel)]))
  })
  permutations <- rowMeans(expand.grid(contrasts))
  observed <- mean(score[design$Condition == "Swim"]) -
    mean(score[design$Condition == "Homecage"])
  mean(abs(permutations) >= abs(observed) - 1e-12)
}

summary_rows <- list()
score_rows <- list()
for (region in sort(unique(metadata$Region))) {
  for (subregion in sort(unique(metadata$SubRegion))) {
    columns <- metadata$Region == region & metadata$SubRegion == subregion
    design <- metadata[columns, ]
    stopifnot(all(with(design, table(Condition, Block)) == 2))
    local_quant <- quant[, columns, drop = FALSE]
    complete <- rowSums(is.finite(local_quant)) == ncol(local_quant)
    for (label in names(sets)) {
      members <- sets[[label]]
      rows <- split(which(complete & proteins$Genes %in% members),
                    proteins$Genes[complete & proteins$Genes %in% members], drop = TRUE)
      abundance <- t(vapply(rows, function(i) {
        apply(local_quant[i, , drop = FALSE], 2, median)
      }, numeric(nrow(design))))
      coverage <- nrow(abundance)
      pass <- coverage >= max(10, ceiling(0.7 * length(members)))
      score <- colMeans(abundance)
      gene_effect <- rowMeans(abundance[, design$Condition == "Swim", drop = FALSE]) -
        rowMeans(abundance[, design$Condition == "Homecage", drop = FALSE])
      delta <- mean(gene_effect)
      low <- high <- permutation_p <- reduced_delta <- NA_real_
      if (pass) {
        fit <- lm(score ~ Block + Condition, data = design)
        interval <- confint(fit, "ConditionSwim")
        stopifnot(isTRUE(all.equal(unname(coef(fit)["ConditionSwim"]), delta)))
        low <- interval[1]
        high <- interval[2]
        permutation_p <- block_permutation_p(score, design)
        reduced_delta <- unname(coef(lm(score ~ Block + Condition, data = design,
                                       subset = Block != "Block4"))["ConditionSwim"])
      }
      summary_rows[[length(summary_rows) + 1L]] <- data.frame(
        region, subregion, set = label, genes = length(members), covered = coverage,
        coverage_passed = pass, control_n = sum(design$Condition == "Homecage"),
        stress_n = sum(design$Condition == "Swim"), delta_log2 = delta,
        positive_genes = sum(gene_effect > 0), negative_genes = sum(gene_effect < 0),
        low_95 = low, high_95 = high, permutation_p,
        delta_without_block4 = reduced_delta
      )
      score_rows[[length(score_rows) + 1L]] <- data.frame(
        region, subregion, set = label, animal = design$Animal,
        condition = design$Condition, block = design$Block, mean_log2_abundance = score
      )
    }
  }
}

results <- do.call(rbind, summary_rows)
results$holm_p <- p.adjust(results$permutation_p, method = "holm",
                           n = sum(results$coverage_passed))
write.table(results, file.path(results_dir, "acute_animal_module_effects.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, score_rows), file.path(results_dir, "acute_animal_module_scores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
