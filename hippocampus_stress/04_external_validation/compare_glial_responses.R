# Apply the original ranked GO analysis to mature oligodendrocytes and pair the two lineages by sample.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
root <- "hippocampus_stress"
arguments <- commandArgs(trailingOnly = TRUE)
shared_only <- identical(arguments, "--shared-pathways-only")
if (length(arguments) && !shared_only) stop("Usage: compare_glial_responses.R [--shared-pathways-only]")
stage3 <- file.path(root, "03_pseudobulk", "data")
data_dir <- file.path(root, "04_external_validation", "data")
local_library <- normalizePath(file.path(root, "01_data_prep", "r-library"), mustWork = TRUE)
if (.Platform$OS.type == "windows") local_library <- shortPathName(local_library)
.libPaths(c(local_library, .libPaths()))

read_tsv <- function(path) {
  if (endsWith(path, ".gz")) path <- gzfile(path)
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
}
write_tsv <- function(x, name) {
  file <- file.path(data_dir, name)
  if (endsWith(file, ".gz")) {
    file <- gzfile(file, "wt")
    on.exit(close(file))
  }
  write.table(x, file, row.names = FALSE, quote = FALSE, sep = "\t", na = "NA")
}

pseudobulk <- read_tsv(file.path(stage3, "pseudobulk_counts.tsv.gz"))
features <- pseudobulk[c("feature_id", "gene_symbol")]
symbols <- features$gene_symbol
unique_symbol <- symbols != "" & !duplicated(symbols) & !duplicated(symbols, fromLast = TRUE)
symbols_to_id <- setNames(features$feature_id[unique_symbol], symbols[unique_symbol])
org <- org.Mm.eg.db::org.Mm.eg.db
go_date <- AnnotationDbi::metadata(org)$value[AnnotationDbi::metadata(org)$name == "GOSOURCEDATE"]
stopifnot(identical(go_date, "2025-07-22"))
annotated <- intersect(names(symbols_to_id), AnnotationDbi::keys(org, keytype = "SYMBOL"))
mouse_go <- suppressMessages(AnnotationDbi::select(org, annotated, c("GOALL", "ONTOLOGYALL"), keytype = "SYMBOL"))
bp <- mouse_go[which(mouse_go$ONTOLOGYALL == "BP"), c("SYMBOL", "GOALL")]
pathways <- lapply(split(unname(symbols_to_id[bp$SYMBOL]), bp$GOALL), unique)

run_oligodendrocyte_go <- function() {
  rankings <- read_tsv(file.path(data_dir, "mature_oligodendrocyte_rankings.tsv.gz"))
  fits <- c("main", paste0("without_", c("M1", "M2", "M3", "C1", "C2", "C3")))
  stopifnot(setequal(fits, rankings$fit_id), !anyDuplicated(rankings[c("fit_id", "feature_id")]),
            all(is.finite(rankings$signed_ql)))
  gsea <- setNames(Map(function(fit_id, seed) {
    values <- rankings[rankings$fit_id == fit_id, ]
    values <- values[order(-values$signed_ql, values$feature_id), ]
    set.seed(seed)
    as.data.frame(fgsea::fgseaMultilevel(pathways, setNames(values$signed_ql, values$feature_id),
                                         minSize = 10L, maxSize = 500L, eps = 1e-10, nproc = 1L))
  }, fits, 441004L + seq_along(fits)), fits)

  main <- gsea$main
  main$term <- unname(AnnotationDbi::Term(GO.db::GOTERM[main$pathway]))
  loo <- do.call(cbind, lapply(gsea[-1], function(z) z$NES[match(main$pathway, z$pathway)]))
  colnames(loo) <- paste0("NES_", names(gsea)[-1])
  main$loo_tested <- rowSums(is.finite(loo))
  main$loo_same_direction <- rowSums(sign(loo) == sign(main$NES), na.rm = TRUE)
  main <- cbind(main[setdiff(names(main), "leadingEdge")], loo)
  main <- main[order(main$padj, main$pathway), ]
  write_tsv(main, "mature_oligodendrocyte_go_summary.tsv")
  full <- do.call(rbind, Map(function(x, fit_id) {
    x$leadingEdge <- vapply(x$leadingEdge, paste, "", collapse = ",")
    data.frame(fit_id = fit_id, x)
  }, gsea, names(gsea)))
  write_tsv(full, "mature_oligodendrocyte_go_full.tsv.gz")
  main
}
if (!shared_only) main <- run_oligodendrocyte_go()

lib <- read_tsv(file.path(stage3, "library_qc.tsv"))
astro <- which(lib$lineage == "astrocyte_primary")
oligo <- which(lib$lineage == "mature_oligodendrocyte_comparator")
oligo <- oligo[match(lib$sample_id[astro], lib$sample_id[oligo])]
stopifnot(identical(lib$sample_id[astro], lib$sample_id[oligo]),
          identical(lib$batch[astro], lib$batch[oligo]), identical(lib$condition[astro], lib$condition[oligo]))
matrix <- as.matrix(pseudobulk[lib$library_id])
rownames(matrix) <- features$feature_id
raw_cpm <- edgeR::cpm(matrix, lib.size = lib$effective_library_umi)
log_cpm <- edgeR::cpm(matrix, lib.size = lib$effective_library_umi, log = TRUE, prior.count = 1)
meta <- lib[astro, c("sample_id", "condition", "batch")]
meta$condition <- factor(meta$condition, levels = c("Control", "CUMS"))
meta$batch <- factor(meta$batch)
locked <- read_tsv(file.path(data_dir, "locked_module.tsv"))
stopifnot(nrow(locked) == 140L, all(locked$weight == 1L))
sets <- list(all_GO_0097190 = pathways[["GO:0097190"]], locked_astrocyte_140 = locked$feature_id)

fit_paired <- function(set, label, standardize, outcomes = "paired_difference") {
  measured <- rowSums(raw_cpm[set, astro, drop = FALSE] >= 1) >= 2 &
              rowSums(raw_cpm[set, oligo, drop = FALSE] >= 1) >= 2
  keep <- set[measured]
  calculate <- function(inc) {
    x <- t(log_cpm[keep, c(astro[inc], oligo[inc]), drop = FALSE])
    if (standardize) x <- scale(x)
    scores <- rowMeans(x)
    data.frame(astrocyte_score = scores[seq_along(inc)],
               oligodendrocyte_score = scores[length(inc) + seq_along(inc)])
  }
  score_libraries <- function(inc) {
    scores <- calculate(inc)
    model_data <- cbind(meta[inc, ], scores)
    model_data$paired_difference <- scores$astrocyte_score - scores$oligodendrocyte_score
    model_data
  }
  all_samples <- seq_len(nrow(meta))
  full <- score_libraries(all_samples)
  omitted <- lapply(all_samples, function(i) score_libraries(all_samples[-i]))
  scale_name <- if (standardize) "common_gene_z_score" else "log2_CPM"
  effects <- lapply(outcomes, function(outcome) {
    form <- reformulate(c("batch", "condition"), response = outcome)
    model <- lm(form, data = full)
    beta <- unname(coef(model)["conditionCUMS"])
    ci <- confint(model, "conditionCUMS")
    p <- coef(summary(model))["conditionCUMS", "Pr(>|t|)"]
    loo <- vapply(omitted, function(z) unname(coef(lm(form, data = z))["conditionCUMS"]), numeric(1L))
    list(effect = data.frame(set = label, scale = scale_name, genes_in_set = length(set), genes_used = length(keep),
                             samples = nrow(meta), beta_astro_minus_oligo = beta, ci_low = ci[1, 1],
                             ci_high = ci[1, 2], p = p, loo_same_direction = sum(sign(loo) == sign(beta))),
         loo = loo)
  })
  names(effects) <- outcomes
  summary <- do.call(rbind, lapply(effects, `[[`, "effect"))
  rownames(summary) <- NULL
  if (length(outcomes) > 1L) {
    summary$outcome <- outcomes
    names(summary)[names(summary) == "beta_astro_minus_oligo"] <- "beta"
    for (outcome in outcomes) full[[paste0("loo_", outcome)]] <- effects[[outcome]]$loo
  } else {
    full$beta_when_sample_omitted <- effects[[1]]$loo
  }
  list(effect = summary,
       scores = data.frame(set = label, scale = scale_name, full),
       membership = data.frame(set = label, scale = scale_name, feature_id = set, used = measured))
}

if (!shared_only) {
  paired <- unlist(lapply(names(sets), function(label) {
    lapply(c(TRUE, FALSE), function(standardize) fit_paired(sets[[label]], label, standardize))
  }), recursive = FALSE)
  for (key in c("effect", "scores", "membership")) {
    write_tsv(do.call(rbind, lapply(paired, `[[`, key)), paste0("paired_glial_", key, ".tsv"))
  }
  cat("Mature oligodendrocyte GO results\n")
  print(main[main$pathway %in% c("GO:0097190", "GO:0071384"), c("pathway", "term", "NES", "padj", "size", "loo_same_direction")], row.names = FALSE)
  cat("Paired comparisons\n")
  print(do.call(rbind, lapply(paired, `[[`, "effect")), row.names = FALSE)
} else {
  # Fix membership from GO annotations, independently of the leading-edge intersection.
  go_ids <- c(protein_folding = "GO:0006457", ion_homeostasis = "GO:0050801")
  selected_sets <- setNames(pathways[unname(go_ids)], names(go_ids))
  stopifnot(!anyNA(names(selected_sets)), all(lengths(selected_sets) > 0))
  selected_sets$protein_folding_without_Fkbp5 <- setdiff(selected_sets$protein_folding, "ENSMUSG00000024222")
  outcomes <- c("astrocyte_score", "oligodendrocyte_score", "paired_difference")
  results <- unlist(lapply(names(selected_sets), function(label) {
    lapply(c(TRUE, FALSE), function(standardize) {
      fit_paired(selected_sets[[label]], label, standardize, outcomes = outcomes)
    })
  }), recursive = FALSE)
  effects <- do.call(rbind, lapply(results, `[[`, "effect"))
  primary <- effects$set %in% names(go_ids) & effects$scale == "common_gene_z_score"
  effects$holm_p_primary_6 <- NA_real_
  effects$holm_p_primary_6[primary] <- p.adjust(effects$p[primary], method = "holm")
  write_tsv(effects, "shared_glial_pathway_effects.tsv")
  for (key in c("scores", "membership")) {
    write_tsv(do.call(rbind, lapply(results, `[[`, key)), paste0("shared_glial_pathway_", key, ".tsv"))
  }
  astro_go <- read_tsv(file.path(data_dir, "gsea_full.tsv.gz"))
  oligo_go <- read_tsv(file.path(data_dir, "mature_oligodendrocyte_go_full.tsv.gz"))
  astro_de <- read_tsv(file.path(stage3, "astrocyte_primary_de.tsv"))
  oligo_de <- read_tsv(file.path(stage3, "mature_oligodendrocyte_comparator_de.tsv"))
  shared <- do.call(rbind, lapply(names(go_ids), function(label) {
    id <- go_ids[[label]]
    le_astro <- strsplit(astro_go$leadingEdge[astro_go$fit_id == "main" & astro_go$pathway == id], ",")
    le_oligo <- strsplit(oligo_go$leadingEdge[oligo_go$fit_id == "main" & oligo_go$pathway == id], ",")
    stopifnot(length(le_astro) == 1L, length(le_oligo) == 1L)
    common <- intersect(le_astro[[1]], le_oligo[[1]])
    a <- astro_de[match(common, astro_de$feature_id), ]
    o <- oligo_de[match(common, oligo_de$feature_id), ]
    stopifnot(identical(a$feature_id, common), identical(o$feature_id, common),
              identical(a$gene_symbol, o$gene_symbol))
    data.frame(set = label, go_id = id, feature_id = common, gene_symbol = a$gene_symbol,
               astrocyte_log2fc = a$logFC, oligodendrocyte_log2fc = o$logFC,
               astrocyte_fdr = a$FDR, oligodendrocyte_fdr = o$FDR,
               astrocyte_loo_direction = a$loo_n_same_direction,
               oligodendrocyte_loo_direction = o$loo_n_same_direction)
  }))
  write_tsv(shared, "shared_glial_pathway_leading_genes.tsv")
  print(effects, row.names = FALSE)
}
