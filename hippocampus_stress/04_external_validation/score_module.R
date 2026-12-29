# Score the locked response in discovery pseudobulk and independent cohorts.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
directory <- dirname(script)
data_dir <- file.path(directory, "data")
references <- file.path(directory, "reference")
stage3 <- file.path(directory, "..", "03_pseudobulk", "data")
local_lib <- normalizePath(file.path(directory, "..", "01_data_prep", "r-library"), mustWork = TRUE)
if (.Platform$OS.type == "windows") local_lib <- shortPathName(local_lib)
.libPaths(c(local_lib, .libPaths()))

read_tsv <- function(path) {
  if (endsWith(path, ".gz")) path <- gzfile(path)
  read.delim(path, check.names = FALSE, quote = "", stringsAsFactors = FALSE)
}
write_tsv <- function(x, filename) {
  write.table(x, file.path(data_dir, filename), sep = "\t", quote = FALSE, row.names = FALSE)
}

locked <- read_tsv(file.path(data_dir, "locked_module.tsv"))
stopifnot(nrow(locked) >= 10L, !anyDuplicated(locked$feature_id), all(locked$weight %in% c(-1L, 1L)))
targets <- data.frame(feature_id = c("ENSMUSG00000024222", "ENSMUSG00000066687"),
                      gene_symbol = c("Fkbp5", "Zbtb16"), direction = 1L, weight = 1L)
stopifnot(!any(targets$feature_id %in% locked$feature_id))
genes <- rbind(locked[names(targets)], targets)

estimate <- function(response, meta) {
  meta$condition <- factor(meta$condition, levels = c("Control", "Stress"))
  meta$batch <- factor(meta$batch)
  formula <- if (nlevels(meta$batch) > 1L) response ~ batch + condition else response ~ condition
  if (any(table(meta$condition) < 2L)) return(c(beta = NA, low = NA, high = NA, p = NA))
  fit <- lm(formula, data = meta)
  if (fit$rank < length(coef(fit)) || df.residual(fit) < 1L) return(c(beta = NA, low = NA, high = NA, p = NA))
  term <- "conditionStress"
  conf <- confint(fit, term)
  c(beta = unname(coef(fit)[term]), low = conf[1L], high = conf[2L], p = summary(fit)$coefficients[term, "Pr(>|t|)"])
}

score_cohort <- function(name, lineage, assay, meta, mapping, expression_eligible) {
  stopifnot(identical(meta$sample_id, colnames(assay)), !anyDuplicated(meta$sample_id),
            identical(genes$feature_id, rownames(assay)), length(mapping) == nrow(genes),
            nrow(meta) == ncol(assay), !anyNA(meta$condition), !anyNA(meta$batch))
  finite_variable <- apply(assay, 1L, function(x) all(is.finite(x)) && sd(x) > 0)
  status <- ifelse(is.na(mapping), "unmapped", ifelse(finite_variable & expression_eligible,
                                                     "usable", "low_or_invariant"))
  keep <- status[seq_len(nrow(locked))] == "usable"
  dir_coverage <- tapply(keep, locked$direction, mean)
  coverage <- data.frame(cohort = name, lineage = lineage, genes, source_id = unname(mapping),
                         kind = c(rep("module", nrow(locked)), rep("candidate", nrow(targets))), status = status)
  gate <- sum(keep) >= 10L && mean(keep) >= 0.70 && all(dir_coverage >= 0.70)
  matrix <- assay[seq_len(nrow(locked)), , drop = FALSE][keep, , drop = FALSE]
  fixed_score <- function(columns) {
    z <- scale(t(matrix[, columns, drop = FALSE]))
    if (any(!is.finite(z))) return(rep(NA_real_, length(columns)))
    as.numeric(z %*% locked$weight[keep] / sum(keep))
  }
  sample_indices <- seq_len(nrow(meta))
  score <- if (gate) fixed_score(sample_indices) else rep(NA_real_, nrow(meta))
  n_control <- sum(meta$condition == "Control")
  n_stress <- sum(meta$condition == "Stress")
  eligible_model <- gate && all(is.finite(score)) && n_control >= 3L && n_stress >= 3L
  effect <- if (eligible_model) estimate(score, meta) else c(beta = NA, low = NA, high = NA, p = NA)
  without <- vapply(sample_indices, function(i) {
    if (!is.finite(effect["beta"])) return(NA_real_)
    subset <- sample_indices[-i]
    s <- fixed_score(subset)
    if (any(!is.finite(s))) return(NA_real_)
    estimate(s, meta[subset, , drop = FALSE])["beta"]
  }, numeric(1L))
  same <- sum(sign(without) == sign(effect["beta"]), na.rm = TRUE)
  model_status <- if (!gate) "insufficient_coverage" else if (!is.finite(effect["beta"])) "descriptive_only" else
    if (effect["low"] > 0 && same == nrow(meta)) "same_direction_interval_and_loo" else
      if (effect["high"] < 0) "opposite_direction_interval" else
        if (effect["beta"] > 0) "positive_uncertain_or_sample_sensitive" else "no_positive_reproduction"
  summary <- data.frame(cohort = name, lineage = lineage, n_control = n_control, n_stress = n_stress,
                        module_genes = nrow(locked), genes_used = sum(keep), coverage = mean(keep),
                        coverage_gate = gate, beta = effect["beta"], ci_low = effect["low"],
                        ci_high = effect["high"], p_value = effect["p"], loo_estimable = sum(is.finite(without)),
                        loo_same_direction = same, status = model_status)
  sample_scores <- data.frame(cohort = name, lineage = lineage, meta, module_score = score, loo_beta = without)
  gene_effect <- t(vapply(seq_len(nrow(genes)), function(i) {
    if (status[i] != "usable" || n_control < 3L || n_stress < 3L) return(rep(NA_real_, 4L))
    estimate(assay[i, ], meta)
  }, numeric(4L)))
  gene_stats <- data.frame(coverage, beta = gene_effect[, 1L], ci_low = gene_effect[, 2L],
                           ci_high = gene_effect[, 3L], p_value = gene_effect[, 4L])
  candidate_row <- gene_stats$kind == "candidate"
  gene_stats$candidate_holm <- NA_real_
  gene_stats$candidate_holm[candidate_row] <- p.adjust(gene_stats$p_value[candidate_row], method = "holm")
  values <- data.frame(cohort = name, lineage = lineage, feature_id = rep(genes$feature_id, nrow(meta)),
                       sample_id = rep(meta$sample_id, each = nrow(genes)), expression = as.vector(assay))
  list(summary = summary, sample_scores = sample_scores, coverage = coverage, gene_stats = gene_stats,
       expression = values)
}

score_counts <- function(name, lineage, counts, meta, effective) {
  stopifnot(identical(colnames(counts), meta$sample_id), all(colSums(counts) > 0), !anyDuplicated(rownames(counts)),
            length(effective) == ncol(counts), all(is.finite(effective)), all(effective > 0))
  mapped <- match(genes$feature_id, rownames(counts))
  raw_cpm <- edgeR::cpm(counts, lib.size = effective)
  log_cpm <- edgeR::cpm(counts, lib.size = effective, log = TRUE, prior.count = 1)
  selected <- log_cpm[mapped, , drop = FALSE]
  rownames(selected) <- genes$feature_id
  eligible <- rowSums(raw_cpm[mapped, , drop = FALSE] >= 1, na.rm = TRUE) >= 2L
  score_cohort(name, lineage, selected, meta, rownames(counts)[mapped], eligible)
}

bulk <- read.csv(gzfile(file.path(references, "GSE125441_HIP_NormReadCounts.csv.gz")), check.names = FALSE)
bulk_columns <- c(paste0("HIP_Control", 1:8, "_C", 1:8), paste0("HIP_UCMS", 1:8, "_", c("S1", "S2", "S3", "S4", "S5", "S7", "S8", "BS2")))
stopifnot(identical(colnames(bulk), c("Entrez_ID", "Gene_Symbol", bulk_columns)), !anyDuplicated(bulk$Entrez_ID))
bulk_meta <- data.frame(sample_id = paste0("GSM", 3576081:3576096), source_id = bulk_columns,
                        condition = rep(c("Control", "Stress"), each = 8L), batch = "undocumented")
org <- org.Mm.eg.db::org.Mm.eg.db
links <- AnnotationDbi::select(org, genes$feature_id, "ENTREZID", keytype = "ENSEMBL")
bulk_rows <- vapply(seq_len(nrow(genes)), function(i) {
  hits <- unique(links$ENTREZID[links$ENSEMBL == genes$feature_id[i]])
  hit <- intersect(as.character(bulk$Entrez_ID), na.omit(hits))
  if (length(hit) == 1L) return(match(hit, bulk$Entrez_ID))
  symbol_match <- which(bulk$Gene_Symbol == genes$gene_symbol[i])
  if (length(hit) == 0L && length(symbol_match) == 1L) return(symbol_match)
  NA_integer_
}, integer(1L))
uniquely_mapped <- !is.na(bulk_rows) & !(duplicated(bulk_rows) | duplicated(bulk_rows, fromLast = TRUE))
bulk_rows[!uniquely_mapped] <- NA_integer_
bulk_assay <- as.matrix(bulk[bulk_rows, bulk_columns])
dimnames(bulk_assay) <- list(genes$feature_id, bulk_meta$sample_id)

out <- list(score_cohort("GSE125441", "hippocampus_bulk", bulk_assay, bulk_meta,
                         as.character(bulk$Entrez_ID[bulk_rows]), rep(TRUE, nrow(genes))))

discovery <- read_tsv(file.path(stage3, "pseudobulk_counts.tsv.gz"))
lib <- read_tsv(file.path(stage3, "library_qc.tsv"))
for (lineage in unique(lib$lineage)) {
  m <- lib[lib$lineage == lineage, ]
  x <- as.matrix(discovery[m$library_id])
  dimnames(x) <- list(discovery$feature_id, m$sample_id)
  meta <- data.frame(sample_id = m$sample_id, source_id = m$library_id, condition = ifelse(m$condition == "CUMS", "Stress", "Control"),
                     batch = m$batch, nuclei = m$nuclei)
  out[[length(out) + 1L]] <- score_counts("DOE20224083_discovery", lineage, x, meta, m$effective_library_umi)
}

combine <- function(key) {
  tables <- lapply(out, `[[`, key)
  if (key == "sample_scores") {
    for (i in seq_along(tables)) if (!"nuclei" %in% names(tables[[i]])) tables[[i]]$nuclei <- NA_integer_
    tables <- lapply(tables, `[`, names(tables[[2L]]))
  }
  do.call(rbind, tables)
}
write_tsv(combine("summary"), "cohort_effects.tsv")
write_tsv(combine("sample_scores"), "sample_scores.tsv")
write_tsv(combine("coverage"), "gene_coverage.tsv")
write_tsv(combine("gene_stats"), "gene_effects.tsv")
write_tsv(combine("expression"), "sample_gene_expression.tsv")
print(combine("summary"), row.names = FALSE)
