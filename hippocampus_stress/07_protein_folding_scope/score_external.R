# Test the same protein folding module in the eligible external expression matrices.
project <- "hippocampus_stress"
audit <- file.path(project, "06_result_audit")
validation <- file.path(project, "04_external_validation")
out <- file.path(project, "07_protein_folding_scope", "data")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source(file.path(audit, "score_external_module.R"))

membership <- read_tsv(file.path(validation, "data", "shared_glial_pathway_membership.tsv"))
ids <- with(membership, feature_id[set == "protein_folding" & scale == "common_gene_z_score" & used])
symbols <- read.delim(gzfile(file.path(project, "03_pseudobulk", "data", "pseudobulk_counts.tsv.gz")))
locked <- data.frame(feature_id = ids, gene_symbol = symbols$gene_symbol[match(ids, symbols$feature_id)], weight = 1L)
stopifnot(nrow(locked) == 155L, !anyDuplicated(locked$feature_id), !anyDuplicated(locked$gene_symbol),
          !anyNA(locked$gene_symbol))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(!length(args) || identical(args, "--shared-leading-core"))
suffix <- ""
if (length(args)) {
  shared <- read_tsv(file.path(out, "protein_folding_cross_lineage_genes.tsv"))
  stopifnot(setequal(shared$feature_id, locked$feature_id))
  shared_ids <- with(shared, feature_id[n_stable_positive == 4L & n_leading_edge == 4L])
  locked <- locked[locked$feature_id %in% shared_ids, , drop = FALSE]
  stopifnot(nrow(locked) == 15L)
  suffix <- "_shared_core"
}

fit_normalized_bulk <- function() {
  file <- file.path(validation, "reference", "GSE125441_HIP_NormReadCounts.csv.gz")
  x <- read.csv(gzfile(file), check.names = FALSE)
  columns <- c(paste0("HIP_Control", 1:8, "_C", 1:8),
               paste0("HIP_UCMS", 1:8, "_", c("S1", "S2", "S3", "S4", "S5", "S7", "S8", "BS2")))
  stopifnot(identical(colnames(x), c("Entrez_ID", "Gene_Symbol", columns)), !anyDuplicated(x$Entrez_ID))
  links <- AnnotationDbi::select(org.Mm.eg.db::org.Mm.eg.db, locked$feature_id, "ENTREZID", keytype = "ENSEMBL")
  matched <- vapply(seq_len(nrow(locked)), function(i) {
    hits <- intersect(as.character(x$Entrez_ID), links$ENTREZID[links$ENSEMBL == locked$feature_id[i]])
    if (length(hits) == 1L) return(match(hits, x$Entrez_ID))
    by_symbol <- which(x$Gene_Symbol == locked$gene_symbol[i])
    if (length(hits) == 0L && length(by_symbol) == 1L) return(by_symbol)
    NA_integer_
  }, integer(1L))
  matched[duplicated(matched) | duplicated(matched, fromLast = TRUE)] <- NA_integer_
  expr <- as.matrix(x[matched, columns])
  keep <- !is.na(matched) & apply(expr, 1L, function(z) all(is.finite(z)) && sd(z) > 0)
  stopifnot(mean(keep) >= 0.70)
  treatment <- factor(rep(c("Control", "Stress"), each = 8L), levels = c("Control", "Stress"))
  calc <- function(idx) rowMeans(scale(t(expr[keep, idx, drop = FALSE])))
  idx <- seq_along(columns)
  values <- calc(idx)
  model <- lm(values ~ treatment)
  ci <- confint(model, "treatmentStress")
  beta <- unname(coef(model)["treatmentStress"])
  omitted <- vapply(idx, function(i) unname(coef(lm(calc(idx[-i]) ~ treatment[-i]))[2L]), numeric(1L))
  list(effect = data.frame(cohort = "GSE125441", comparison = "stressed", sex = "male", unit = "mouse",
                           n_control = 8L, n_stress = 8L, genes_matched = sum(!is.na(matched)),
                           genes_used = sum(keep), module_genes = nrow(locked), beta = beta,
                           ci_low = ci[1L], ci_high = ci[2L], p = summary(model)$coef["treatmentStress", 4L],
                           loo_same_direction = sum(sign(omitted) == sign(beta)), loo_total = length(idx)),
       samples = data.frame(cohort = "GSE125441", comparison = "stressed", sex = "male",
                            sample_id = paste0("GSM", 3576081:3576096), condition = treatment,
                            module_score = values, leave_this_out_beta = omitted),
       coverage = data.frame(cohort = "GSE125441", comparison = "stressed", sex = "male",
                             gene_id = locked$feature_id, gene_symbol = locked$gene_symbol,
                             input_gene_id = x$Entrez_ID[matched], used = keep))
}

results <- list(fit_normalized_bulk(),
                fit_module("GSE281404", "stressed", "male"), fit_module("GSE281404", "stressed", "female"),
                fit_module("GSE139684", "stressed", "not_recorded_in_GEO"),
                fit_module("GSE139684", "resilient", "not_recorded_in_GEO"))
effects <- do.call(rbind, lapply(results, `[[`, "effect"))
effects$holm_p <- p.adjust(effects$p, method = "holm")
columns <- names(results[[1L]]$samples)
scores <- do.call(rbind, lapply(results, function(r) r$samples[columns]))
coverage <- do.call(rbind, lapply(results, `[[`, "coverage"))
for (name in c("effects", "scores", "coverage")) {
  write.table(get(name), file.path(out, paste0("external_", name, suffix, ".tsv")), sep = "\t",
              quote = FALSE, row.names = FALSE, na = "NA")
}
print(effects, row.names = FALSE)
