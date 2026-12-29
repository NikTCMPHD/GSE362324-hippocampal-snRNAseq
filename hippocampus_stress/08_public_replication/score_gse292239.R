# Use the author's animal-level count assay and estimate the baseline CRS effect.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
project <- "hippocampus_stress"
arguments <- commandArgs(trailingOnly = TRUE)
subtypes <- identical(arguments, "--dg-ca3")
if (length(arguments) && !subtypes) stop("Usage: score_gse292239.R [--dg-ca3]")
base <- file.path(project, "08_public_replication")
ref <- file.path(base, "reference")
out <- file.path(base, "data")
local_lib <- normalizePath(file.path(project, "01_data_prep", "r-library"), mustWork = TRUE)
.libPaths(c(if (.Platform$OS.type == "windows") shortPathName(local_lib) else local_lib, .libPaths()))
read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
write_tsv <- function(x, file) write.table(x, file.path(out, file), sep = "\t", quote = FALSE, row.names = FALSE)

fixed <- read_tsv(file.path(project, "07_protein_folding_scope", "data", "protein_folding_cross_lineage_genes.tsv"))
core <- with(fixed, n_stable_positive == 4L & n_leading_edge == 4L)
stopifnot(nrow(fixed) == 155L, sum(core) == 15L, !anyDuplicated(fixed$gene_symbol))
sample_key <- read_tsv(file.path(project, "06_result_audit", "data", "waag_sample_crosswalk.tsv"))
stopifnot(nrow(sample_key) == 23L, !anyDuplicated(sample_key$author_sample))

read_author_counts <- function() {
  extent <- read_tsv(file.path(out, "gse292239_assay001_extent.tsv"))
  file <- file.path(ref, "2025_waag_CRS_snRNA.assays.h5")
  stopifnot(nrow(extent) == 1L, file.info(file)$size >= extent$required_prefix)
  tmp <- tempfile("waag-count-assay-", fileext = ".h5")
  on.exit(unlink(tmp))
  if (!file.copy(file, tmp)) stop("Unable to stage the released HDF5 count assay")
  if (file.info(tmp)$size < extent$logical_file_size) {
    # All assay001 index and data chunks have been verified in the available prefix.
    stream <- file(tmp, open = "r+b")
    seek(stream, extent$logical_file_size - 1, rw = "write")
    writeBin(as.raw(0), stream)
    close(stream)
  }
  h <- hdf5r::H5File$new(tmp, mode = "r")
  on.exit(h$close_all(), add = TRUE, after = FALSE)
  counts <- h[["assay001"]][, ]
  stopifnot(identical(dim(counts), c(15461L, 506L)), all(is.finite(counts)), all(counts >= 0), all(counts == floor(counts)))
  counts
}

se <- readRDS(file.path(ref, "2025_waag_CRS_snRNA.se.rds"))
assay_names <- names(attr(attr(attr(se, "assays"), "data"), "listData"))
stopifnot(length(assay_names) > 0L, assay_names[[1L]] == "counts")
counts <- read_author_counts()
col_data <- attr(se, "colData")
info <- attr(col_data, "listData")
columns <- attr(col_data, "rownames")
genes <- attr(se, "NAMES")
if (is.null(genes)) genes <- attr(attr(se, "elementMetadata"), "rownames")
stopifnot(length(genes) == nrow(counts), is.character(genes), !anyDuplicated(genes),
          length(columns) == ncol(counts), !anyDuplicated(columns),
          all(c("Sample", "Treatment", "TimePoint", "GEM_batch", "ncells") %in% names(info)))
rownames(counts) <- genes
meta <- data.frame(column_id = columns, sample = info$Sample, condition = info$Treatment,
                   timepoint = info$TimePoint, batch = info$GEM_batch, nuclei = info$ncells)
key <- sample_key[match(as.character(meta$sample), sample_key$author_sample), ]
stopifnot(!anyNA(key$accession), all(as.character(meta$condition) == key$author_treatment),
          all(as.character(meta$timepoint) == key$timepoint), all(meta$batch == key$gem_batch))
meta$lineage <- NA_character_
meta$lineage[startsWith(columns, "nonNeuronal.astrocytes.")] <- "astrocytes"
meta$lineage[startsWith(columns, "nonNeuronal.oligodendrocyte.")] <- "oligodendrocytes"
meta$lineage[startsWith(columns, "Neuronal.ExN.")] <- "excitatory_neurons"
is_astro <- !is.na(meta$lineage) & meta$lineage == "astrocytes"
stopifnot(sum(is_astro) == 23L, all(meta$nuclei[is_astro] == key$astrocyte_nuclei[is_astro]))
lineages <- c("astrocytes", "oligodendrocytes", "excitatory_neurons")
if (subtypes) {
  labels <- c(DG = "Neuronal.ExN.DG.", ventral_CA3 = "Neuronal.ExN.CA3-ve.")
  for (lineage in names(labels)) {
    selected <- startsWith(columns, labels[[lineage]])
    stopifnot(sum(selected) == 23L, setequal(meta$sample[selected], sample_key$author_sample),
              !anyDuplicated(meta$sample[selected]), all(meta$nuclei[selected] >= 50L),
              all(columns[selected] == paste0(labels[[lineage]], meta$sample[selected])))
    meta$lineage[selected] <- lineage
  }
  lineages <- names(labels)
}

fit_set <- function(matrix, design, label, member, lineage, samples) {
  cpm <- edgeR::cpm(matrix)
  logcpm <- edgeR::cpm(matrix, log = TRUE, prior.count = 1)
  rows <- match(fixed$gene_symbol, rownames(logcpm))
  values <- logcpm[rows, , drop = FALSE]
  keep <- member & !is.na(rows) & rowSums(cpm[rows, , drop = FALSE] >= 1, na.rm = TRUE) >= 2L &
    apply(values, 1L, function(z) all(is.finite(z)) && sd(z) > 0)
  stopifnot(sum(keep) >= ceiling(0.70 * sum(member)))
  assay <- values[keep, , drop = FALSE]
  samples$score <- rowMeans(scale(t(assay)))
  model <- lm(score ~ batch + condition * timepoint, data = samples)
  term <- "conditionRestraint"
  stopifnot(model$rank == ncol(design), df.residual(model) == 10L)
  beta <- unname(coef(model)[term])
  ci <- confint(model, term)
  omitted <- vapply(seq_len(nrow(samples)), function(i) {
    s <- samples[-i, ]
    s$score <- rowMeans(scale(t(assay[, -i, drop = FALSE])))
    if (!all(is.finite(s$score))) return(NA_real_)
    unname(coef(lm(score ~ batch + condition * timepoint, data = s))[term])
  }, numeric(1L))
  model_base <- samples$timepoint == "Control"
  time <- NULL
  if (subtypes) {
    additive <- lm(score ~ batch + condition + timepoint, data = samples)
    stopifnot(additive$rank == model$rank - 3L)
    comparison <- anova(additive, model)
    time <- data.frame(lineage = lineage, set = label, interaction_df = comparison$Df[2L],
                       residual_df = df.residual(model), interaction_f = comparison$F[2L],
                       interaction_p = comparison$`Pr(>F)`[2L])
  }
  list(effect = data.frame(lineage = lineage, set = label, animals = nrow(samples),
                           baseline_control = sum(model_base & samples$condition == "Handling"),
                           baseline_crs = sum(model_base & samples$condition == "Restraint"),
                           genes = sum(member), genes_used = sum(keep), beta = beta, ci_low = ci[1L],
                           ci_high = ci[2L], p = summary(model)$coef[term, 4L],
                           baseline_unadjusted = with(samples[model_base, ], mean(score[condition == "Restraint"]) -
                                                        mean(score[condition == "Handling"])),
                           loo_same_direction = sum(sign(omitted) == sign(beta), na.rm = TRUE),
                           loo_estimable = sum(is.finite(omitted))),
       scores = data.frame(lineage = lineage, set = label, samples, omitted_beta = omitted),
       coverage = data.frame(lineage = lineage, set = label, fixed[member, c("feature_id", "gene_symbol")],
                             mapped = !is.na(rows[member]), used = keep[member]),
       time = time)
}

fit_lineage <- function(lineage) {
  indices <- which(!is.na(meta$lineage) & meta$lineage == lineage)
  counts_by_sample <- vapply(sample_key$author_sample, function(s) {
    picks <- indices[meta$sample[indices] == s]
    stopifnot(length(picks) >= 1L)
    rowSums(counts[, picks, drop = FALSE])
  }, numeric(nrow(counts)))
  rownames(counts_by_sample) <- rownames(counts)
  sample_meta <- data.frame(sample_id = sample_key$accession, author_sample = sample_key$author_sample,
                            condition = factor(sample_key$author_treatment, levels = c("Handling", "Restraint")),
                            timepoint = factor(sample_key$timepoint, levels = c("Control", "15min", "45min", "3h")),
                            batch = factor(sample_key$gem_batch),
                            nuclei = vapply(sample_key$author_sample, function(s) sum(meta$nuclei[indices][meta$sample[indices] == s]), numeric(1L)))
  design <- model.matrix(~ batch + condition * timepoint, sample_meta)
  stopifnot(all(colSums(counts_by_sample) > 0), all(sample_meta$nuclei > 0), qr(design)$rank == 13L)
  y <- edgeR::DGEList(counts_by_sample)
  y <- edgeR::normLibSizes(y, method = "TMM")
  list(fit_set(y, design, "fixed_155", rep(TRUE, nrow(fixed)), lineage, sample_meta),
       fit_set(y, design, "shared_15", core, lineage, sample_meta))
}

results <- unlist(lapply(lineages, fit_lineage), recursive = FALSE)
merge <- function(key) do.call(rbind, lapply(results, `[[`, key))
effects <- merge("effect")
prefix <- if (subtypes) "gse292239_dg_ca3" else "gse292239"
if (subtypes) {
  effects$holm_p_four_baseline_tests <- p.adjust(effects$p, method = "holm")
  time <- merge("time")
  time$holm_p_four_interaction_tests <- p.adjust(time$interaction_p, method = "holm")
  write_tsv(time, paste0(prefix, "_interaction.tsv"))
  print(time, row.names = FALSE)
} else {
  effects$holm_p_three_lineages <- ave(effects$p, effects$set, FUN = function(x) p.adjust(x, method = "holm"))
}
write_tsv(effects, paste0(prefix, "_effects.tsv"))
write_tsv(merge("scores"), paste0(prefix, "_scores.tsv"))
write_tsv(merge("coverage"), paste0(prefix, "_coverage.tsv"))
print(effects, row.names = FALSE)
