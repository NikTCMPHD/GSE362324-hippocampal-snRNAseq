# Exploratory subgroup analysis of the fixed discovery module.
source("hippocampus_stress/06_result_audit/score_external_module.R")

original <- "hippocampus_stress/04_external_validation/data"
go_ids <- c(intrinsic = "GO:0097193", extrinsic = "GO:0097191",
            positive_regulation = "GO:0043065", negative_regulation = "GO:0043066",
            execution_phase = "GO:0097194")
org <- org.Mm.eg.db::org.Mm.eg.db
go_date <- AnnotationDbi::metadata(org)$value[AnnotationDbi::metadata(org)$name == "GOSOURCEDATE"]
stopifnot(identical(go_date, "2025-07-22"))
annotations <- suppressMessages(AnnotationDbi::select(org, locked$gene_symbol,
                                                       c("GOALL", "ONTOLOGYALL"), keytype = "SYMBOL"))
groups <- lapply(go_ids, function(id) {
  symbols <- annotations$SYMBOL[which(annotations$GOALL == id & annotations$ONTOLOGYALL == "BP")]
  which(locked$gene_symbol %in% symbols)
})
stopifnot(identical(unname(lengths(groups)), c(80L, 38L, 49L, 81L, 7L)))
formal_groups <- groups[1:4]

expression <- read_tsv(file.path(original, "sample_gene_expression.tsv"))
sample_info <- read_tsv(file.path(original, "sample_scores.tsv"))
coverage <- read_tsv(file.path(original, "gene_coverage.tsv"))

prepare_saved_assay <- function(cohort, lineage) {
  m <- sample_info[sample_info$cohort == cohort & sample_info$lineage == lineage, ]
  x <- expression[expression$cohort == cohort & expression$lineage == lineage, ]
  g <- coverage[coverage$cohort == cohort & coverage$lineage == lineage, ]
  index <- expand.grid(feature_id = locked$feature_id, sample_id = m$sample_id, stringsAsFactors = FALSE)
  values <- x$expression[match(paste(index$feature_id, index$sample_id), paste(x$feature_id, x$sample_id))]
  usable <- g$status[match(locked$feature_id, g$feature_id)] == "usable"
  stopifnot(!anyDuplicated(m$sample_id), !anyNA(usable), !anyDuplicated(x[c("feature_id", "sample_id")]))
  list(samples = m, log_cpm = matrix(values, nrow = nrow(locked)), usable = usable)
}

assays <- list(
  discovery_astrocytes = prepare_saved_assay("DOE20224083_discovery", "astrocyte_primary"),
  GSE125441_whole_hippocampus = prepare_saved_assay("GSE125441", "hippocampus_bulk"),
  GSE139684_TRAP_susceptible = prepare_count_assay("GSE139684", "stressed", "not_recorded_in_GEO"),
  GSE139684_TRAP_resilient = prepare_count_assay("GSE139684", "resilient", "not_recorded_in_GEO"),
  GSE281404_WT_male = prepare_count_assay("GSE281404", "stressed", "male"),
  GSE281404_WT_female = prepare_count_assay("GSE281404", "stressed", "female")
)

fit_score <- function(values, samples, with_ci = TRUE) {
  samples$condition <- factor(samples$condition, levels = c("Control", "Stress"))
  samples$score <- values
  design <- if ("batch" %in% names(samples) && length(unique(samples$batch)) > 1L) {
    score ~ factor(batch) + condition
  } else {
    score ~ condition
  }
  fit <- lm(design, data = samples)
  stopifnot(fit$rank == length(coef(fit)), df.residual(fit) >= 1L, !anyNA(coef(fit)))
  beta <- unname(coef(fit)["conditionStress"])
  if (!with_ci) return(beta)
  ci <- confint(fit, "conditionStress")
  c(beta = beta, ci_low = ci[1, 1], ci_high = ci[1, 2], p = coef(summary(fit))["conditionStress", "Pr(>|t|)"])
}

score_subgroup <- function(assay, comparison, group) {
  members <- formal_groups[[group]]
  keep <- members[assay$usable[members]]
  samples <- assay$samples
  selected <- seq_len(nrow(samples))
  stopifnot(length(keep) >= 10L, length(keep) / length(members) >= 0.70)
  score <- function(cols) rowMeans(scale(t(assay$log_cpm[keep, cols, drop = FALSE])))
  effect <- fit_score(score(selected), samples)
  leave_one <- vapply(selected, function(i) {
    fit_score(score(selected[-i]), samples[-i, , drop = FALSE], with_ci = FALSE)
  }, numeric(1L))
  data.frame(comparison = comparison, subgroup = group, go_id = go_ids[[group]],
             n_control = sum(samples$condition == "Control"), n_stress = sum(samples$condition == "Stress"),
             genes_used = length(keep), genes_total = length(members), beta = effect["beta"],
             ci_low = effect["ci_low"], ci_high = effect["ci_high"], p = effect["p"],
             loo_positive = sum(leave_one > 0), loo_same_direction = sum(sign(leave_one) == sign(effect["beta"])),
             loo_total = length(leave_one), row.names = NULL)
}

effects <- do.call(rbind, lapply(names(assays), function(comparison) {
  do.call(rbind, lapply(names(formal_groups), function(group) score_subgroup(assays[[comparison]], comparison, group)))
}))
external <- effects$comparison != "discovery_astrocytes"
stopifnot(sum(external) == 20L)
effects$holm_p_external_20 <- NA_real_
effects$holm_p_external_20[external] <- p.adjust(effects$p[external], method = "holm")
write_tsv(effects, "apoptosis_subgroup_effects.tsv")

memberships <- do.call(rbind, lapply(names(groups), function(group) {
  data.frame(subgroup = group, go_id = go_ids[[group]], locked[groups[[group]], ], row.names = NULL)
}))
write_tsv(memberships, "apoptosis_subgroup_memberships.tsv")

# This branch is below the module-size threshold. Report gene-level directions only.
execution <- do.call(rbind, lapply(names(assays), function(comparison) {
  assay <- assays[[comparison]]
  members <- groups$execution_phase
  shifts <- vapply(members, function(i) {
    if (!assay$usable[i]) return(NA_real_)
    fit_score(as.numeric(scale(assay$log_cpm[i, ])), assay$samples, with_ci = FALSE)
  }, numeric(1L))
  data.frame(comparison = comparison, gene_symbol = locked$gene_symbol[members],
             feature_id = locked$feature_id[members], standardized_effect = shifts,
             direction = ifelse(is.na(shifts), "not_measurable",
                                ifelse(shifts > 0, "higher", ifelse(shifts < 0, "lower", "unchanged"))))
}))
write_tsv(execution, "apoptosis_execution_gene_directions.tsv")
print(effects, row.names = FALSE)
