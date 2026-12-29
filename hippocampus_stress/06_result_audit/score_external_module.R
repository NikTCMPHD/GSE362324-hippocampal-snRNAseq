# Score the frozen 140-gene module in independent, complementary mouse data.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
base <- "hippocampus_stress/06_result_audit"
local_library <- normalizePath("hippocampus_stress/01_data_prep/r-library", mustWork = TRUE)
if (.Platform$OS.type == "windows") local_library <- shortPathName(local_library)
.libPaths(c(local_library, .libPaths()))

read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
write_tsv <- function(x, name) {
  write.table(x, file.path(base, "data", name), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
locked <- read_tsv("hippocampus_stress/04_external_validation/data/locked_module.tsv")
meta <- read_tsv(file.path(base, "data", "external_selected_samples.tsv"))
stopifnot(nrow(locked) == 140L, !anyDuplicated(locked$feature_id), !anyDuplicated(locked$gene_symbol),
          all(locked$weight == 1), !anyDuplicated(meta$sample_id))

read_counts <- function(row) {
  infile <- file.path(base, "reference", row$file)
  a <- read.delim(gzfile(infile), header = FALSE, col.names = c("gene", "count"),
                  stringsAsFactors = FALSE, quote = "", fill = FALSE)
  a$count <- suppressWarnings(as.numeric(a$count))
  if (is.na(a$count[1]) && all(is.finite(a$count[-1]))) a <- a[-1, ]
  a <- a[!startsWith(a$gene, "__"), ]
  stopifnot(nrow(a) >= 5000, all(is.finite(a$count)), all(a$count >= 0), all(a$count == floor(a$count)),
            !anyDuplicated(a$gene), !anyNA(a$gene))
  setNames(a$count, a$gene)
}

prepare_count_assay <- function(cohort, stress_group, sex = "male") {
  sub <- meta[meta$cohort == cohort & meta$sex == sex & meta$group %in% c("control", stress_group), ]
  stopifnot(any(sub$group == "control"), any(sub$group == stress_group))
  sub$condition <- factor(ifelse(sub$group == "control", "Control", "Stress"), levels = c("Control", "Stress"))
  stopifnot(all(table(sub$condition) >= 3))
  profiles <- lapply(seq_len(nrow(sub)), function(i) read_counts(sub[i, ]))
  ids <- names(profiles[[1]])
  stopifnot(all(vapply(profiles, function(x) setequal(names(x), ids), logical(1L))))
  counts <- vapply(profiles, function(x) x[ids], numeric(length(ids)))
  dimnames(counts) <- list(ids, sub$sample_id)
  dge <- edgeR::calcNormFactors(edgeR::DGEList(counts = counts), method = "TMM")
  match_keys <- if (all(startsWith(ids, "ENSMUSG"))) locked$feature_id else locked$gene_symbol
  lookup <- if (all(startsWith(ids, "ENSMUSG"))) sub("\\.[0-9]+$", "", ids) else ids
  stopifnot(!anyDuplicated(lookup))
  mapped <- match(match_keys, lookup)
  log_cpm <- edgeR::cpm(dge, log = TRUE, prior.count = 1)[mapped, , drop = FALSE]
  raw_cpm <- edgeR::cpm(dge)[mapped, , drop = FALSE]
  usable <- !is.na(mapped) & rowSums(raw_cpm >= 1, na.rm = TRUE) >= 2L &
    apply(log_cpm, 1L, function(x) all(is.finite(x)) && sd(x) > 0)
  list(samples = sub, log_cpm = log_cpm, usable = usable, input_gene_id = ids[mapped],
       effective_lib_size = dge$samples$lib.size * dge$samples$norm.factors)
}

fit_module <- function(cohort, stress_group, sex = "male") {
  input <- prepare_count_assay(cohort, stress_group, sex)
  sub <- input$samples
  log_cpm <- input$log_cpm
  usable <- input$usable
  stopifnot(mean(usable) >= 0.70)
  weights <- locked$weight[usable]
  scores <- function(cols) as.numeric(scale(t(log_cpm[usable, cols, drop = FALSE])) %*% weights / sum(weights))
  selected <- seq_len(nrow(sub))
  sub$module_score <- scores(selected)
  full <- lm(module_score ~ condition, data = sub)
  beta <- unname(coef(full)["conditionStress"])
  ci <- confint(full, "conditionStress")
  sub$leave_this_out_beta <- vapply(selected, function(i) {
    reduced <- sub[-i, , drop = FALSE]
    reduced$module_score <- scores(selected[-i])
    unname(coef(lm(module_score ~ condition, data = reduced))["conditionStress"])
  }, numeric(1L))
  sub$comparison <- stress_group
  sub$effective_lib_size <- input$effective_lib_size
  list(effect = data.frame(cohort = cohort, comparison = stress_group, sex = sex,
                           unit = sub$biological_unit[1], n_control = sum(sub$condition == "Control"),
                           n_stress = sum(sub$condition == "Stress"), genes_matched = sum(!is.na(input$input_gene_id)),
                           genes_used = sum(usable), module_genes = nrow(locked), beta = beta,
                           ci_low = ci[1, 1], ci_high = ci[1, 2], p = coef(summary(full))["conditionStress", "Pr(>|t|)"],
                           loo_same_direction = sum(sign(sub$leave_this_out_beta) == sign(beta)),
                           loo_total = nrow(sub)),
       samples = sub,
       coverage = data.frame(cohort = cohort, comparison = stress_group, sex = sex,
                             gene_id = locked$feature_id, gene_symbol = locked$gene_symbol,
                             input_gene_id = input$input_gene_id, used = usable))
}

if (sys.nframe() == 0L) {
  cohorts <- list(fit_module("GSE139684", "stressed", "not_recorded_in_GEO"),
                  fit_module("GSE139684", "resilient", "not_recorded_in_GEO"),
                  fit_module("GSE281404", "stressed"), fit_module("GSE281404", "stressed", "female"))
  effects <- do.call(rbind, lapply(cohorts, `[[`, "effect"))
  effects$holm_p_four_comparisons <- p.adjust(effects$p, method = "holm")
  write_tsv(effects, "external_complementary_effects.tsv")
  write_tsv(do.call(rbind, lapply(cohorts, `[[`, "samples")), "external_complementary_scores.tsv")
  write_tsv(do.call(rbind, lapply(cohorts, `[[`, "coverage")), "external_complementary_coverage.tsv")
  print(effects, row.names = FALSE)
}
