args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Pass counts.xls, the vendor all-miRNA table, and the output directory.")
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
local_library <- normalizePath("hippocampus_stress/01_data_prep/r-library", mustWork = TRUE)
if (.Platform$OS.type == "windows") local_library <- shortPathName(local_library)
.libPaths(c(local_library, .libPaths()))
library(edgeR)

counts_table <- read.delim(args[1], check.names = FALSE)
vendor <- read.delim(args[2], check.names = FALSE)
out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sample_ids <- c("M1", "M2", "M3", "C1", "C2", "C3")
targets <- paste0("mmu-miR-", c("10b-5p", "224-5p", "5119", "200c-3p"))
stopifnot(!anyDuplicated(counts_table$miRNA_id), !anyDuplicated(vendor$miRNA_id),
          all(vendor$miRNA_id %in% counts_table$miRNA_id))
counts <- as.matrix(counts_table[, sample_ids])
rownames(counts) <- counts_table$miRNA_id
stopifnot(all(counts >= 0), all(counts == floor(counts)), all(targets %in% rownames(counts)))

write_tsv <- function(x, name) {
  write.table(x, file.path(out, name), quote = FALSE, row.names = FALSE, sep = "\t", na = "NA")
}

fit_counts <- function(samples, scenario) {
  condition <- factor(ifelse(startsWith(samples, "M"), "CUMS", "Control"),
                      levels = c("Control", "CUMS"))
  design <- model.matrix(~ condition)
  dge <- DGEList(counts = counts[, samples, drop = FALSE], group = condition)
  keep <- filterByExpr(dge, design = design)
  dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE], method = "TMM")
  dge <- estimateDisp(dge, design, robust = TRUE)
  model <- glmQLFit(dge, design, robust = TRUE)
  tab <- topTags(glmQLFTest(model, coef = "conditionCUMS"), n = Inf, sort.by = "none")$table
  if (scenario == "all_six") {
    write_tsv(cbind(miRNA_id = rownames(tab), tab), "ev_edger_all_tested.tsv")
    write_tsv(cbind(sample_id = rownames(dge$samples), dge$samples), "ev_edger_libraries.tsv")
  }
  list(summary = data.frame(scenario = scenario, n_control = sum(condition == "Control"),
                            n_cums = sum(condition == "CUMS"), tested = nrow(tab),
                            fdr_lt_0_05 = sum(tab$FDR < 0.05), min_fdr = min(tab$FDR)),
       targets = data.frame(scenario = scenario, miRNA_id = targets,
                            tested = targets %in% rownames(tab),
                            log2_fc = tab[targets, "logFC"], p = tab[targets, "PValue"],
                            fdr = tab[targets, "FDR"]))
}

fits <- c(list(fit_counts(sample_ids, "all_six")), lapply(sample_ids, function(sample) {
  fit_counts(setdiff(sample_ids, sample), paste0("without_", sample))
}))
write_tsv(do.call(rbind, lapply(fits, `[[`, "summary")), "ev_edger_scenarios.tsv")
write_tsv(do.call(rbind, lapply(fits, `[[`, "targets")), "ev_edger_candidates.tsv")

vendor_targets <- vendor[match(targets, vendor$miRNA_id), ]
target_counts <- counts[targets, , drop = FALSE]
write_tsv(data.frame(miRNA_id = targets, target_counts,
                     share_of_cums_counts_in_M3 = target_counts[, "M3"] / rowSums(target_counts[, sample_ids[1:3]]),
                     share_of_control_counts_in_C1 = target_counts[, "C1"] / rowSums(target_counts[, sample_ids[4:6]]),
                     vendor_log2_fc = vendor_targets$log2FoldChange,
                     vendor_p = vendor_targets[["p-value"]], vendor_fdr = vendor_targets[["q-value"]]),
          "ev_candidate_raw_counts.tsv")
write_tsv(data.frame(tested = nrow(vendor), fdr_lt_0_05 = sum(vendor[["q-value"]] < 0.05),
                     min_fdr = min(vendor[["q-value"]])), "ev_vendor_summary.tsv")
