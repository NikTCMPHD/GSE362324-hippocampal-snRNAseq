# Select the discovery module before using external expression data.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
directory <- dirname(script)
output <- file.path(directory, "data")
rank_file <- file.path(output, "astrocyte_rankings.tsv.gz")
feature_file <- file.path(directory, "..", "03_pseudobulk", "data", "pseudobulk_counts.tsv.gz")

rankings <- read.delim(gzfile(rank_file), check.names = FALSE)
features <- read.delim(gzfile(feature_file), check.names = FALSE)[c("feature_id", "gene_symbol")]
stopifnot(!anyDuplicated(features$feature_id), all(is.finite(rankings$signed_ql)),
          !anyDuplicated(rankings[c("fit_id", "feature_id")]))
symbols <- features$gene_symbol
unique_symbol <- symbols != "" & !duplicated(symbols) & !duplicated(symbols, fromLast = TRUE)
symbols_to_id <- setNames(features$feature_id[unique_symbol], symbols[unique_symbol])

org <- org.Mm.eg.db::org.Mm.eg.db
annotated <- intersect(names(symbols_to_id), AnnotationDbi::keys(org, keytype = "SYMBOL"))
mouse_go <- AnnotationDbi::select(org, annotated, c("GOALL", "ONTOLOGYALL"), keytype = "SYMBOL")
bp <- mouse_go[which(mouse_go$ONTOLOGYALL == "BP"), c("SYMBOL", "GOALL")]
pathways <- lapply(split(unname(symbols_to_id[bp$SYMBOL]), bp$GOALL), unique)
priority <- "GO:0071384"
stopifnot(priority %in% names(pathways))
fits <- c("main", paste0("without_", c("M1", "M2", "M3", "C1", "C2", "C3")))
stopifnot(setequal(fits, rankings$fit_id))

run_fgsea <- function(fit_id, seed) {
  values <- rankings[rankings$fit_id == fit_id, ]
  values <- values[order(-values$signed_ql, values$feature_id), ]
  stats <- setNames(values$signed_ql, values$feature_id)
  set.seed(seed)
  fgsea::fgseaMultilevel(pathways, stats, minSize = 10L, maxSize = 500L, eps = 1e-10,
                       nproc = 1L)
}
gsea <- setNames(Map(run_fgsea, fits, 441004L + seq_along(fits)), fits)
main <- as.data.frame(gsea$main)
main$priority <- main$pathway == priority
main$term <- unname(AnnotationDbi::Term(GO.db::GOTERM[main$pathway]))

loo_nes <- do.call(cbind, lapply(gsea[-1], function(table) table$NES[match(main$pathway, table$pathway)]))
colnames(loo_nes) <- paste0("NES_", names(gsea)[-1])
main$loo_tested <- rowSums(is.finite(loo_nes))
main$loo_same_direction <- rowSums(sign(loo_nes) == sign(main$NES), na.rm = TRUE)

main_ranks <- rankings[rankings$fit_id == "main", ]
loo_sign <- do.call(cbind, lapply(fits[-1], function(fit_id) {
  tab <- rankings[rankings$fit_id == fit_id, ]
  sign(tab$logFC[match(main_ranks$feature_id, tab$feature_id)])
}))
main_ranks$stable <- rowSums(loo_sign == sign(main_ranks$logFC), na.rm = TRUE)
candidate_ids <- c("ENSMUSG00000024222", "ENSMUSG00000066687")
stable_ids <- main_ranks$feature_id[main_ranks$stable >= 5L & main_ranks$logFC != 0 &
                                  !main_ranks$feature_id %in% candidate_ids]
qualifying_members <- lapply(main$leadingEdge, intersect, y = stable_ids)
main$stable_core_size <- lengths(qualifying_members)
main$qualified <- is.finite(main$padj) & main$padj <= 0.10 & main$loo_same_direction >= 5L &
                  main$stable_core_size >= 10L
priority_order <- order(!main$priority, main$padj, -abs(main$NES), main$pathway)
chosen <- priority_order[main$qualified[priority_order]][1L]

write_tsv <- function(table, filename) {
  file <- file.path(output, filename)
  if (endsWith(file, ".gz")) {
    file <- gzfile(file, "wt")
    on.exit(close(file))
  }
  write.table(table, file, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
full <- do.call(rbind, Map(function(table, fit_id) {
  table <- as.data.frame(table)
  table$leadingEdge <- vapply(table$leadingEdge, paste, "", collapse = ",")
  data.frame(fit_id = fit_id, table)
}, gsea, names(gsea)))
members <- if (is.na(chosen)) character() else qualifying_members[[chosen]]
selected <- main_ranks[match(members, main_ranks$feature_id), ]
locked <- data.frame(feature_id = selected$feature_id,
                     gene_symbol = features$gene_symbol[match(selected$feature_id, features$feature_id)],
                     direction = sign(selected$logFC), weight = sign(selected$logFC),
                     discovery_log2fc = selected$logFC, discovery_loo_same_direction = selected$stable)
locked <- locked[order(locked$feature_id), ]
locked_path <- file.path(output, "locked_module.tsv")
record_path <- file.path(output, "module_lock.tsv")
already_locked <- file.exists(locked_path) && file.exists(record_path)
if (already_locked) {
  previous <- read.delim(locked_path)
  prior_record <- read.delim(record_path)
  previous_go <- as.character(prior_record$value[prior_record$field == "go_id"])
  if (!identical(previous$feature_id, locked$feature_id) || !all(previous$weight == locked$weight) ||
      !identical(previous_go, main$pathway[chosen])) {
    stop("The analysis changes the module that was locked for external validation.")
  }
}
write_tsv(full, "gsea_full.tsv.gz")
write_tsv(cbind(main[setdiff(names(main), "leadingEdge")], loo_nes)[priority_order, ], "gsea_selection.tsv")
record <- data.frame(field = c("status", "module", "go_id", "module_genes", "collection", "annotation_go_date",
                               "ranking_md5", "fgsea_version", "tested_sets_main", "qualified_sets",
                               "scoring", "external_min_coverage", "external_min_genes", "lock_utc"),
                     value = c(if (is.na(chosen)) "no_qualifying_module" else "locked", main$term[chosen],
                               main$pathway[chosen], nrow(locked),
                               paste("Mouse GO BP incl. ancestors from org.Mm.eg.db", getNamespaceVersion("org.Mm.eg.db")),
                               AnnotationDbi::metadata(org)$value[AnnotationDbi::metadata(org)$name == "GOSOURCEDATE"],
                               tools::md5sum(rank_file), as.character(getNamespaceVersion("fgsea")),
                               nrow(main), sum(main$qualified), "mean of signed within-stratum gene z scores",
                               0.70, 10L, format(Sys.time(), tz = "UTC", usetz = TRUE)))
if (!already_locked) {
  write_tsv(locked, "locked_module.tsv")
  write_tsv(record, "module_lock.tsv")
}
print(main[unique(c(priority_order[1L], chosen)),
           c("pathway", "term", "NES", "padj", "loo_same_direction", "stable_core_size", "qualified")])
