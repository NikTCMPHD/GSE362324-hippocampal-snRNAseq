if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
project <- "hippocampus_stress"
base <- file.path(project, "13_external_stressor_comparison")
reference <- file.path(base, "reference")
output <- file.path(base, "data")
local_library <- normalizePath(file.path(project, "01_data_prep", "r-library"), mustWork = TRUE)
.libPaths(c(if (.Platform$OS.type == "windows") shortPathName(local_library) else local_library,
              .libPaths()))

save_table <- function(x, file) {
  write.table(x, file.path(output, file), sep = "\t", quote = FALSE, row.names = FALSE)
}

locked <- read.delim(file.path(project, "07_protein_folding_scope", "data",
                              "protein_folding_cross_lineage_genes.tsv"))
sets <- list(fixed_155 = locked$feature_id,
             shared_15 = with(locked, feature_id[n_leading_edge == 4 & n_stable_positive == 4]))
stopifnot(identical(unname(lengths(sets)), c(155L, 15L)))
db <- org.Mm.eg.db::org.Mm.eg.db
pairs <- suppressMessages(AnnotationDbi::select(db, locked$feature_id, "ENTREZID", "ENSEMBL"))
pairs <- unique(pairs[!is.na(pairs$ENTREZID), ])
unique_per_gene <- with(pairs, !duplicated(ENSEMBL) & !duplicated(ENSEMBL, fromLast = TRUE) &
                        !duplicated(ENTREZID) & !duplicated(ENTREZID, fromLast = TRUE))
id_by_feature <- setNames(pairs$ENTREZID[unique_per_gene], pairs$ENSEMBL[unique_per_gene])

read_calcium <- function() {
  soft <- readLines(gzfile(file.path(reference, "GSE242678_family.soft.gz")))
  labels <- sub("^!Sample_title = glial cells, ", "", grep("^!Sample_title", soft, value = TRUE))
  gsm <- sub("^\\^SAMPLE = ", "", grep("^\\^SAMPLE", soft, value = TRUE))
  group <- sub(", rep[1-4]$", "", labels)
  index <- as.integer(sub(".*rep", "", labels))
  column <- paste(gsub("-", "_", group), index, sep = "_")
  group[group == "Calcium-free"] <- "Calcium_free"
  stopifnot(length(gsm) == 12L, length(unique(gsm)) == 12L, all(table(group, index) == 1L))
  counts <- read.delim(gzfile(file.path(reference, "GSE242678_Raw_count_table.csv.gz")),
                       colClasses = c(GeneID = "character"), check.names = FALSE, quote = "")
  valid <- grepl("^[0-9]+$", counts$GeneID) &
    !duplicated(counts$GeneID) & !duplicated(counts$GeneID, fromLast = TRUE)
  x <- as.matrix(counts[valid, column, drop = FALSE])
  rownames(x) <- counts$GeneID[valid]
  stopifnot(!anyDuplicated(rownames(x)), all(is.finite(x)), all(x >= 0))
  group <- factor(group)
  dge <- edgeR::DGEList(x, group = group)
  keep <- edgeR::filterByExpr(dge, group = group)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  norm <- function(method) edgeR::cpm(edgeR::normLibSizes(dge, method = method),
                                     log = TRUE, prior.count = 2)
  list(expr = norm("TMM"), alt = norm("upperquartile"),
       metadata = data.frame(sample = gsm, group, preparation = NA_character_, source = column),
       comparisons = list(thapsigargin = c("Thapsigargin", "control"),
                          calcium_free = c("Calcium_free", "control"),
                          thapsigargin_minus_calcium_free = c("Thapsigargin", "Calcium_free")))
}

read_tnf <- function() {
  lines <- readLines(gzfile(file.path(reference, "GSE73022_series_matrix.txt.gz")))
  values <- function(prefix) {
    fields <- strsplit(lines[startsWith(lines, paste0(prefix, "\t"))], "\t", fixed = TRUE)[[1L]]
    gsub('"', "", fields[-1L], fixed = TRUE)
  }
  gsm <- values("!Sample_geo_accession")
  titles <- values("!Sample_title")
  source <- values("!Sample_description")
  group <- factor(ifelse(grepl(", TNF,", titles, fixed = TRUE), "TNF", "control"))
  prep <- factor(sub("-[45]$", "", source))
  stopifnot(length(gsm) == 6L, length(unique(gsm)) == 6L, all(table(group, prep) == 1L),
            all(grepl("^CB[0-9]+-[45]$", source)),
            all(grepl('RMA', values("!Sample_data_processing"), fixed = TRUE)))
  begin <- match("!series_matrix_table_begin", lines)
  end <- match("!series_matrix_table_end", lines)
  raw <- as.matrix(read.delim(text = lines[(begin + 1L):(end - 1L)], row.names = 1L))
  stopifnot(identical(colnames(raw), gsm), all(is.finite(raw)))
  map <- unique(read.delim(file.path(reference, "mogene_probe_gene.tsv"), colClasses = "character"))
  map <- map[grepl("^[0-9]+$", map$entrez), ]
  map <- map[!duplicated(map$probe) & !duplicated(map$probe, fromLast = TRUE), ]
  map <- map[map$probe %in% rownames(raw), ]
  probe_by_gene <- split(match(map$probe, rownames(raw)), map$entrez)
  x <- t(vapply(probe_by_gene, function(probes) {
    apply(raw[probes, , drop = FALSE], 2L, median)
  }, numeric(length(gsm))))
  stopifnot(nrow(x) > 10000L)
  save_table(map, "tnf_unique_probe_mapping.tsv")
  list(expr = x, alt = x,
       metadata = data.frame(sample = gsm, group, preparation = prep, source),
       comparisons = list(tnf = c("TNF", "control")))
}

design_for <- function(meta, use_block) {
  design <- if (use_block) model.matrix(~ 0 + group + preparation, meta) else model.matrix(~ 0 + group, meta)
  colnames(design) <- sub("^group", "", colnames(design))
  design
}

results <- list()
gene_rows <- list()
coverage <- list()
scores <- list()
check_symbols <- c("Nfkbia", "Tnfaip3", "Cxcl10", "Ccl2", "Cd44", "Gfap",
                   "Trib3", "Ddit3", "Asns", "Ppp1r15a", "Herpud1")
check_map <- suppressMessages(AnnotationDbi::select(db, check_symbols, "ENTREZID", "SYMBOL"))
check_map <- check_map[!is.na(check_map$ENTREZID) & !duplicated(check_map$ENTREZID), ]

for (study in c("GSE242678", "GSE73022")) {
  message("Analyzing ", study)
  data <- if (study == "GSE242678") read_calcium() else read_tnf()
  meta <- data$metadata
  use_block <- study == "GSE73022"
  design <- design_for(meta, use_block)
  contrasts <- vapply(data$comparisons, function(groups) {
    as.numeric(colnames(design) == groups[1]) - as.numeric(colnames(design) == groups[2])
  }, numeric(ncol(design)))
  gene_fit <- limma::contrasts.fit(limma::lmFit(data$expr, design), contrasts)
  gene_effects <- gene_fit$coefficients
  covered <- names(id_by_feature)[id_by_feature %in% rownames(data$expr)]
  coverage[[study]] <- data.frame(study, feature_id = locked$feature_id,
                                   symbol = locked$gene_symbol,
                                   entrez = unname(id_by_feature[locked$feature_id]),
                                   available = locked$feature_id %in% covered)
  genes_to_export <- unique(c(unname(id_by_feature[covered]), check_map$ENTREZID))
  genes_to_export <- intersect(genes_to_export, rownames(gene_effects))
  logged_symbols <- setNames(locked$gene_symbol, locked$feature_id)
  mapped_symbols <- setNames(unname(logged_symbols[names(id_by_feature)]), unname(id_by_feature))
  exported_symbols <- ifelse(genes_to_export %in% names(mapped_symbols), mapped_symbols[genes_to_export],
                             check_map$SYMBOL[match(genes_to_export, check_map$ENTREZID)])
  gene_rows[[study]] <- data.frame(study, entrez = genes_to_export, symbol = exported_symbols,
                                   feature_id = names(id_by_feature)[match(genes_to_export, id_by_feature)],
                                   gene_effects[genes_to_export, , drop = FALSE], row.names = NULL)
  for (set_name in names(sets)) {
    genes <- intersect(sets[[set_name]], covered)
    ids <- unname(id_by_feature[genes])
    stopifnot(length(ids) >= max(10L, ceiling(.7 * length(sets[[set_name]]))))
    score <- colMeans(data$expr[ids, , drop = FALSE])
    alternate <- colMeans(data$alt[ids, , drop = FALSE])
    scores[[length(scores) + 1L]] <- data.frame(study, set = set_name, meta,
                                               mean_log2_expression = score,
                                               sensitivity_expression = alternate)
    for (name in names(data$comparisons)) {
      group_names <- data$comparisons[[name]]
      score_test <- function(value, blocked) {
        a <- meta$group == group_names[1]
        b <- meta$group == group_names[2]
        if (blocked) {
          value_a <- value[a][order(meta$preparation[a])]
          value_b <- value[b][order(meta$preparation[b])]
          t.test(value_a, value_b, paired = TRUE)
        } else {
          t.test(value[a], value[b])
        }
      }
      test <- score_test(score, use_block)
      sensitivity <- score_test(alternate, FALSE)
      effect <- function(value) mean(value[meta$group == group_names[1]]) -
        mean(value[meta$group == group_names[2]])
      camera <- limma::camera(data$expr, list(module = match(ids, rownames(data$expr))), design,
                              contrast = contrasts[, name], inter.gene.cor = NA_real_)
      effects <- gene_effects[ids, name]
      stopifnot(isTRUE(all.equal(effect(score), mean(effects))))
      results[[length(results) + 1L]] <- data.frame(
        study, set = set_name, comparison = name, screened_genes = length(sets[[set_name]]),
        covered = length(ids), n_test = sum(meta$group == group_names[1]),
        n_reference = sum(meta$group == group_names[2]), paired = use_block,
        effect_log2 = effect(score), low_95 = test$conf.int[1], high_95 = test$conf.int[2],
        p = test$p.value, up = sum(effects > 0), down = sum(effects < 0),
        camera_direction = camera$Direction, camera_p = camera$PValue,
        sensitivity_type = if (use_block) "unpaired" else "upperquartile",
        sensitivity_effect = effect(alternate), sensitivity_p = sensitivity$p.value
      )
    }
  }
}
summary <- do.call(rbind, results)
summary$holm_p <- p.adjust(summary$p, "holm")
summary$camera_holm_p <- p.adjust(summary$camera_p, "holm")
summary$sensitivity_holm_p <- p.adjust(summary$sensitivity_p, "holm")
save_table(summary, "module_effects.tsv")
save_table(do.call(rbind, scores), "module_scores.tsv")
save_table(do.call(rbind, coverage), "module_gene_coverage.tsv")
for (study in names(gene_rows)) save_table(gene_rows[[study]], paste0(study, "_gene_effects.tsv"))
