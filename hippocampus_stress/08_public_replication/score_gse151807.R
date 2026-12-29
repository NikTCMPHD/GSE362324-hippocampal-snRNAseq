# Score two frozen gene sets in the six independent hippocampal samples.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
project <- "hippocampus_stress"
base <- file.path(project, "08_public_replication")
ref <- file.path(base, "reference")
out <- file.path(base, "data")
local_lib <- normalizePath(file.path(project, "01_data_prep", "r-library"), mustWork = TRUE)
.libPaths(c(if (.Platform$OS.type == "windows") shortPathName(local_lib) else local_lib, .libPaths()))
read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
write_tsv <- function(x, file) write.table(x, file.path(out, file), sep = "\t", quote = FALSE, row.names = FALSE)

fixed <- read_tsv(file.path(project, "07_protein_folding_scope", "data", "protein_folding_cross_lineage_genes.tsv"))
core <- with(fixed, n_stable_positive == 4L & n_leading_edge == 4L)
stopifnot(nrow(fixed) == 155L, sum(core) == 15L, !anyDuplicated(fixed$feature_id))

ids <- paste0("GSM", c(4591197:4591199, 4591194:4591196))
meta <- data.frame(sample_id = ids, condition = factor(rep(c("Control", "CMS"), each = 3L), levels = c("Control", "CMS")))
matrix_lines <- readLines(gzfile(file.path(ref, "GSE151807_series_matrix.txt.gz")), warn = FALSE)
start <- which(matrix_lines == "!series_matrix_table_begin")
end <- which(matrix_lines == "!series_matrix_table_end")
stopifnot(length(start) == 1L, length(end) == 1L, end > start)
parse_metadata <- function(tag) {
  row <- matrix_lines[startsWith(matrix_lines, paste0(tag, "\t"))]
  stopifnot(length(row) == 1L)
  gsub('^"|"$', '', strsplit(row, "\t", fixed = TRUE)[[1L]][-1L])
}
accessions <- parse_metadata("!Sample_geo_accession")
titles <- parse_metadata("!Sample_title")[match(ids, accessions)]
stopifnot(length(accessions) == 24L, !anyNA(titles), all(grepl("hippocampus", titles, ignore.case = TRUE)),
          all(grepl("control mouse", titles[1:3], ignore.case = TRUE)),
          all(grepl("stress treated mouse", titles[4:6], ignore.case = TRUE)))
x <- read.delim(text = matrix_lines[(start + 1L):(end - 1L)], check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(x) == 45101L, "ID_REF" %in% names(x), all(ids %in% names(x)), !anyDuplicated(x$ID_REF))
expr <- as.matrix(x[ids])
rownames(expr) <- x$ID_REF
stopifnot(is.numeric(expr), all(is.finite(expr)))

org <- org.Mm.eg.db::org.Mm.eg.db
entrez <- suppressMessages(AnnotationDbi::mapIds(org, fixed$feature_id, "ENTREZID", "ENSEMBL", multiVals = "asNA"))
if (file.exists(file.path(ref, "mouse4302.sqlite"))) {
  chip <- DBI::dbConnect(RSQLite::SQLite(), file.path(ref, "mouse4302.sqlite"), flags = RSQLite::SQLITE_RO)
  links <- DBI::dbGetQuery(chip, "SELECT probe_id, gene_id FROM probes WHERE is_multiple=0 AND gene_id IS NOT NULL")
  DBI::dbDisconnect(chip)
  stopifnot(!anyDuplicated(links$probe_id))
  mapped <- setNames(links$gene_id, links$probe_id)
  annotation <- "mouse4302.db_3.13.0"
} else {
  a <- readLines(gzfile(file.path(ref, "GPL1261.annot.gz")), warn = FALSE)
  header <- grep("^ID\t", a)
  end_a <- which(a == "!platform_table_end")
  stopifnot(length(header) == 1L)
  last <- if (length(end_a)) end_a - 1L else length(a)
  platform <- read.delim(text = a[header:last], check.names = FALSE, stringsAsFactors = FALSE, quote = "")
  stopifnot(all(c("ID", "Gene ID") %in% names(platform)), !anyDuplicated(platform$ID))
  keep <- grepl("^[0-9]+$", platform[["Gene ID"]])
  mapped <- setNames(as.character(platform[["Gene ID"]][keep]), platform$ID[keep])
  annotation <- "GEO_GPL1261"
}
probe_lists <- lapply(entrez, function(g) intersect(names(mapped)[!is.na(mapped) & mapped == g], rownames(expr)))
assay <- t(vapply(probe_lists, function(idx) {
  if (!length(idx)) return(rep(NA_real_, nrow(meta)))
  apply(expr[idx, , drop = FALSE], 2L, median)
}, numeric(nrow(meta))))
eligible <- apply(assay, 1L, function(z) all(is.finite(z)) && sd(z) > 0)

fit <- function(label, member) {
  keep <- member & eligible
  stopifnot(sum(keep) >= ceiling(0.70 * sum(member)))
  y <- assay[keep, , drop = FALSE]
  score <- rowMeans(scale(t(y)))
  d <- data.frame(meta, score)
  model <- lm(score ~ condition, data = d)
  term <- "conditionCMS"
  effect <- unname(coef(model)[term])
  ci <- confint(model, term)
  omitted <- vapply(seq_len(nrow(d)), function(i) {
    z <- rowMeans(scale(t(y[, -i, drop = FALSE])))
    if (!all(is.finite(z))) return(NA_real_)
    as.numeric(coef(lm(z ~ condition, data = d[-i, ]))[term])
  }, numeric(1L))
  permutations <- combn(seq_along(score), 3L, FUN = function(i) mean(score[i]) - mean(score[-i]))
  list(effect = data.frame(set = label, probes = annotation, genes = sum(member), used = sum(keep),
                           beta = effect, ci_low = ci[1L], ci_high = ci[2L], p = summary(model)$coef[term, 4L],
                           exact_two_sided_p = mean(abs(permutations) >= abs(effect) - 1e-12),
                           loo_same_direction = sum(sign(omitted) == sign(effect), na.rm = TRUE),
                           loo_estimable = sum(is.finite(omitted))),
       scores = data.frame(set = label, d, omitted_beta = omitted))
}

full <- fit("fixed_155", rep(TRUE, nrow(fixed)))
shared <- fit("shared_15", core)
effects <- rbind(full$effect, shared$effect)
effects$holm_p_two_sets <- p.adjust(effects$p, "holm")
dir.create(out, showWarnings = FALSE)
write_tsv(effects, "gse151807_effects.tsv")
write_tsv(rbind(full$scores, shared$scores), "gse151807_scores.tsv")
write_tsv(data.frame(fixed[c("feature_id", "gene_symbol")], core, entrez, used = eligible,
                     probes = vapply(probe_lists, paste, "", collapse = ",")), "gse151807_coverage.tsv")
print(effects, row.names = FALSE)
