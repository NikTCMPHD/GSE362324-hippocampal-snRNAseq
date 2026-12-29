if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
root <- "hippocampus_stress"
lib <- normalizePath(file.path(root, "01_data_prep/r-library"), mustWork = TRUE)
.libPaths(c(if (.Platform$OS.type == "windows") shortPathName(lib) else lib, .libPaths()))
genes <- read.delim(file.path(root, "07_protein_folding_scope/data/protein_folding_cross_lineage_genes.tsv"))
db <- org.Mm.eg.db::org.Mm.eg.db
mapping <- suppressMessages(AnnotationDbi::select(db, keys = genes$feature_id,
                                               keytype = "ENSEMBL", columns = "UNIPROT"))
mapping <- unique(mapping[!is.na(mapping$UNIPROT), ])
other <- suppressMessages(AnnotationDbi::select(db, keys = unique(mapping$UNIPROT),
                                              keytype = "UNIPROT", columns = "ENSEMBL"))
ambiguous <- names(which(table(other$UNIPROT[!is.na(other$ENSEMBL)]) > 1L))
mapping <- mapping[!mapping$UNIPROT %in% ambiguous, ]
mapping$gene_symbol <- genes$gene_symbol[match(mapping$ENSEMBL, genes$feature_id)]
stopifnot(!anyDuplicated(mapping$UNIPROT), !anyNA(mapping$gene_symbol))
write.table(mapping, file.path(root, "10_external_proteomics/data/fixed_sets_uniprot.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
