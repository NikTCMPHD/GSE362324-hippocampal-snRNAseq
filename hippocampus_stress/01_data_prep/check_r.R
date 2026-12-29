# Check this project's R dependencies and run small software-only smoke tests.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
args <- commandArgs(trailingOnly = TRUE)
prefix <- "--file="
script <- sub(prefix, "", grep(paste0("^", prefix), commandArgs(FALSE), value = TRUE))
here <- dirname(script)
local_library <- file.path(here, "r-library")
data_dir <- file.path(here, "data")
cran <- "https://cloud.r-project.org"
packages <- c("Matrix", "hdf5r", "edgeR", "scTenifoldKnk")

if ("--install" %in% args) {
  options(timeout = max(150, getOption("timeout")))
  dir.create(local_library, showWarnings = FALSE)
}
if (dir.exists(local_library)) {
  .libPaths(c(local_library, .libPaths()))
}

available <- function(package) suppressWarnings(requireNamespace(package, quietly = TRUE))

if ("--install" %in% args) {
  install_action <- function(action) {
    tryCatch(action(), error = function(error) message(conditionMessage(error)))
  }
  cran_packages <- c("Matrix", "hdf5r", "scTenifoldKnk")
  missing_cran <- cran_packages[!vapply(cran_packages, available, logical(1))]
  if (length(missing_cran)) {
    install_action(function() install.packages(missing_cran, lib = local_library,
                                              repos = cran, type = "binary"))
  }
  if (!available("edgeR")) {
    install_action(function() {
      bioc <- "https://bioconductor.org/packages/3.22/bioc"
      install.packages("edgeR", lib = local_library, repos = c(bioc, cran), type = "binary")
    })
  }
}

tests <- list(
  Matrix = function() {
    small <- Matrix::sparseMatrix(i = c(1L, 3L, 2L), j = c(1L, 1L, 2L),
                                  x = c(2, 5, 4), dims = c(3L, 2L))
    stopifnot(identical(as.numeric(Matrix::colSums(small)), c(7, 4)))
  },
  hdf5r = function() {
    handle <- hdf5r::H5File$new(file.path(data_dir, "counts.h5"), mode = "r")
    on.exit(handle$close_all())
    shape <- as.integer(handle[["matrix/shape"]][])
    metadata <- read.delim(gzfile(file.path(data_dir, "nuclei.tsv.gz")),
                           stringsAsFactors = FALSE)
    by_sample <- split(seq_len(nrow(metadata)), metadata$sample_id)
    columns <- sort(as.integer(unlist(lapply(by_sample, function(rows) rows[c(1L, length(rows))]))))
    pointers <- as.integer(handle[["matrix/indptr"]][])
    entries <- lapply(columns, function(j) seq.int(pointers[j] + 1L, pointers[j+1L]))
    indices <- lapply(entries, function(j) as.integer(handle[["matrix/indices"]][j]) + 1L)
    values <- lapply(entries, function(j) as.numeric(handle[["matrix/data"]][j]))
    small <- Matrix::sparseMatrix(i = unlist(indices), p = c(0L, cumsum(lengths(entries))),
                                  x = unlist(values), dims = c(shape[1], length(columns)))
    stopifnot(identical(shape, c(32285L, 50127L)),
              identical(as.character(handle[["matrix/barcodes"]][columns]), metadata$barcode[columns]),
              all(Matrix::colSums(small) == metadata$umi_count_original[columns]),
              all(Matrix::colSums(small != 0) == metadata$detected_features_original[columns]))
  },
  edgeR = function() {
    set.seed(11202)
    counts <- matrix(rnbinom(75L * 6L, mu = 35, size = 10), nrow = 75L,
                     dimnames = list(paste0("g", seq_len(75L)), paste0("s", seq_len(6L))))
    condition <- factor(rep(c("C", "M"), each = 3))
    batch <- factor(rep(c(1, 2, 2), times = 2))
    design <- model.matrix(~ batch + condition)
    object <- edgeR::DGEList(counts)
    keep <- edgeR::filterByExpr(object, design = design)
    object <- edgeR::calcNormFactors(object[keep, , keep.lib.sizes = FALSE])
    fit <- edgeR::glmQLFit(edgeR::estimateDisp(object, design), design)
    test <- edgeR::glmQLFTest(fit, coef = "conditionM")
    stopifnot(all(is.finite(test$table$PValue)), nrow(test$table) >= 10L)
  },
  scTenifoldKnk = function() {
    set.seed(11202)
    rates <- outer(seq(0.8, 1.4, length.out = 60L), rgamma(120L, shape = 6, rate = 0.6))
    counts <- matrix(rpois(length(rates), rates), nrow = 60L,
                     dimnames = list(paste0("g", seq_len(60L)), paste0("c", seq_len(120L))))
    result <- scTenifoldKnk::scTenifoldKnk(counts, gKO = "g1", qc = FALSE,
                                           nc_nNet = 4, nc_nCells = 60, td_K = 2)
    stopifnot(nrow(result$diffRegulation) > 0L,
              all(is.finite(result$diffRegulation$distance)))
  }
)

rows <- lapply(packages, function(package) {
  version <- NA_character_
  status <- "not_installed"
  detail <- ""
  if (length(find.package(package, quiet = TRUE))) {
    status <- tryCatch({
      version <- as.character(getNamespaceVersion(loadNamespace(package)))
      tests[[package]]()
      "passed"
    }, error = function(error) {
      detail <<- gsub("[\r\n\t]+", " ", conditionMessage(error))
      "failed"
    })
  }
  message(package, ": ", status)
  data.frame(package = package, version = version, smoke_test = status, detail = detail)
})
summary <- do.call(rbind, rows)
summary$r_version <- as.character(getRversion())
write.table(summary, file.path(data_dir, "r_environment.tsv"), sep = "\t", na = "",
            row.names = FALSE, quote = FALSE)
if (any(summary$smoke_test != "passed")) quit(status = 1L)
