# Quantify sensitivity to the captured cell composition with paired mouse-level scores.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
project <- "hippocampus_stress"
output <- file.path(project, "17_composition_sensitivity", "data")
lib <- normalizePath(file.path(project, "01_data_prep", "r-library"), mustWork = TRUE)
.libPaths(c(if (.Platform$OS.type == "windows") shortPathName(lib) else lib, .libPaths()))
read_tsv <- function(file) read.delim(file, check.names = FALSE, stringsAsFactors = FALSE)
write_tsv <- function(x, name) write.table(x, file.path(output, paste0(name, ".tsv")), sep = "\t",
                                            quote = FALSE, row.names = FALSE)

meta <- read_tsv(file.path(output, "partition_libraries.tsv"))
tab <- read_tsv(gzfile(file.path(output, "partition_counts.tsv.gz")))
member <- read_tsv(file.path(project, "15_manuscript", "gene_sets.tsv"))
sets <- list(shared_15 = which(member$shared_15), fixed_155 = which(member$fixed_155))
stopifnot(identical(unname(lengths(sets)), c(15L, 155L)), !anyDuplicated(member$ensembl_id))
counts <- as.matrix(tab[meta$library])
stopifnot(identical(colnames(counts), meta$library), all(colSums(counts) == meta$umi),
          !anyDuplicated(tab$feature_id))
rows <- match(member$ensembl_id, tab$feature_id)
stopifnot(!anyNA(rows))

mice <- unique(meta[c("sample", "condition", "batch")])
mice$condition <- factor(mice$condition, levels = c("Control", "CUMS"))
mice$batch <- factor(mice$batch)
design <- model.matrix(~ batch + condition, mice)
stopifnot(nrow(mice) == 6L, all(table(mice$condition) == 3L), qr(design)$rank == 3L)

multipliers <- function(raw, method) {
  y <- edgeR::DGEList(raw)
  keep <- edgeR::filterByExpr(y, design = design)
  edgeR::normLibSizes(y[keep, , keep.lib.sizes = TRUE], method = method)$samples$norm.factors
}

fit_score <- function(score) {
  d <- data.frame(mice, score = as.numeric(score))
  fit <- lm(score ~ batch + condition, d)
  term <- "conditionCUMS"
  estimate <- unname(coef(fit)[term])
  interval <- unname(confint(fit, term))
  loo <- sapply(seq_len(nrow(d)), function(i) unname(coef(lm(score ~ batch + condition, d[-i, ]))[term]))
  data.frame(effect = estimate, low95 = interval[1L], high95 = interval[2L],
             loo_same_sign = sum(sign(loo) == sign(estimate)), loo_min = min(loo), loo_max = max(loo))
}

mixtures <- function(resolution) {
  m <- meta[meta$resolution == resolution, ]
  strata <- unique(m$stratum)
  columns <- vapply(mice$sample, function(s) {
    i <- which(meta$resolution == resolution & meta$sample == s)
    i[match(strata, meta$stratum[i])]
  }, integer(length(strata)))
  stopifnot(!anyNA(columns), all(meta$nuclei[columns] > 0))
  reshape <- function(x) matrix(x[columns], nrow = length(strata),
                                 dimnames = list(strata, mice$sample))
  nuclei <- reshape(meta$nuclei)
  umi <- reshape(meta$umi)
  proportions <- sweep(nuclei, 2L, colSums(nuclei), "/")
  umi_shares <- sweep(umi, 2L, colSums(umi), "/")
  # Equal weighting of mice prevents deeply sequenced animals from defining the common mix.
  common_nuclei <- rowMeans(proportions)
  common_umi <- rowMeans(umi_shares)
  control_nuclei <- rowMeans(proportions[, mice$condition == "Control", drop = FALSE])
  raw <- vapply(seq_len(nrow(mice)), function(i) rowSums(counts[, columns[, i], drop = FALSE]),
                numeric(nrow(counts)))
  observed <- sweep(raw[rows, , drop = FALSE], 2L, colSums(raw), "/")
  simulate <- function(mode, w) vapply(seq_len(nrow(mice)), function(i) {
    block <- counts[rows, columns[, i], drop = FALSE]
    if (mode == "nuclei") {
      mass <- w / nuclei[, i]
      return(drop(block %*% mass) / sum(umi[, i] * mass))
    }
    drop(block %*% (w / umi[, i]))
  }, numeric(length(rows)))
  reconstructed <- vapply(seq_len(nrow(mice)), function(i) {
    by_nucleus <- sweep(counts[rows, columns[, i], drop = FALSE], 2L, nuclei[, i], "/")
    drop(by_nucleus %*% proportions[, i]) / sum(umi[, i] / nuclei[, i] * proportions[, i])
  }, numeric(length(rows)))
  stopifnot(isTRUE(all.equal(observed, reconstructed, check.attributes = FALSE, tolerance = 1e-12)))
  enough_support <- all(nuclei >= 50)
  contrast <- list(observed = observed)
  if (enough_support) {
    contrast <- c(contrast, list(fixed_nuclei = simulate("nuclei", common_nuclei),
                                 fixed_nuclei_control = simulate("nuclei", control_nuclei),
                                 fixed_umi = simulate("umi", common_umi)))
  } else {
    message(resolution, ": fixed weights omitted because one stratum has fewer than 50 nuclei in a mouse.")
  }
  composition <- data.frame(resolution, stratum = rep(strata, nrow(mice)), sample = as.vector(col(nuclei)),
                            observed_nuclear_share = c(proportions), observed_umi_share = c(umi_shares),
                            same_nuclear_share = rep(common_nuclei, nrow(mice)),
                            control_mean_nuclear_share = rep(control_nuclei, nrow(mice)),
                            same_umi_share = rep(common_umi, nrow(mice)),
                            reweighting_run = enough_support)
  composition$sample <- mice$sample[composition$sample]
  list(raw = raw, mixes = contrast, composition = composition)
}

scored <- function(raw, mixes, resolution) {
  records <- list()
  for (norm in c("TMM", "upperquartile")) {
    nf <- multipliers(raw, norm)
    for (scenario in names(mixes)) {
      expression <- log2(sweep(mixes[[scenario]] * 1e6, 2L, nf, "/") + 0.5)
      for (set in names(sets)) {
        records[[length(records) + 1L]] <- data.frame(resolution, scenario, norm, set,
                                                     mice, score = colMeans(expression[sets[[set]], , drop = FALSE]))
      }
    }
  }
  do.call(rbind, records)
}

data <- lapply(unique(meta$resolution), mixtures)
names(data) <- unique(meta$resolution)
scores <- lapply(names(data), function(r) scored(data[[r]]$raw, data[[r]]$mixes, r))
neuron <- meta[meta$stratum %in% c("CA1_ProS", "CA3", "DG"), ]
for (label in unique(neuron$stratum)) {
  n <- neuron[neuron$stratum == label, ][match(mice$sample, neuron$sample[neuron$stratum == label]), ]
  stopifnot(all(n$nuclei >= 50), identical(n$sample, mice$sample))
  raw <- counts[, n$library, drop = FALSE]
  scores[[length(scores) + 1L]] <- scored(raw, list(observed = sweep(raw[rows, , drop = FALSE], 2L, colSums(raw), "/")),
                                        label)
}
scores <- do.call(rbind, scores)
grouped <- split(scores, list(scores$resolution, scores$scenario, scores$norm, scores$set), drop = TRUE)
effects <- do.call(rbind, lapply(grouped, function(s) {
  stopifnot(identical(s$sample, mice$sample))
  data.frame(s[1L, c("resolution", "scenario", "norm", "set")], fit_score(s$score))
}))

paired <- lapply(grouped, function(s) {
  if (s$scenario[1L] == "observed") return(NULL)
  original <- scores[scores$resolution == s$resolution[1L] & scores$norm == s$norm[1L] &
                     scores$set == s$set[1L] & scores$scenario == "observed", ]
  stopifnot(identical(s$sample, original$sample))
  data.frame(s[1L, c("resolution", "scenario", "norm", "set")], fit_score(s$score - original$score))
})
write_tsv(scores, "scores")
write_tsv(effects, "effects")
write_tsv(do.call(rbind, paired), "fixed_minus_observed")
write_tsv(do.call(rbind, lapply(data, "[[", "composition")), "weights")
print(effects[effects$norm == "TMM", 1:8], row.names = FALSE)
