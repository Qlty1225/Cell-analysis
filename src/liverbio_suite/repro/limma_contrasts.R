#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(7, 9, 10)) {
  stop(
    paste(
      "usage: limma_contrasts.R <expression.csv|gz> <metadata.csv>",
      "<output.csv> <condition_column> <group1_csv> <group2_csv> <comparison>"
    )
  )
}

suppressPackageStartupMessages({
  library(limma)
})

expression_path <- args[[1]]
metadata_path <- args[[2]]
output_path <- args[[3]]
condition_column <- args[[4]]
group1 <- strsplit(args[[5]], ",", fixed = TRUE)[[1]]
group2 <- strsplit(args[[6]], ",", fixed = TRUE)[[1]]
comparison <- args[[7]]
input_type <- if (length(args) >= 8) args[[8]] else "log_expression"
pair_column <- if (length(args) >= 9) args[[9]] else ""
if (!input_type %in% c("log_expression", "counts", "estimated_counts")) stop("invalid input_type")

read_table <- function(path, metadata = FALSE) {
  con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE)
  # Read IDs as text before assigning row names, including zero-padded patient IDs.
  types <- if (metadata) "character" else c("character", rep("numeric", ncol(
    read.csv(path, nrows = 0, check.names = FALSE)
  ) - 1L))
  data <- read.csv(con, check.names = FALSE, colClasses = types, stringsAsFactors = FALSE)
  key <- trimws(data[[1]])
  if (anyNA(key) || any(!nzchar(key)) || anyDuplicated(toupper(key))) stop("duplicate or missing row ID")
  rownames(data) <- key
  data[, -1L, drop = FALSE]
}

expression <- read_table(expression_path)
metadata <- read_table(metadata_path, metadata = TRUE)
if (anyDuplicated(toupper(colnames(expression))) || anyDuplicated(names(metadata)) ||
    !setequal(colnames(expression), rownames(metadata))) stop("sample identifiers must match exactly")
if (!condition_column %in% colnames(metadata)) {
  stop(sprintf("condition column not found: %s", condition_column))
}
sample_ids <- rownames(metadata)
if (is.null(sample_ids) || !length(sample_ids)) {
  stop("metadata sample IDs are missing")
}
if (anyDuplicated(sample_ids)) stop("duplicate metadata sample IDs")
if (length(intersect(group1, group2))) stop("comparison groups overlap")

labels <- as.character(metadata[[condition_column]])
names(labels) <- rownames(metadata)
wanted <- c(group1, group2)
selected <- names(labels)[labels %in% wanted]
if (anyNA(labels) || any(!nzchar(trimws(labels)))) stop("missing sample labels")
if (length(selected) < 4) {
  stop("fewer than four samples remain after metadata/expression matching")
}

expression <- expression[, selected, drop = FALSE]
group <- factor(ifelse(labels[selected] %in% group1, "reference", "case"),
                levels = c("reference", "case"))
if (any(table(group) < 2)) {
  stop("each comparison group must contain at least two samples")
}
if (nzchar(pair_column)) {
  if (!pair_column %in% names(metadata)) stop("pair column missing")
  ids <- as.character(metadata[selected, pair_column])
  if (anyNA(ids) || any(!nzchar(trimws(ids)))) stop("missing patient IDs")
  patient <- factor(ids)
  if (any(table(patient, group) != 1L)) stop("expected one sample per patient per group")
  design <- model.matrix(~ 0 + group + patient)
  colnames(design) <- make.names(colnames(design), unique = TRUE)
} else {
  design <- model.matrix(~ 0 + group)
}
if (length(args) == 10L) {
  adjusters <- strsplit(args[[10]], ",", fixed = TRUE)[[1]]
  if (!length(adjusters) || anyDuplicated(adjusters) || any(!grepl("^adjust_[0-9]+$", adjusters)) ||
      !all(adjusters %in% names(metadata))) stop("invalid adjustment columns")
  adjustment <- vapply(adjusters, function(nm) {
    as.numeric(metadata[selected, nm])
  }, numeric(length(selected)), USE.NAMES = TRUE)
  if (any(!is.finite(adjustment))) stop("non-finite adjustment column")
  design <- cbind(design, adjustment)
}
if (qr(design)$rank != ncol(design)) stop("design is not full rank")
if (nrow(design) <= ncol(design)) stop("no residual degrees of freedom")
contrast_matrix <- makeContrasts(groupcase - groupreference, levels = design)
expression <- as.matrix(expression)
if (any(!is.finite(expression))) stop("expression contains non-finite values")
if (input_type %in% c("counts", "estimated_counts")) {
  if (input_type == "counts" && any(expression != floor(expression))) stop("integer raw counts required")
  if (any(expression < 0) || any(colSums(expression) <= 0)) stop("invalid counts")
  suppressPackageStartupMessages(library(edgeR))
  counts <- DGEList(counts = expression)
  keep <- filterByExpr(counts, design = design)
  if (sum(keep) < 2) stop("too few expressed genes")
  counts <- calcNormFactors(counts[keep, , keep.lib.sizes = FALSE])
  modeled <- voom(counts, design, plot = FALSE)
  expression <- modeled$E
  # With observation weights and a non-orthogonal design, a contrast applied
  # after lmFit can approximate its standard error. Fit it as a coefficient.
  parameterization <- contrastAsCoef(design, contrast_matrix)
  fit <- eBayes(lmFit(modeled, parameterization$design))
  target <- parameterization$coef
} else {
  fit <- eBayes(contrasts.fit(lmFit(expression, design), contrast_matrix))
  target <- 1L
}
result <- topTable(fit, coef = target, number = Inf, sort.by = "P", adjust.method = "BH", confint = 0.95)
result$gene <- rownames(result)
group1_mean <- rowMeans(expression[, group == "reference", drop = FALSE])
group2_mean <- rowMeans(expression[, group == "case", drop = FALSE])
result$group1_mean <- group1_mean[rownames(result)]
result$group2_mean <- group2_mean[rownames(result)]
result$delta <- result$group2_mean - result$group1_mean
result$comparison <- comparison
result$group1 <- paste(group1, collapse = "+")
result$group2 <- paste(group2, collapse = "+")
result <- result[
  ,
  c(
    "gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B",
    "group1_mean", "group2_mean", "delta", "comparison", "group1", "group2", "CI.L", "CI.R"
  ),
  drop = FALSE
]
result <- result[order(result$P.Value, result$logFC, decreasing = c(FALSE, TRUE)), , drop = FALSE]
dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
write.csv(result, output_path, row.names = FALSE)
write.csv(data.frame(sample_id = selected, group = group, input_type = input_type, design, check.names = FALSE),
          paste0(output_path, ".design.csv"), row.names = FALSE)
