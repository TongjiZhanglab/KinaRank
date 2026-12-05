# Parameterized deployment of source_code/prepare_upload_phos_preprocess.R.
# Each reference file is a batch; all reference samples form ONE filter cohort.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Expected background directory, upload CSV and output directory")
suppressPackageStartupMessages({ library(DreamAI); library(sva) })
if (getRversion() != "4.5.3") stop("Preprocessing requires the isolated R 4.5.3 environment")
required <- c(DreamAI = "0.1.0", sva = "3.58.0", impute = "1.84.0")
for (name in names(required)) {
  if (as.character(packageVersion(name)) != required[[name]]) stop(paste("Unexpected version of", name))
}
bg_paths <- sort(list.files(args[[1]], pattern = "\\.csv$", full.names = TRUE))
if (!length(bg_paths)) stop("No background datasets")
out_dir <- args[[3]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
read_site_matrix <- function(path) {
  data <- as.matrix(read.csv(path, check.names = FALSE, row.names = 1))
  storage.mode(data) <- "double"
  rownames(data) <- gsub(":", "_", rownames(data), fixed = TRUE)
  if (anyDuplicated(rownames(data)) || anyDuplicated(colnames(data))) stop("Duplicate site or sample IDs")
  data
}
background <- lapply(bg_paths, read_site_matrix)
upload <- read_site_matrix(args[[2]])
labels <- tools::file_path_sans_ext(basename(bg_paths))
if (any(labels == "New upload")) stop("Reserved batch name")
# Keep upload IDs intact. Qualify colliding reference IDs by dataset so distinct
# patients/batches are never overwritten during the union merge.
all_ids <- c(unlist(lapply(background, colnames)), colnames(upload))
collisions <- unique(all_ids[duplicated(all_ids)])
for (i in seq_along(background)) {
  names <- colnames(background[[i]])
  colnames(background[[i]]) <- ifelse(names %in% collisions, paste0(labels[[i]], "::", names), names)
}
matrices <- c(background, list(upload))
sample_ids <- unlist(lapply(matrices, colnames), use.names = FALSE)
if (anyDuplicated(sample_ids)) stop("Sample IDs collide after qualification")
sites <- Reduce(union, lapply(matrices, rownames))
merged <- matrix(NA_real_, length(sites), length(sample_ids), dimnames = list(sites, sample_ids))
for (data in matrices) merged[rownames(data), colnames(data)] <- data
batch <- c(rep(labels, times = vapply(background, ncol, integer(1))), rep("New upload", ncol(upload)))
bg_cols <- batch != "New upload"
upload_cols <- !bg_cols
bg_rate <- rowMeans(!is.na(merged[, bg_cols, drop = FALSE]))
upload_rate <- rowMeans(!is.na(merged[, upload_cols, drop = FALSE]))
finite_sites <- rowSums(is.infinite(merged)) == 0
cat("NONFINITE_SITE_FILTER excluded=", sum(!finite_sites), "\n")
filtered <- merged[finite_sites & bg_rate >= 0.3 & upload_rate >= 0.3, , drop = FALSE]
cat("FILTER background=", sum(bg_cols), " upload=", sum(upload_cols), " retained=", nrow(filtered), "/", nrow(merged), "\n")
if (!nrow(filtered) || any(colSums(!is.na(filtered)) == 0)) stop("No usable sites or an entirely missing sample after filtering")
write.csv(filtered, file.path(out_dir, "phos_filtered_raw.csv"))
write.table(data.frame(sample = sample_ids, batch = batch), file.path(out_dir, "sample_batch.csv"), sep = ",", row.names = FALSE, quote = TRUE)
imputed <- DreamAI(filtered, k = 10, maxiter_MF = 10, ntree = 100, maxnodes = NULL,
                   maxiter_ADMIN = 30, tol = 10^(-2), gamma_ADMIN = NA, gamma = 50,
                   CV = FALSE, fillmethod = "row_mean", maxiter_RegImpute = 10,
                   conv_nrmse = 1e-06, iter_SpectroFM = 40, method = c("KNN"), out = c("Ensemble"))$Ensemble
if (any(!is.finite(imputed))) stop("KNN left non-finite values")
write.csv(imputed, file.path(out_dir, "phos_imputed_knn.csv"))
cat("KNN_COMPLETE missing=", sum(is.na(imputed)), "\n")
adjusted <- ComBat(imputed, batch, mod = NULL, par.prior = TRUE, prior.plots = FALSE,
                   mean.only = FALSE, ref.batch = NULL)
if (any(!is.finite(adjusted))) stop("ComBat produced non-finite values")
write.csv(adjusted, file.path(out_dir, "phos_combat.csv"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "R-session-info.txt"))
cat("COMBAT_COMPLETE missing=", sum(is.na(adjusted)), "\n")
