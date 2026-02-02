pkgs <- c("readr","dplyr","stringr","tibble","pheatmap")
missing_pkgs <- pkgs[!(pkgs %in% installed.packages()[,"Package"])]
if(length(missing_pkgs)) {
  message("Installing missing packages: ", paste(missing_pkgs, collapse=", "))
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
}
lapply(pkgs, require, character.only = TRUE)

library(readr); library(dplyr); library(stringr); library(tibble); library(pheatmap)

# ---------------------------- USER CONFIG ------------------------------------
sig_dir <- "/input_file_path"
sig_files <- file.path(sig_dir, paste0("NMF", 1:5, "_signature.tsv"))
berzin_expr_file <- file.path(sig_dir, "EGAD50000000196_data_copy.csv")

n_perm <- 2000                 # increase for final
min_genes_for_distance <- 5    # minimum overlap required
template_direction <- "down"   # signatures are down-markers
outdir <- sig_dir
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
# -----------------------------------------------------------------------------


# ---------------------------- Load signatures --------------------------------
signature_list <- list()
for(i in seq_along(sig_files)) {
  f <- sig_files[i]
  if(!file.exists(f)) stop("Signature file not found: ", f)
  df <- read.table(f, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  gene_col <- colnames(df)[1]
  genes <- unique(trimws(na.omit(as.character(df[[gene_col]]))))
  genes <- genes[genes != ""]
  signature_list[[paste0("NMF", i)]] <- genes
  message("Loaded ", length(genes), " genes for ", paste0("NMF", i))
}

# ---------------------------- Load TPM matrix (ROBUST) ------------------------
if(!file.exists(berzin_expr_file)) stop("Expression file not found: ", berzin_expr_file)
message("Reading TPM CSV (robust): ", berzin_expr_file)

hdr <- readLines(berzin_expr_file, n = 20)
hdr_trim <- trimws(hdr)

is_real_header <- function(x) {
  grepl("^Gene\\s*,", x) && (str_count(x, ",") >= 2)
}

idx <- which(vapply(hdr_trim, is_real_header, logical(1)))
if(length(idx) == 0) stop("Could not find a valid header line starting with 'Gene,' in the first 20 lines.")
skip_n <- idx[1] - 1
if(skip_n > 0) message("Detected extra non-header lines; skipping first ", skip_n, " line(s).")

df_expr <- readr::read_csv(
  berzin_expr_file,
  skip = skip_n,
  col_types = cols(.default = col_double(), Gene = col_character()),
  progress = FALSE,
  show_col_types = FALSE
)

if(!("Gene" %in% colnames(df_expr))) stop("No 'Gene' column found after reading. Columns: ", paste(colnames(df_expr), collapse=", "))

df_expr$Gene <- trimws(df_expr$Gene)
df_expr <- df_expr[!is.na(df_expr$Gene) & df_expr$Gene != "", , drop = FALSE]

expr_mat <- as.matrix(df_expr[, setdiff(colnames(df_expr), "Gene"), drop = FALSE])
mode(expr_mat) <- "numeric"
rownames(expr_mat) <- df_expr$Gene

if(anyDuplicated(rownames(expr_mat)) > 0) {
  message("Duplicate genes detected; collapsing duplicates by mean.")
  g <- rownames(expr_mat)
  expr_mat <- rowsum(expr_mat, group = g, reorder = FALSE) / as.vector(table(g))
}

message("Expression matrix loaded: ", nrow(expr_mat), " genes x ", ncol(expr_mat), " samples")

# TPM transform
expr_trans <- log2(expr_mat + 1)
expr_z <- t(scale(t(expr_trans)))  # z-score per gene across samples
rownames(expr_z) <- rownames(expr_trans)

# ---------------------------- Build templates --------------------------------
# Template is a named vector over the signature genes present in data.
# For down-markers: all -1 values. (Constant is OK for cosine distance.)
templates <- list()
overlap_summary <- data.frame(Cluster = character(), SigGenes = integer(), Overlap = integer(), stringsAsFactors = FALSE)

for(nm in names(signature_list)) {
  common_genes <- intersect(signature_list[[nm]], rownames(expr_z))
  overlap_summary <- rbind(overlap_summary,
                           data.frame(Cluster = nm, SigGenes = length(signature_list[[nm]]),
                                      Overlap = length(common_genes), stringsAsFactors = FALSE))
  if(length(common_genes) == 0) stop("No overlap between signature ", nm, " and expression matrix genes.")
  val <- if(template_direction == "down") -1 else +1
  templates[[nm]] <- setNames(rep(val, length(common_genes)), common_genes)
}
message("\nSignature overlap summary:")
print(overlap_summary)

# ---------------------------- Cosine distance --------------------------------
cosine_distance <- function(x, y) {
  # x and y are numeric vectors of same length
  denom <- sqrt(sum(x*x)) * sqrt(sum(y*y))
  if(is.na(denom) || denom == 0) return(NA_real_)
  cos_sim <- sum(x*y) / denom
  1 - cos_sim
}

ntp_distance <- function(sample_vec, template_vec) {
  common <- intersect(names(sample_vec), names(template_vec))
  if(length(common) < min_genes_for_distance) return(NA_real_)
  cosine_distance(sample_vec[common], template_vec[common])
}

ntp_permute_pvals <- function(sample_vec, templates, n_perm = 1000) {
  observed <- sapply(templates, function(tmpl) ntp_distance(sample_vec, tmpl))

  # if everything is NA, return NA pvals
  if(all(is.na(observed))) {
    return(list(observed = observed, pvals = rep(NA_real_, length(observed))))
  }

  union_genes <- unique(unlist(lapply(templates, names)))
  common_genes <- intersect(names(sample_vec), union_genes)
  if(length(common_genes) < min_genes_for_distance) {
    return(list(observed = observed, pvals = rep(NA_real_, length(observed))))
  }

  perm_mat <- matrix(NA_real_, nrow = n_perm, ncol = length(templates))
  colnames(perm_mat) <- names(templates)

  samp_vals <- sample_vec[common_genes]
  for(i in seq_len(n_perm)) {
    perm_vals <- sample(samp_vals, length(samp_vals), replace = FALSE)
    names(perm_vals) <- common_genes
    perm_mat[i, ] <- sapply(templates, function(tmpl) ntp_distance(perm_vals, tmpl))
  }

  pvals <- sapply(names(observed), function(j) {
    obs <- observed[j]
    if(is.na(obs)) return(NA_real_)
    sum(perm_mat[, j] <= obs, na.rm = TRUE) / n_perm  # lower distance is better
  })

  list(observed = observed, pvals = pvals)
}

# ---------------------------- Run classification -----------------------------
samples <- colnames(expr_z)
results_list <- vector("list", length(samples))

message("\nRunning NTP classification for ", length(samples), " samples (", n_perm, " permutations each) ...")

for(i in seq_along(samples)) {
  samp <- samples[i]
  samp_vec <- expr_z[, samp]
  names(samp_vec) <- rownames(expr_z)

  perm_res <- ntp_permute_pvals(samp_vec, templates, n_perm = n_perm)
  distances <- perm_res$observed
  pvals <- perm_res$pvals

  # If all distances are NA, mark unclassified
  if(all(is.na(distances))) {
    results_list[[i]] <- data.frame(
      Sample = samp, Predicted = NA_character_,
      Best_Distance = NA_real_, Best_Pvalue = NA_real_, Best_FDR = NA_real_,
      Is_Significant = FALSE, stringsAsFactors = FALSE
    )
    next
  }

  best_idx <- which.min(distances)  # works if at least one non-NA
  predicted <- names(distances)[best_idx]

  fdr <- p.adjust(pvals, method = "BH")
  is_signif <- !is.na(fdr[best_idx]) && (fdr[best_idx] < 0.05)

  results_list[[i]] <- data.frame(
    Sample = samp,
    Predicted = predicted,
    Best_Distance = distances[best_idx],
    Best_Pvalue = pvals[best_idx],
    Best_FDR = fdr[best_idx],
    Is_Significant = is_signif,
    stringsAsFactors = FALSE
  )
}

results_df <- bind_rows(results_list)

# Add per-cluster distance/pval columns
for(nm in names(templates)) {
  results_df[[paste0(nm, "_Distance")]] <- NA_real_
  results_df[[paste0(nm, "_Pvalue")]] <- NA_real_
}

for(i in seq_along(samples)) {
  samp <- samples[i]
  samp_vec <- expr_z[, samp]
  names(samp_vec) <- rownames(expr_z)
  perm_res <- ntp_permute_pvals(samp_vec, templates, n_perm = n_perm)
  for(nm in names(templates)) {
    results_df[i, paste0(nm, "_Distance")] <- perm_res$observed[nm]
    results_df[i, paste0(nm, "_Pvalue")] <- perm_res$pvals[nm]
  }
}

# Save results
write.table(results_df, file = file.path(outdir, "NTP_classification_results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

write.table(results_df %>% filter(Is_Significant),
            file = file.path(outdir, "NTP_high_confidence.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

write.table(results_df %>% filter(!Is_Significant),
            file = file.path(outdir, "NTP_unclassified_or_ambiguous.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

message("\nSaved outputs to: ", outdir)

# Optional: heatmap of distances (clusters x samples)
# -------------------- Safe heatmap creation (robust to existing rownames) ----
dist_df <- results_df %>%
  select(Sample, ends_with("_Distance")) %>%
  as.data.frame(stringsAsFactors = FALSE)

# remove any existing rownames to prevent tibble error
rownames(dist_df) <- NULL

# ensure Sample column exists and is unique
if(!"Sample" %in% colnames(dist_df)) stop("No 'Sample' column found in results_df for heatmap.")
if(anyDuplicated(dist_df$Sample)) {
  warning("Duplicate sample names detected in results_df$Sample — making them unique for plotting.")
  dist_df$Sample <- make.unique(as.character(dist_df$Sample))
}

# move Sample into rownames and make numeric matrix
rownames(dist_df) <- dist_df$Sample
dist_df$Sample <- NULL
dist_mat <- as.matrix(dist_df)

# tidy colnames for readability
colnames(dist_mat) <- gsub("_Distance$", "", colnames(dist_mat))

# plot heatmap (transpose if you prefer clusters on rows)
pdf(file.path(outdir, "NTP_distance_heatmap.pdf"), width = 10, height = 6)
pheatmap(t(dist_mat), cluster_rows = FALSE, cluster_cols = TRUE,
         main = "NTP cosine distance (lower = better)", show_colnames = FALSE)
dev.off()
message("Saved probability heatmap: NTP_distance_heatmap.pdf")
