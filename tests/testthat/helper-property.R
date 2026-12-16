# Deterministic base-R generators shared by the property tests.
# Pure function definitions only; no side effects and no library() calls.

prop_rand_id <- function(len = 3L) {
  paste0(sample(LETTERS, len, replace = TRUE), collapse = "")
}

# Generate a random GMT specification: list of named character vectors.
# Descriptions are always longer than set names and non-ID-like, so ParseGMT's
# optional name/description swap is never triggered.
prop_gen_gmt_db <- function(n_sets = 1L, n_genes = 5L, dup_names = FALSE) {
  names <- replicate(n_sets, prop_rand_id(4L))
  if (!dup_names) names <- make.unique(names, sep = "_")
  descs <- sprintf("description_%s_padded_for_stability", prop_rand_id(8L))
  genes <- lapply(seq_len(n_sets), function(i) {
    sprintf("G%s_%02d", prop_rand_id(3L), seq_len(n_genes))
  })
  list(names = names, descs = descs, genes = genes)
}

# Write a GMT specification to a temp file and return its path.
prop_write_gmt <- function(spec) {
  lines <- vapply(seq_along(spec$names), function(i) {
    paste(c(spec$names[i], spec$descs[i], spec$genes[[i]]), collapse = "\t")
  }, character(1))
  path <- tempfile(fileext = ".gmt")
  writeLines(lines, path)
  path
}

# Generate a random enrichment input where userlist genes are a subset of the
# database genes, avoiding unmatched-gene warnings.
prop_gen_enrich_case <- function(n_sets = 4L, n_genes = 10L) {
  spec <- prop_gen_gmt_db(n_sets, n_genes)
  db <- spec$genes
  names(db) <- spec$names
  all_genes <- unique(unlist(db))
  userlist <- sample(all_genes, size = max(1L, sample(seq_len(length(all_genes)), 1L)))
  list(userlist = userlist, db = db)
}
