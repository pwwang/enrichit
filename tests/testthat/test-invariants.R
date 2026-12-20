test_that("INV-1 fisher and hypergeometric agree", {
  cases <- list(
    c(k = 2, M = 5, n = 4, N = 20),
    c(k = 0, M = 3, n = 5, N = 15),
    c(k = 3, M = 3, n = 3, N = 10),
    c(k = 5, M = 10, n = 8, N = 50),
    c(k = 1, M = 6, n = 2, N = 12)
  )
  for (cc in cases) {
    f <- ComputePValue(cc[["k"]], cc[["M"]], cc[["n"]], cc[["N"]], "fisher")
    h <- ComputePValue(cc[["k"]], cc[["M"]], cc[["n"]], cc[["N"]], "hypergeometric")
    expect_equal(f, h, tolerance = 1e-12)
  }
})

test_that("INV-2 duplicate userlist genes are deduplicated", {
  db <- list(T1 = c("A", "B", "C"), T2 = c("D", "E"))
  u1 <- c("A", "B", "X")
  u2 <- c("A", "A", "B", "B", "X", "X")
  r1 <- suppressWarnings(EnrichIt(u1, db, return_all = TRUE))
  r2 <- suppressWarnings(EnrichIt(u2, db, return_all = TRUE))
  expect_identical(r1, r2)
  expect_equal(r1$Overlap, c("2/3", "0/2"))
})

test_that("INV-3 post-processing is scoped per database", {
  db1 <- list(
    A = c("g1", "g2"),
    B = c("g1"),
    C = c("g1")
  )
  db2 <- list(
    D = c("g1", "g3"),
    E = c("g2")
  )
  dbs <- list(DB1 = db1, DB2 = db2)
  both <- suppressWarnings(EnrichIt(
    c("g1", "g2"), dbs,
    method = "fisher", use_matched_only = FALSE,
    style = "enrichr", return_all = TRUE, padjust_method = "BH"
  ))
  for (d in c("DB1", "DB2")) {
    sub <- both[both$Database == d, , drop = FALSE]
    expect_true(all(diff(sub$P.value) >= 0))
    expect_equal(sub$Rank, rank(sub$P.value, ties.method = "min"))
  }
  # Ties get the minimum rank: B and C have identical p-values.
  db1_rows <- both[both$Database == "DB1", , drop = FALSE]
  expect_equal(db1_rows$Rank, c(1, 2, 2))

  one <- suppressWarnings(EnrichIt(
    c("g1", "g2"), list(DB1 = db1),
    method = "fisher", use_matched_only = FALSE,
    style = "enrichr", return_all = TRUE, padjust_method = "BH"
  ))
  expect_identical(db1_rows$Adjusted.P.value, one$Adjusted.P.value)
  expect_identical(db1_rows$Rank, one$Rank)
})

test_that("INV-4 ParseGMT keeps first occurrence of duplicate term names", {
  f <- tempfile(fileext = ".gmt")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(
    "T1\td1\tA\tB",
    "T2\td2\tC",
    "T1\td1\tD"
  ), f)
  res <- ParseGMT(f, swap_name_desc_if_needed = FALSE)
  expect_named(res, c("T1", "T2"))
  expect_equal(res$T1, c("A", "B"))
  expect_equal(res$T2, "C")
})

test_that("INV-5 ParseGMT handles a GMT with no gene sets (counterexample: empty GMT errors)", {
  f <- tempfile(fileext = ".gmt")
  on.exit(unlink(f), add = TRUE)
  file.create(f)
  expect_failure(expect_no_error(suppressWarnings(
    ParseGMT(f, swap_name_desc_if_needed = FALSE)
  )))
})

test_that("INV-6 built-in aliases resolve offline to local files", {
  alias_groups <- list(
    c("BioCarta", "BioCarta_2016"),
    c("GO_Biological_Process", "GO_Biological_Process_2025"),
    c("GO_Cellular_Component", "GO_Cellular_Component_2025"),
    c("GO_Molecular_Function", "GO_Molecular_Function_2025"),
    c("KEGG", "KEGG_Human", "KEGG_2021", "KEGG_2021_Human"),
    c("Hallmark", "MSigDB_Hallmark", "MSigDB_Hallmark_2020"),
    c("Reactome", "Reactome_Pathways", "Reactome_Pathways_2024"),
    c(
      "WikiPathways", "WikiPathways_2024",
      "WikiPathways_Human", "WikiPathways_2024_Human"
    )
  )
  for (g in alias_groups) {
    paths <- vapply(g, FetchGMT, character(1))
    expect_true(all(file.exists(paths)))
    expect_false(any(grepl("^https?://", paths)))
    expect_true(all(paths == paths[1]))
  }
})

test_that("INV-7 URL cache path is deterministic and cache hit avoids download", {
  old <- Sys.getenv("R_USER_CACHE_DIR", unset = NA_character_)
  on.exit({
    if (is.na(old)) Sys.unsetenv("R_USER_CACHE_DIR")
    else Sys.setenv(R_USER_CACHE_DIR = old)
  }, add = TRUE)
  cache_root <- tempfile("enrichit-cache-")
  dir.create(cache_root)
  Sys.setenv(R_USER_CACHE_DIR = cache_root)

  url <- "https://example.org/geneSetLibrary?mode=text&libraryName=MyLib"
  cache_dir <- file.path(
    tools::R_user_dir("enrichit", which = "cache"),
    substr(digest::digest(url, algo = "md5"), 1, 8)
  )
  dir.create(cache_dir, recursive = TRUE)
  target <- file.path(cache_dir, "MyLib.gmt")
  writeLines("T\tdesc\tA", target)

  p1 <- NULL
  expect_message(p1 <- FetchGMT(url), "Using cached file")
  expect_identical(p1, target)
  expect_false(grepl("Downloading", paste(capture.output(p2 <- FetchGMT(url)), collapse = " ")))
  expect_identical(p2, target)
})

test_that("INV-8 every supplied GMT path is analysed (counterexample: duplicate basenames)", {
  # Sanity: distinct basenames analyse both databases.
  d1 <- tempfile("db1-")
  d2 <- tempfile("db2-")
  dir.create(d1)
  dir.create(d2)
  on.exit(unlink(c(d1, d2), recursive = TRUE), add = TRUE)
  p_t1 <- file.path(d1, "db_one.gmt")
  p_t2 <- file.path(d2, "db_two.gmt")
  writeLines("T1\tdesc\tA\tB", p_t1)
  writeLines("T2\tdesc\tC", p_t2)
  ok <- suppressWarnings(EnrichIt(
    c("A", "C"), c(p_t1, p_t2),
    method = "hypergeometric", use_matched_only = FALSE,
    style = "enrichr", return_all = TRUE
  ))
  expect_true(all(c("T1", "T2") %in% ok$Term))

  # Counterexample: same basename in two directories collapses dbs names.
  p_dup1 <- file.path(d1, "sets.gmt")
  p_dup2 <- file.path(d2, "sets.gmt")
  writeLines("T1\tdesc\tA\tB", p_dup1)
  writeLines("T2\tdesc\tC", p_dup2)
  bad <- suppressWarnings(EnrichIt(
    c("A", "C"), c(p_dup1, p_dup2),
    method = "hypergeometric", use_matched_only = FALSE,
    style = "enrichr", return_all = TRUE
  ))
  expect_failure(expect_true(all(c("T1", "T2") %in% bad$Term)))
})
