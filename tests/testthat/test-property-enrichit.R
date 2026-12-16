test_that("ParseGMT round-trips local GMT gene sets losslessly", {
  set.seed(20261216)
  for (i in seq_len(20L)) {
    spec <- prop_gen_gmt_db(
      n_sets = sample(2:6, 1L),
      n_genes = sample(2:8, 1L)
    )
    path <- prop_write_gmt(spec)
    parsed <- ParseGMT(path, swap_name_desc_if_needed = FALSE)
    expect_equal(names(parsed), spec$names)
    expect_equal(unname(parsed), spec$genes)
    expect_true(all(vapply(parsed, function(g) all(nzchar(g)), logical(1))))
  }
})

test_that("ParseGMT drops empty gene sets and keeps first duplicate name", {
  set.seed(20261216)
  for (i in seq_len(20L)) {
    spec <- prop_gen_gmt_db(
      n_sets = sample(3:7, 1L),
      n_genes = sample(2:6, 1L),
      dup_names = TRUE
    )
    # Force random empty gene sets and duplicate some names deliberately.
    dup_idx <- sample(seq_along(spec$names), 1L)
    dup_idx2 <- sample(setdiff(seq_along(spec$names), dup_idx), 1L)
    spec$names[dup_idx2] <- spec$names[dup_idx]
    empty_idx <- sample(seq_along(spec$names), 1L)
    spec$genes[[empty_idx]] <- character(0)
    path <- prop_write_gmt(spec)
    parsed <- ParseGMT(path, swap_name_desc_if_needed = FALSE)
    expected_names <- unique(spec$names[-empty_idx])
    expect_equal(names(parsed), expected_names)
    if (!(spec$names[empty_idx] %in% spec$names[-empty_idx])) {
      expect_false(spec$names[empty_idx] %in% names(parsed))
    }
    expect_identical(anyDuplicated(names(parsed)), 0L)
    # First occurrence wins for duplicated names.
    for (nm in expected_names) {
      first <- which(spec$names == nm & seq_along(spec$names) != empty_idx)[1]
      expect_equal(parsed[[nm]], spec$genes[[first]])
    }
  }
})

test_that("ParseGMT swap option is deterministic and disabled by FALSE", {
  set.seed(20261216)
  for (i in seq_len(20L)) {
    n_sets <- sample(2:5, 1L)
    short_descs <- replicate(n_sets, prop_rand_id(3L))
    long_names <- replicate(n_sets, paste0("LONG_", prop_rand_id(8L)))
    genes <- lapply(seq_len(n_sets), function(j) paste0("G", seq_len(4L)))
    spec <- list(names = long_names, descs = short_descs, genes = genes)
    path <- prop_write_gmt(spec)
    no_swap <- ParseGMT(path, swap_name_desc_if_needed = FALSE)
    expect_equal(names(no_swap), long_names)
    swapped <- withCallingHandlers(
      ParseGMT(path, swap_name_desc_if_needed = TRUE),
      warning = function(w) invokeRestart("muffleWarning")
    )
    expect_equal(names(swapped), short_descs)
    expect_equal(unname(swapped), genes)
  }
})

test_that("EnrichIt style aliases are case-insensitive and equivalent", {
  set.seed(20261216)
  for (i in seq_len(10L)) {
    case <- prop_gen_enrich_case(n_sets = sample(2:5, 1L), n_genes = 6L)
    dbs <- list(DB = case$db)
    enr_lower <- EnrichIt(case$userlist, dbs, style = "enrichr", return_all = TRUE)
    enr_cap <- EnrichIt(case$userlist, dbs, style = "Enrichr", return_all = TRUE)
    expect_equal(enr_lower, enr_cap)
    cp_lower <- EnrichIt(case$userlist, dbs, style = "clusterProfiler", return_all = TRUE)
    cp_cap <- EnrichIt(case$userlist, dbs, style = "ClusterProfiler", return_all = TRUE)
    expect_equal(cp_lower, cp_cap)
  }
})

test_that("EnrichIt return_all is a superset and results are sorted by p-value", {
  set.seed(20261216)
  for (i in seq_len(15L)) {
    case <- prop_gen_enrich_case(n_sets = sample(3:6, 1L), n_genes = 6L)
    dbs <- list(DB = case$db)
    all_enr <- EnrichIt(case$userlist, dbs, style = "enrichr", return_all = TRUE)
    filt_enr <- EnrichIt(case$userlist, dbs, style = "enrichr", return_all = FALSE)
    expect_true(nrow(all_enr) >= nrow(filt_enr))
    expect_true(all(filt_enr$Term %in% all_enr$Term))
    expect_false(is.unsorted(all_enr$P.value))
    expect_false(is.unsorted(filt_enr$P.value))
    all_cp <- EnrichIt(case$userlist, dbs, style = "clusterProfiler", return_all = TRUE)
    filt_cp <- EnrichIt(case$userlist, dbs, style = "clusterProfiler", return_all = FALSE)
    expect_true(nrow(all_cp) >= nrow(filt_cp))
    expect_true(all(filt_cp$Description %in% all_cp$Description))
    expect_false(is.unsorted(all_cp$pvalue))
    expect_false(is.unsorted(filt_cp$pvalue))
  }
})
