dbs <- list(
    PathwayA = c("G1", "G2", "G3"),
    PathwayB = c("G4", "G5", "G6")
)

cp_cols <- c(
    "ID", "Description", "GeneRatio", "BgRatio", "pvalue",
    "p.adjust", "qvalue", "geneID", "Count", "Database"
)
enrichr_cols <- c(
    "Term", "Overlap", "P.value", "Adjusted.P.value", "Odds.Ratio",
    "Combined.Score", "Genes", "Rank", "Database"
)

test_that("no overlap returns empty data.frame in clusterProfiler style", {
    expect_warning(res <- EnrichIt(c("X1", "X2"), dbs, style = "clusterProfiler"))
    expect_s3_class(res, "data.frame")
    expect_equal(nrow(res), 0)
    expect_identical(names(res), cp_cols)
})

test_that("no overlap returns empty data.frame in enrichr style", {
    expect_warning(res <- EnrichIt(c("X1", "X2"), dbs, style = "enrichr"))
    expect_s3_class(res, "data.frame")
    expect_equal(nrow(res), 0)
    expect_identical(names(res), enrichr_cols)
})

test_that("empty userlist returns empty data.frame with a warning", {
    expect_warning(res <- EnrichIt(character(), dbs, style = "clusterProfiler"))
    expect_s3_class(res, "data.frame")
    expect_equal(nrow(res), 0)
    expect_identical(names(res), cp_cols)
})

test_that("partial overlap returns rows with expected columns", {
    res <- suppressWarnings(EnrichIt(c("G1", "X1"), dbs, style = "clusterProfiler"))
    expect_s3_class(res, "data.frame")
    expect_gt(nrow(res), 0)
    expect_identical(names(res), cp_cols)
})

test_that("normal overlap returns rows with Count >= 1", {
    res <- EnrichIt(c("G1", "G2"), dbs, style = "clusterProfiler")
    expect_s3_class(res, "data.frame")
    expect_gt(nrow(res), 0)
    expect_true(all(res$Count >= 1))
})
