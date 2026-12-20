# Perform enrichment analysis

Perform enrichment analysis

## Usage

``` r
EnrichIt(
  userlist,
  dbs,
  method = ifelse(tolower(style[1]) == "enrichr", "fisher", "hypergeometric"),
  use_matched_only = ifelse(tolower(style[1]) == "enrichr", FALSE, TRUE),
  padjust_method = c("BH", "bonferroni", "holm", "hochberg", "hommel", "BY", "fdr"),
  background = NULL,
  style = c("enrichr", "Enrichr", "clusterProfiler", "ClusterProfiler",
    "clusterprofiler"),
  return_all = FALSE
)
```

## Arguments

- userlist:

  Character vector of gene identifiers to test. Use the same identifier
  system as in `dbs` (for example, the packaged human GO/KEGG gene sets
  use human upper-case gene symbols). It must be non-empty to produce
  results. An empty vector, or one whose identifiers do not match any
  gene-set identifier, does not error: it warns
  (`[EnrichIt] User list is empty.` or
  `[EnrichIt] User list contains no genes that are in the gene sets.`)
  and returns an empty result. See the Value and Matching sections.

- dbs:

  Gene sets or database names/GMT paths. Accepted forms:

  - A named list of databases, where each database is a named list of
    term-to-genes character vectors, e.g.
    `list(DB1 = list(TermA = c("G1", "G2"), TermB = c("G2", "G3")))`.

  - A list whose elements are all character vectors, such as one named
    collection `list(YAP_CCN_panel = c("YAP1", "YAP2", "YAP3"))`. Such a
    list is wrapped automatically as one database, with one term per
    vector; the terms keep the vector names and the database name is
    derived from the expression passed as `dbs`.

  - A character vector of database names accepted by
    [`FetchGMT()`](https://pwwang.github.io/enrichit/reference/FetchGMT.md)
    (built-in or Enrichr library names), URLs, or local GMT paths. Named
    elements use their names as database names; for unnamed elements the
    names are derived from
    [`basename()`](https://rdrr.io/r/base/basename.html) with a trailing
    `.gz` and the file extension removed.

- method:

  Method for computing p-value, either "fisher" or "hypergeometric" When
  `style` is "enrichr", the method defaults to "fisher". When `style` is
  "clusterProfiler", the method defaults to "hypergeometric".

- use_matched_only:

  Logical, whether to use only matched genes against the gene sets. This
  will affect the number of genes in the user list when computing the
  p-value. By default, when `style` is "enrichr", this is set to FALSE.
  When `style` is "clusterProfiler", this is set to TRUE.

- padjust_method:

  Method for adjusting p-values, either "BH", "bonferroni", "holm",
  "hochberg", "hommel", "BY", "fdr"

- background:

  Vector of all genes in the universe or a number of genes in the
  universe. If NULL, the number of genes in the gene set will be used.
  For "enrichr", the default is 20,000. For "clusterProfiler", the
  default is the number of unique genes in the gene set. Note that for
  "enrichr", if a vector is given, the length of it will be used, no
  checking will be done to see if userlist and genes from dbs are in the
  vector.

- style:

  Style of the output, either "enrichr" or "clusterProfiler"

- return_all:

  Logical, whether to return all results (all gene sets in dbs) or only
  those with at least one gene in the user list.

## Value

A data frame with the results. When the user list is empty or shares no
gene with a database, a zero-row data frame with the same columns is
returned for that database, with a warning. When every database is empty
the overall result has zero rows; callers should check
`nrow(result) == 0`. When `style` is "enrichr", the columns are:

- Database: Name of the database

- Term: Name of the term

- Overlap: Number of genes in the user list and the gene set

- P.value: p-value from the enrichment test

- Adjusted.P.value: Adjusted p-value from the enrichment test

- Odds.Ratio: Odds ratio from the enrichment test

- Combined.Score: Combined score from the enrichment test

- Genes: Genes in the user list that are also in the gene set

- Rank: Rank of the term based on the combined score

When `style` is "clusterProfiler", the columns are:

- ID: Name of the term

- Description: Description of the term

- GeneRatio: Ratio of genes in the user list and the gene set

- BgRatio: Ratio of genes in the gene set and the universe

- Count: Number of genes in the user list that are also in the gene set

- pvalue: p-value from the enrichment test

- p.adjust: Adjusted p-value from the enrichment test

- qvalue: Q-value from the enrichment test

- geneID: Genes in the user list that are also in the gene set

- Database: Name of the database

## Matching

Gene identifiers are matched literally, so matching is case- and
species-sensitive. For example, mouse symbols such as `Prg4` do not
match the packaged human GO/KEGG libraries, which use human upper-case
symbols (`PRG4`). `style = "clusterProfiler"` defaults
`use_matched_only = TRUE`, so only matched genes count and a user list
with no shared identifiers yields zero rows (with a warning).
