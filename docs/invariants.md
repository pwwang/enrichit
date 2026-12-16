# Implicit invariants — `enrichit`

Scope: core R machinery in `R/enrichit.R` (statistics, user-list handling, per-database result assembly) and `R/gmt.R` (GMT fetching/caching and parsing). Subtle because defaults differ by output style, adjustment and ranking are applied inside a per-database loop, and database names double as lookup keys in `dbs[[db_name]]`.

Status legend: **proven** = step-by-step argument from cited lines (plus tests where noted); **argued-only** = argued from cited lines and/or a bounded search, not a proof; **counterexample found** = minimized failing case saved as an `expect_failure` test in `tests/testthat/test-invariants.R`; **unverified** = not established.

| ID | Invariant | Location | Status | Opt-relevant | Evidence |
|---|---|---|---|---|---|
| INV-1 | `ComputePValue` "fisher" and "hypergeometric" return the same one-sided upper-tail p-value for any valid nonnegative 2x2 counts. | `R/enrichit.R:32-40` | proven | Yes | Argument: `ComputePValue` builds the 2x2 table `k, M-k; n-k, N-M-n+k` and calls `fisher.test(..., alternative="greater")` (lines 35-36), whose null distribution is Fisher's noncentral hypergeometric conditional on margins; `phyper(k-1, M, N-M, n, lower.tail=FALSE)` (line 38) is exactly the same hypergeometric upper tail `P(X >= k)`. Both branches match to floating-point tolerance on probes (max abs diff 1.7e-18); Passing test `INV-1 fisher and hypergeometric agree`. |
| INV-2 | `EnrichIt` / `CheckUserList` count the user list by its unique genes: duplicate entries in `userlist` do not change `n`, `k`, p-values, or the unmatched-gene warning. | `R/enrichit.R:13-19,55-82` | proven | Yes | Argument: `CheckUserList` replaces the list with `unique(userlist)` at line 60 before returning it (line 81), and intersects with genes only after that (line 76); `BuildNumbers` then uses `length(intersect(userlist, geneset))` and `length(userlist)` (lines 14,16), both invariant under duplicate input; unmatched detection uses the deduplicated list (line 61); Passing test `INV-2 duplicate userlist genes are deduplicated`. |
| INV-3 | `EnrichIt` computes per-database `Adjusted.P.value`/`p.adjust`, `qvalue` and `Rank` (rank of `P.value`, ties "min") inside each database, so a database's post-processing is independent of sibling databases and its rows are sorted by nondecreasing `P.value`. | `R/enrichit.R:171-247` | proven | Yes | Argument: the outer `lapply(names(dbs), ...)` opens a fresh `results` block per database (lines 171-245); `p.adjust` and `rank` are applied to that block's `res` (enrichr lines 224-225, clusterProfiler lines 235-236), ordering is applied to the same block (lines 226-230, 237-241), and blocks are only concatenated afterwards by `do.call(rbind, results)` (line 247); Passing test `INV-3 post-processing is scoped per database`. |
| INV-4 | `ParseGMT` returns a named list with unique names; when a term name repeats, the first occurrence wins and later duplicates are dropped. | `R/gmt.R:167-201` | proven | No | Argument: lines are parsed in file order by `lapply` (lines 167-170) and only length-empty sets are filtered (line 172), preserving order; line 197 computes `!duplicated(vapply(libraries, \`[[\`, character(1), "name"))` and filters `libraries` (line 198), keeping the first match for each name in order; names are then assigned from the same name field (line 200); Passing test `INV-4 ParseGMT keeps first occurrence of duplicate term names`. |
| INV-5 | `ParseGMT` filters out gene sets with no gene fields and therefore returns an empty named list when no gene set remains. | `R/gmt.R:172-180` | counterexample found | No | Counterexample: an empty GMT file (or one containing only lines with fewer than three tab fields) leaves `libraries` empty after the filter at line 172; `vapply` at line 178 returns `integer(0)` and line 180 evaluates `libraries[[1]]$desc`, throwing "subscript out of bounds" because no `length(libraries) > 0` guard precedes it; Failing test `INV-5 ParseGMT handles a GMT with no gene sets (counterexample: empty GMT errors)`. |
| INV-6 | Every built-in library alias documented in `FetchGMT` resolves offline to an existing local GMT file under the package's `extdata` directory, without network access. | `R/gmt.R:64-86,128-135` | proven | Yes | Argument: lines 65-80 match each alias group against literal strings and assign `system.file("extdata", ...)` paths before any URL/Enrichr branch; line 86 `grepl("^https?://", gmtpath)` is false for those local paths, and line 130 returns the path after `file.exists` confirms it; all 20 aliases were probed to return existing files; Passing test `INV-6 built-in aliases resolve offline to local files`. |
| INV-7 | `FetchGMT` caches URL/library downloads under a path determined solely by the URL (`md5(url)` first 8 chars plus `libraryName.gmt`), and a nonempty existing cache file is returned without downloading. | `R/gmt.R:86-105` | proven | Yes | Argument: `cache_dir` is `tools::R_user_dir("enrichit","cache")` joined with `substr(digest(gmtpath, algo="md5"),1,8)` (lines 88-91), and `library_name` is parsed from the URL query `libraryName` or the URL basename (line 97), giving a URL-only `target_file` (line 100); lines 103-105 return it immediately when `file.exists` and `file.info(...)$size > 0`, before any `download.file` call at line 110; Passing test `INV-7 URL cache path is deterministic and cache hit avoids download`. |
| INV-8 | `EnrichIt` analyses every database supplied in a character vector of GMT paths; each path contributes its own results. | `R/enrichit.R:154-173` | counterexample found | Yes | Counterexample: two paths with the same basename (e.g. `dir1/sets.gmt`, `dir2/sets.gmt`) get identical derived names `sets` (lines 157-159); the loop iterates `lapply(names(dbs), ...)` (line 171) and dereferences `dbs[[db_name]]` by name (line 172), which R resolves to the first matching element, so the second database is never read and the first is analysed twice; Failing test `INV-8 every supplied GMT path is analysed (counterexample: duplicate basenames)`. |

## Details
### INV-1
- Invariant: `ComputePValue` "fisher" and "hypergeometric" return the same one-sided upper-tail p-value for any valid nonnegative 2x2 counts.
- Location: `R/enrichit.R:32-40`
- Status: **proven**
- Optimization relevance: Yes — replacing `fisher.test` with the O(1) `phyper` call is only sound if the two branches are equivalent.
- Evidence: Argument: `ComputePValue` builds the 2x2 table `k, M-k; n-k, N-M-n+k` and calls `fisher.test(..., alternative="greater")` (lines 35-36), whose null distribution is Fisher's noncentral hypergeometric conditional on margins; `phyper(k-1, M, N-M, n, lower.tail=FALSE)` (line 38) is exactly the same hypergeometric upper tail `P(X >= k)`. Both branches match to floating-point tolerance on probes (max abs diff 1.7e-18); Passing test `INV-1 fisher and hypergeometric agree`.

### INV-2
- Invariant: `EnrichIt` / `CheckUserList` count the user list by its unique genes: duplicate entries in `userlist` do not change `n`, `k`, p-values, or the unmatched-gene warning.
- Location: `R/enrichit.R:13-19,55-82`
- Status: **proven**
- Optimization relevance: Yes — lets callers/optimizations canonicalize a user list to unique genes and cache per unique set.
- Evidence: Argument: `CheckUserList` replaces the list with `unique(userlist)` at line 60 before returning it (line 81), and intersects with genes only after that (line 76); `BuildNumbers` then uses `length(intersect(userlist, geneset))` and `length(userlist)` (lines 14,16), both invariant under duplicate input; unmatched detection uses the deduplicated list (line 61); Passing test `INV-2 duplicate userlist genes are deduplicated`.

### INV-3
- Invariant: `EnrichIt` computes per-database `Adjusted.P.value`/`p.adjust`, `qvalue` and `Rank` (rank of `P.value`, ties "min") inside each database, so a database's post-processing is independent of sibling databases and its rows are sorted by nondecreasing `P.value`.
- Location: `R/enrichit.R:171-247`
- Status: **proven**
- Optimization relevance: Yes — batching/parallelizing databases must keep adjustment families and rank scopes per database.
- Evidence: Argument: the outer `lapply(names(dbs), ...)` opens a fresh `results` block per database (lines 171-245); `p.adjust` and `rank` are applied to that block's `res` (enrichr lines 224-225, clusterProfiler lines 235-236), ordering is applied to the same block (lines 226-230, 237-241), and blocks are only concatenated afterwards by `do.call(rbind, results)` (line 247); Passing test `INV-3 post-processing is scoped per database`.

### INV-4
- Invariant: `ParseGMT` returns a named list with unique names; when a term name repeats, the first occurrence wins and later duplicates are dropped.
- Location: `R/gmt.R:167-201`
- Status: **proven**
- Optimization relevance: No — parsing dedup semantics only affect repeated-name GMT inputs.
- Evidence: Argument: lines are parsed in file order by `lapply` (lines 167-170) and only length-empty sets are filtered (line 172), preserving order; line 197 computes `!duplicated(vapply(libraries, \`[[\`, character(1), "name"))` and filters `libraries` (line 198), keeping the first match for each name in order; names are then assigned from the same name field (line 200); Passing test `INV-4 ParseGMT keeps first occurrence of duplicate term names`.

### INV-5
- Invariant: `ParseGMT` filters out gene sets with no gene fields and therefore returns an empty named list when no gene set remains.
- Location: `R/gmt.R:172-180`
- Status: **counterexample found**
- Optimization relevance: No — robustness of empty/degenerate GMT input.
- Evidence: Counterexample: an empty GMT file (or one containing only lines with fewer than three tab fields) leaves `libraries` empty after the filter at line 172; `vapply` at line 178 returns `integer(0)` and line 180 evaluates `libraries[[1]]$desc`, throwing "subscript out of bounds" because no `length(libraries) > 0` guard precedes it; Failing test `INV-5 ParseGMT handles a GMT with no gene sets (counterexample: empty GMT errors)`.

### INV-6
- Invariant: Every built-in library alias documented in `FetchGMT` resolves offline to an existing local GMT file under the package's `extdata` directory, without network access.
- Location: `R/gmt.R:64-86,128-135`
- Status: **proven**
- Optimization relevance: Yes — avoids accidental network enrichment lookups for built-in names.
- Evidence: Argument: lines 65-80 match each alias group against literal strings and assign `system.file("extdata", ...)` paths before any URL/Enrichr branch; line 86 `grepl("^https?://", gmtpath)` is false for those local paths, and line 130 returns the path after `file.exists` confirms it; all 20 aliases were probed to return existing files; Passing test `INV-6 built-in aliases resolve offline to local files`.

### INV-7
- Invariant: `FetchGMT` caches URL/library downloads under a path determined solely by the URL (`md5(url)` first 8 chars plus `libraryName.gmt`), and a nonempty existing cache file is returned without downloading.
- Location: `R/gmt.R:86-105`
- Status: **proven**
- Optimization relevance: Yes — deterministic cache keys enable cache-hit avoidance of downloads and offline reuse.
- Evidence: Argument: `cache_dir` is `tools::R_user_dir("enrichit","cache")` joined with `substr(digest(gmtpath, algo="md5"),1,8)` (lines 88-91), and `library_name` is parsed from the URL query `libraryName` or the URL basename (line 97), giving a URL-only `target_file` (line 100); lines 103-105 return it immediately when `file.exists` and `file.info(...)$size > 0`, before any `download.file` call at line 110; Passing test `INV-7 URL cache path is deterministic and cache hit avoids download`.

### INV-8
- Invariant: `EnrichIt` analyses every database supplied in a character vector of GMT paths; each path contributes its own results.
- Location: `R/enrichit.R:154-173`
- Status: **counterexample found**
- Optimization relevance: Yes — any batching/caching keyed by database name must key by source instead, or results silently duplicate/drop databases.
- Evidence: Counterexample: two paths with the same basename (e.g. `dir1/sets.gmt`, `dir2/sets.gmt`) get identical derived names `sets` (lines 157-159); the loop iterates `lapply(names(dbs), ...)` (line 171) and dereferences `dbs[[db_name]]` by name (line 172), which R resolves to the first matching element, so the second database is never read and the first is analysed twice; Failing test `INV-8 every supplied GMT path is analysed (counterexample: duplicate basenames)`.
