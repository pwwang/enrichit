# Property tests for enrichit

General, deterministic property tests for the package's core function behaviour
(GMT parsing and enrichment result invariants). The historical fix list
`propdata/fixes.json` contains zero fix commits, so the commit mapping
`mapping.json` has empty `tests` and `commits` arrays.

Run from the worktree root:

```
/home/pwwang/miniconda3/bin/Rscript --vanilla -e 'testthat::test_local("/home/pwwang/github/.r-opt-run/enrichit/prop", filter="property", reporter="summary", stop_on_failure=FALSE)'
```

Generators live in `tests/testthat/helper-property.R` (base-R `sample()` /
`sprintf()` only, no new dependencies). Each test block calls
`set.seed(20261216)` and loops over 10-20 generated cases. Tests are offline
and write temporary GMT files only under `tempdir()`.
