# Property-test mapping for enrichit

- Repo: enrichit
- Branch: property-tests
- Base: origin/master
- Run command: `cd /home/pwwang/github/.r-opt-run/enrichit/prop && /home/pwwang/miniconda3/bin/Rscript --vanilla -e 'testthat::test_local("/home/pwwang/github/.r-opt-run/enrichit/prop", filter="property", reporter="summary", stop_on_failure=FALSE)'`
- Test count: 0
- Pre-fix verification: each test was run in a detached worktree at its primary fix's parent commit (see tests/property/verification.json for the raw outcomes).

## Per-test invariants

## Per-commit mapping

| sha | date | module | subject | test / reason |
|---|---|---|---|---|
