# Reviewing a Desker change

Use one issue, owner and branch per PR. Branch from current main, for example
`m0/3-checks`. Link the issue and complete the handoff template. Open a draft
for missing evidence and name the owner of each blocker.

## Reproduce the checks

Run from the repository root in a clean Git checkout with Git, Python 3 and Node.

```sh
git --version
python3 --version
node --version
node --check tutorial/app.js
python3 -B -m unittest discover -s tests -v
```

The workflow runs on PRs and pushes to main with read-only repository access.
It uses runner tools and logs their versions. These tools are for regression
tests only. Scientific runs need separate locked environments.

- Tracked Python files must compile. Tracked Python, JS and R files must
  have no trailing whitespace. Add offline Python tests as `tests/test_*.py`.
- The tutorial tests cover the synthetic fixtures, all eight parameter
  combinations, malformed records and ambiguous hits. Hashes use LF text
  for these fixtures only. Hash downloaded study artifacts as original bytes.
  Explain any changed fixture hashes and expected values in the PR.
- R checks skip when no R sources are tracked. The first R PR must
  provision a pinned Rscript and dependencies, add `tests/test_*.R` scripts
  that exit nonzero on failure, and demonstrate discovery. Missing Rscript
  fails the check once R files exist.
- JS syntax alone cannot confirm browser behavior. For UI changes serve
  the root locally and record browser, steps and observed results. On a
  fresh tutorial profile try the four presets and compare 60, 85, 72 and
  97 mapped reads. The preset replaces saved tutorial history.

## Review and merge

1. Require passing checks on the latest commit and independent review by a
   relevant owner. Scientific work needs data and methods review. Ask the
   adjudicator to resolve disagreements before integration. A green check
   provides no evidence of biological validity.
2. Preserve failed run IDs, commit, commands, timings, exit codes and
   sanitized stdout/stderr. Link logs from the PR. Record skipped checks
   and reruns separately. Keep credentials and large data out of Git.
3. For conflicts merge current main into the task branch, consult affected
   owners and explain the resolution. Never silently replace sample labels,
   reference hashes or baselines. Rerun checks and renew review after edits.
4. A maintainer merges manually after review and records the PR, migration
   needs, invalidated descendants and known limitations in release notes.
   Keep previous runs immutable. No auto-merge or deployment is configured
   by this workflow. Approval rules here require human enforcement unless
   separately configured in repository settings.
