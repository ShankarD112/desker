# Desker · Milestone 0 review board

**Decision on 2026-12-11 · Plan ready for review. Inference blocked.** Start with the [acquisition evidence](https://github.com/ShankarD112/desker/pull/13), follow the [brain protocol](https://github.com/ShankarD112/desker/pull/12) through the means check, then review the [raw-read alternative](https://github.com/ShankarD112/desker/pull/10). Each draft branches independently from 103d793487e504e3c9791ed26cbdf702f0af4112. No approvals assumed.

## What has been validated

- [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252887) lists 12 libraries. The six brain records join to six paired runs in PRJNA1062909. Exclude all liver columns before computing size factors. Read the last column below as a hypothesis pending confirmation.

| Brain | GSM | Run | Candidate column |
|---|---|---|---|
| Control 1 | GSM8009830 | SRR27475166 | BR_CO_1 |
| Control 2 | GSM8009831 | SRR27475165 | BR_CO-2 |
| Control 3 | GSM8009832 | SRR27475164 | BR_CO_3 |
| Heat 1 | GSM8009833 | SRR27475163 | BR_HS_1 |
| Heat 2 | GSM8009834 | SRR27475162 | BR_HS_2 |
| Heat 3 | GSM8009835 | SRR27475161 | BR_HS_3 |

- All four supplements were retrieved. The merged matrix contains 25,239 distinct keys. The six integer columns reproduce all 25,239 published brain baseMean values within relative or absolute tolerance 1e-8. This check is invariant to column permutation. It establishes numerical consistency only.
- [Roy et al.](https://doi.org/10.1038/s41598-024-60664-9) describe two workflows. Prefer the GEO-supported HISAT2 route for reconstruction, preserving the TopHat2 description as conflicting evidence. Do not combine reported settings across sections.

## Next decisions in priority order

1. **Data and methods review** · [#2](https://github.com/ShankarD112/desker/issues/2) and [#7](https://github.com/ShankarD112/desker/issues/7). Obtain a depositor sample key including BR_CO-2, original count provenance and feature definitions. Confirm animal, pooling, cage, exposure chamber and batch structure. If assignment is confounded or independent treatment replication is absent, restrict to descriptive work. If counts remain ambiguous, keep processed fits disabled. No external correspondence initiated.
2. **Reproducibility** · [#3](https://github.com/ShankarD112/desker/issues/3) [PR 11](https://github.com/ShankarD112/desker/pull/11). Review CI first, rerun on each proposed integration revision, require independent data and methods review. Pin R, Bioconductor and transitive packages with a digest and test on fixtures before real fits.
3. **Processed branches** · After gates pass, freeze one ordered brain matrix, metadata, design and shared mask. Fork DESeq2 and edgeR QL independently. Contrast heat against control. Preserve all exclusions and missing tests. Compare signed effects and BH decisions with their denominators. Neither method validates the other.
4. **Raw alternative** · [#8](https://github.com/ShankarD112/desker/issues/8). Require verified mates, library orientation, reference and annotation hashes, locked tools, benchmark and cost review before a dedicated compute run. Hold counting fixed across HISAT2 and STAR. No FASTQ acquisition or model execution in this milestone.

## Audit and handoff boundaries

| Surface at baseline | Observed behavior | Interface to preserve or add |
|---|---|---|
| index.html | Local single-cell concept cards with editable text, coordinates and a parent pointer. Compare opens a checklist. | [#4](https://github.com/ShankarD112/desker/issues/4) can design labels and keyboard navigation now. Keep layout changes outside computation. |
| tutorial.html, tutorial/app.js, tutorial/align.py | Synthetic forward-only matching and per-contig counting. Parent records lineage but every fork rereads the inputs in memory. Reload recomputes saved results against current assets. Presets replace history and redraw resets positions. | [#5](https://github.com/ShankarD112/desker/issues/5) needs immutable input, parameter, script and environment IDs, outputs, logs, timings and exit state. Separate layout by node ID. |
| tutorial fixtures | FASTQ, two FASTAs and descriptive gene and truth TSVs. Browser execution consumes only FASTQ and FASTAs. | [#6](https://github.com/ShankarD112/desker/issues/6) depends on #5. Demonstrate immutable forks and descendant invalidation on synthetic runs first. |
| case_studies/GSE252887 | Seed CSV and two-file downloader record identity and download hashes. No model, persistent execution service or real comparison UI. | #2 supplies original bytes by hash and reviewed metadata to #5. [#9](https://github.com/ShankarD112/desker/issues/9) waits for two reproducible real branches and a usable comparison surface. |

## Milestone exit checks

| Stage | Exit evidence |
|---|---|
| 0 · In review | Audit, verified inventory and sample/run join, reproducible acquisition, competing protocols and explicit unresolved evidence accepted by reviewers. |
| 1 · Blocked for inference | Deterministic import rejects tampered, normalized or misordered inputs. Reviewed design and replicated exploratory count branches. |
| 2 · Schema planning available | #5 migration tests and #6 replay, shared ancestors, selective invalidation and saved positions. #4 demonstrates moving a card leaves results unchanged. |
| 3 · Pending | Isolated Python/R jobs with pinned builds, restricted permissions, limits and recoverable failures. |
| 4 · Pending | #8 measured pilot and approved budget, matched QC and independent counts on dedicated compute. |
| 5 · Pending | #9 independent task logs and actual comparisons, accessibility, security and release review. |

Sample or count changes invalidate both fits and downstream comparisons. An aligner change invalidates its count descendants only. Preserve historical outputs. No schema, deployment or storage choice is authorized by this report.

## Adjudicator record · issue 1

### Independent reproduction without merging

In a fresh directory outside the working tree, use Git and Python 3.10+. Check the revisions against the reviewed PR heads before executing anything. Keep the cache outside Git.

```sh
git clone --single-branch --branch m0/issue-2 https://github.com/ShankarD112/desker.git data-review
git clone --single-branch --branch m0/issue-7 https://github.com/ShankarD112/desker.git methods-review
python data-review/case_studies/GSE252887/verify_geo.py cache
python data-review/case_studies/GSE252887/verify_geo.py cache --offline
python check_means.py cache
```

Save the reviewed Python block from methods-review/docs/methods/brain.md as check_means.py before the last command. The actual repeat used local branch files, a temporary copy of the five GEO downloads and the steward's ENA runs.tsv. Offline verification exited 0 and running the Python block via stdin reproduced 25,239 matches. A separate cache containing only incorrect bytes for GSE252887_family.soft.gz failed with exit 1 and a corruption error as expected.

All six report rows matched brain_runs.tsv and all 12 mate filenames matched their run suffixes. Combined compressed size is 11,977,535,528 bytes per ENA metadata. Each ratio of bases to reported read count is 202. Verify lengths on real mates before setting index parameters, despite the paper's nominal 100-cycle description.

### Repository checks

Windows, Git 2.55.0.windows.3 and Python 3.13.9. Empty workspace initially failed git status and AGENTS lookup. Sandbox clone failed DNS resolution. Approved HTTPS clone succeeded. Read AGENTS.md, README, all sources, seed manifest and issues 1–9. git ls-tree -r HEAD listed 13 files. Cloud task dispatch unavailable. Local role tasks and separate Git indexes isolated the issue commits. Restricted object write failed once, then succeeded with permission. GitHub connector opened drafts. No merge or deployment.

Run from the baseline with PR 11 tests available

```sh
python -B -c "from tutorial.align import run; print([run(r,t)['mapped'] for r in ('v1','v2') for t in (False,True)])"
python -B -m unittest discover -s tests -v
```

Exact matches returned 60, 85, 72 and 97. Local repeat passed five checks in 0.865 s with R skipped because no tracked R sources exist. [Hosted checks](https://github.com/ShankarD112/desker/actions/runs/48917443919) passed on 0292342 including JS syntax. Browser interaction and positive R execution remain untested. See each PR for its commands, hashes, limitations and failure history. This report changes no executables, inputs or existing results.

The online ENA request timed out once after the GEO downloads. Retrying the same cache succeeded in 8.8 seconds. The final offline check at 6282bb3 also required unique runs, paired filenames and identical feature keys across all four supplements. All passed. See PR 13 for the exact data sources.
