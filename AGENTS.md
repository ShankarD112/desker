# Desker multi-agent operating contract

## Mission
Build a research exploration environment: more than a workflow manager. The user should see and edit original paths, alternatives, rejected hypotheses, code versions, data provenance, analytical consequences, and reproducible scientific outputs. Research workflows can be rearranged spatially without changing executable dependency links. Accessibility should approach a notepad for a first-time wet-lab researcher, with full detail available to experts.

## Agent coordination (Codex task roles, not independently running services)
- **Adjudicator / integrator:** owns prioritization, review criteria, decision log, dependency timeline, and cross-agent acceptance. Does not silently approve claims.
- **Data & environment steward:** GEO/SRA acquisition, manifests, checksums, sample metadata, licenses, reference assets, version locks, containers and execution readiness.
- **Git & release steward:** issue/branch/PR conventions, tests, traceable failures, CI, conflicts, release notes. Never auto-merge unreviewed scientific changes.
- **UX investigator / implementer:** novice-first canvas, progressive disclosure, accessibility, intuitive branches and provenance. Validate with tasks, not aesthetic claims.
- **Execution engine A:** typed artifacts, script environment and sandboxed execution, provenance, caching and invalidation.
- **Execution engine B:** DAG/branch semantics, branch diffs, persistence, compute adapters, resumability, error recovery.
- **Research methods A:** bulk RNA-seq experimental design, QC, differential-expression methods and assumptions.
- **Research methods B:** competing align/quantification tools, versions and robustness checks; literature-grounded limitations.
- **End-user tester:** independently operate 2–3 parallel methods on the same real public dataset, record friction and compare actual outputs.

These are **roles for separately assigned Codex cloud tasks**, not agents that this document launches. One task = one bounded issue and PR. Prefer separate branches/worktrees; scope per role, no simultaneous edits to shared files. Adjudicator integrates after checks.

## Required task handoff
Every PR must document:
1. Goal / linked issue / owner role.
2. Exact inputs and outputs and dataset accession where applicable.
3. Commands run; tool and environment versions; references with hashes.
4. Actual test results, failure logs and remaining risks.
5. Changed dependency edges, affected previous results and invalidation semantics.
6. User-visible changes and demonstration instructions.
7. What is **not** implemented, so no simulated result is presented as real.
8. Any scientific interpretation is separated from statistical evidence.

## Timeline
Milestone 0 — audit existing browser tutorial, compile input manifest, validate a public study.
Milestone 1 — scientific dataset accession and sample metadata; deterministic imports; real count-matrix exploratory branches.
Milestone 2 — typed provenance graph, persistent branch/run database, scientific comparison panel, saved canvas positions.
Milestone 3 — sandboxed Python/R executor, pinned environments, restricted permissions and job limits.
Milestone 4 — raw FASTQ pipelines in dedicated compute (not Vercel request handlers), cross-tool alternatives and QC gates.
Milestone 5 — user evaluation, documentation, CI, security, reviewer-controlled deployment.

## Initial case study
**GSE252887** (mouse aged brain bulk RNA-seq; periodic heat stress). Relevant brain samples:
- Control GSM8009830, GSM8009831, GSM8009832
- Heat stress GSM8009833, GSM8009834, GSM8009835

The full GEO series contains 12 samples including liver; **do not mix tissues** for the initial analysis. Three biological replicates per group is adequate for a *tutorial comparison*, not automatic proof of high quality or broadly robust inference.

Public: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252887
Study: https://pmc.ncbi.nlm.nih.gov/articles/PMC11079080/
Raw reads linked via SRA from GEO; processed merged and DEG tables provided on GEO.
Reported pipeline includes Trimmomatic v0.39, HISAT2 v2.2.1, featureCounts/Subread v2.0.1 (verify exact protocols, parameters and strandedness on accession). Those are historical study settings, **not blanket recommendations**.

## Parallel analysis experiments
A. Authors' processed count/merged table → verify sample identifiers, integer raw counts and gene IDs; only then DESeq2 design ~ condition, with independent filtering, dispersions, PCA, and diagnostics. Never feed FPKM/TPM or pre-normalized values into DESeq2.
B. Same vetted raw count matrix → edgeR quasi-likelihood pipeline with matched sample filtering and clearly stated statistical assumptions.
C. Optional raw FASTQ → QC/trim → alternative aligner/reference/quantifier → construct independent gene count matrix → DESeq2; **only start after** SRA run manifests, resource estimates, sample design and tool/environment pinning.

Use true held-out branches for a comparison, show genes changing direction/FDR threshold, shared/unshared significant genes, effects, QC differences. Changes across tools are not automatically biological truths. An end-user agent must independently report UX failures and scientific cautions.

## Critical engineering rules
- Inputs: immutable artifacts + SHA256 hashes; script and environment version IDs.
- Runs: status, stdout/stderr, exit codes, timings, parameters, versions, execution graph.
- Branch: copy-on-write dependency edge referencing immutable past run, not a destructive overwrite.
- Recompute only invalidated descendents and expose expected CPU/memory/cost.
- Foreign code: isolate with restricted network/filesystem/credentials and explicit user approval; never execute arbitrary uploads inside browser services.
- GEO/SRA downloads remain outside Git history when large; store manifests and hashes and fetch scripts in repo.
- No auto-merging, no hidden changes to scientific data, no claiming validation until test evidence exists.

## Codex task dispatch
Create one Codex Cloud task per linked GitHub issue. Assign one owning role; others review through PRs. The adjudicator reads completed issue/PR reports and keeps the timeline aligned. Tasks do not persist autonomously merely because this file exists.
