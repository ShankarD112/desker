# GSE252887 | Brain differential expression plan

**Milestone 0 · Research Methods A · [issue #7](https://github.com/ShankarD112/desker/issues/7)**

The target is a two-sided comparison of relative bulk brain RNA abundance in aged mice after periodic heat exposure versus controls. Hold both fits until the input and design checks below pass review. This protocol reports no differential expression results.

## Study and independent units

[Roy et al., Scientific Reports 14, 10555 (2024)](https://www.nature.com/articles/s41598-024-60664-9) describe male C57BL/6J mice aged 24 months, three per group, with exposure at 40 ± 0.5 °C and 60 ± 5% relative humidity for three hours daily over 15 days. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252887) lists twelve libraries. Use only the following six, in this order. Keep the original header spelling when reviewing the proposed crosswalk.

| Group | GSM accessions in replicate order | Candidate merged columns |
|---|---|---|
| control | GSM8009830, GSM8009831, GSM8009832 | `BR_CO_1`, `BR_CO-2`, `BR_CO_3` |
| heat_stress | GSM8009833, GSM8009834, GSM8009835 | `BR_HS_1`, `BR_HS_2`, `BR_HS_3` |

Exclude GSM8009836–41 (liver) before computing even library factors. Replicate numbers do not establish pairing. Treat one brain per distinct animal as the candidate unit. Check pooling, animal IDs, technical splits, cage and exposure chamber assignments, extraction and sequencing batches, and processing order. Random cage allocation does not establish independent treatment replication. If the treatment unit is a single cage or chamber per arm, or a known batch perfectly predicts condition, restrict reporting to descriptive summaries. Record unavailable metadata and require explicit review of independence before model use.

Encode `condition` with control first. Use `~ condition` with an intercept and heat indicator (rank 2, four nominal residual degrees of freedom). Check rank and residual degrees of freedom before fitting. Sex and age are constant by the study description, so neither effect can be estimated. If a documented crossed batch emerges, predeclare a separate full-rank `~ batch + condition` branch with residual replication and apply it to both methods. Never infer batches from the outcome to improve significance.

## Shared input gate

1. Reproduce the checksums and source evidence in [#2](https://github.com/ShankarD112/desker/issues/2). Verify each column against sample records and require a reviewed one-to-one mapping. Reject ambiguous aliases, repeated IDs, missing or additional selected samples and mismatched matrix and metadata order.
2. Confirm the units of `GSE252887_Processed_merged_all.txt.gz` from depositor documentation, original counting output or equivalent provenance. The paper's *RNA-Seq data analysis* describes HTSeq, FPKM and DESeq, while *RNA sequence analysis* describes featureCounts and DESeq2 1.22.2. The latter agrees with the processing history reported by #2. Integer appearance alone cannot distinguish counts from rounded normalized expression. Reject TPM, FPKM, transformed values and DEG summaries. Never round to pass. If unresolved, request evidence or await the independently validated [#8](https://github.com/ShankarD112/desker/issues/8) count branch.
3. Require unique, nonempty gene keys, a documented feature universe and annotation mapping, finite nonnegative integer counts and positive library totals. Preserve original symbols, log collisions and stop on ambiguous aggregation. Check for prior significance selection. No filtering on published hits.
4. Save the original six-column matrix and compute one shared mask with `edgeR::filterByExpr(DGEList(counts=K), design=X, min.count=10, min.total.count=15)`, where K contains all vetted genes and X is the agreed design. This accounts for depth and replication while limiting low-information tests. Log package defaults, exclusions and post-filter library sizes. Stop on empty libraries or an empty mask. Freeze retained counts, ordered metadata, design and mask as hashed inputs to **two independent fits**.

## Independent check of the merged table

The six selected columns contained 25,239 distinct nonempty feature keys and nonnegative integers. Column sums in table order were 14,597,197, 12,009,880, 11,889,432, 10,853,389, 11,147,095 and 10,552,686. Using all 16,497 rows positive in every brain sample to estimate median-ratio size factors, **25,239 of 25,239** normalized row means matched the authors' brain `baseMean` at relative or absolute tolerance 1e-8. This checks compatibility with the deposited summary before the proposed shared filter. Permuting columns preserves those means. The check cannot establish GSM order, group labels, original units or animal independence.

Save the following as `check_means.py` outside the repository and run `python check_means.py <directory-of-GEO-files>`. Executed via standard input with Python 3.13.9 using the steward's local files after the sandbox TEMP path did not contain them. Verify these compressed SHA256 values before accepting the reported match.

| File | SHA256 |
|---|---|
| GSE252887_Processed_merged_all.txt.gz | `638d2682191f7f2bd2d375500049f2aaae339fa43b4b3390de33ed023a7e33f5` |
| GSE252887_DEGBrainHSvsControl.csv.gz | `ad496cb87883379f674da4250b16342f852ef20133a998b42f4dff064c2fa194` |

```python
import csv, gzip, hashlib, math, statistics, sys
from pathlib import Path

def table(name, sep):
    p = Path(sys.argv[1], 'GSE252887_' + name + '.gz')
    print(p.name, hashlib.sha256(p.read_bytes()).hexdigest())
    with gzip.open(p, 'rt') as f:
        return list(csv.reader(f, delimiter=sep))

header, *rows = table('Processed_merged_all.txt', '\t')
assert header[1:7] == 'BR_CO_1 BR_CO-2 BR_CO_3 BR_HS_1 BR_HS_2 BR_HS_3'.split()
counts = {r[0]: list(map(int, r[1:7])) for r in rows}
assert len(counts) == len(rows) and '' not in counts
assert all(len(x) == 6 and min(x) >= 0 for x in counts.values())
print(len(counts), list(map(sum, zip(*counts.values()))))
logs = [[math.log(n) for n in x] for x in counts.values() if min(x) > 0]
ratios = [[v - sum(x)/6 for v in x] for x in logs]
sf = [math.exp(statistics.median(col)) for col in zip(*ratios)]
h, *de = table('DEGBrainHSvsControl.csv', ',')
assert h[1] == 'baseMean'
assert len(de) == len({r[0] for r in de})
means = {g: sum(n/s for n,s in zip(x,sf))/6 for g,x in counts.items()}
print(len(logs), sf, len(de))
print(sum(math.isclose(means[r[0]], float(r[1]), rel_tol=1e-8, abs_tol=1e-8) for r in de))
```

## Diagnostics and analysis

Inspect library sizes, zero fractions, detected genes, concentration in the most abundant genes and available RNA integrity, mapping and assignment metrics. Plot sample distances and PCA on variance-stabilized counts (blind for initial QC), and MDS on TMM log-CPM. Color by condition and annotate batches and IDs. Neither transformation enters a count model. Both methods assume independent samples and enough stable expression for relative scaling. Investigate extreme normalization factors or widespread one-sided shifts before interpreting results. Neither method identifies an absolute global RNA shift without calibration.

| Decision | A · [DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) | B · [edgeR guide](https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf) |
|---|---|---|
| Fit | Construct `DESeqDataSetFromMatrix` with the retained counts. Run `DESeq` with median-ratio factors, negative-binomial dispersion trend and gene-wise moderation, Wald tests and `minReplicatesForReplace=Inf`. | Rebuild `DGEList` from retained counts, recalculate library sizes, use `calcNormFactors(method="TMM")`, then `estimateDisp(y,X,robust=TRUE)` and `glmQLFit(y,X,robust=TRUE)`. Record the pinned version's QL mode and dispersion handling. |
| Test | `results(dds, contrast=c("condition","heat_stress","control"), alpha=0.05, independentFiltering=TRUE, pAdjustMethod="BH")`. Retain Cook's filtering. | `glmQLFTest(fit,coef="conditionheat_stress")` tests the same zero coefficient with moderated quasi-likelihood uncertainty. Apply BH to all valid p-values before sorting. |
| Review | Size factors, dispersion fit and fallback, Cook's distances, convergence, MA plot and independent filter cutoff. | Effective library sizes, BCV and QL dispersion plots, residual degrees of freedom, influential observations and MD plot. |

Both branches test log2(heat/control) = 0. Report DESeq2 MLEs and edgeR logFC with the prior count recorded. For matched unshrunk estimates, also export edgeR unshrunk coefficients on the log2 scale and use adjusted p < 0.05 within each branch. Preserve raw p, statistic, abundance, uncertainty where available, adjusted p, eligibility and missing reasons. Review flagged samples against source records. No automatic outlier deletion. Keep all six in the primary analysis. For influence checks, omit each mouse in turn in labeled forks, keep the primary gene mask, re-estimate scaling and dispersions, and report sign and effect sensitivity with failed fits visible.

Join by exact gene key. Show concordance plots, sign reversals (zero separately), both, A-only, B-only and neither passing among genes with two finite adjusted values. Tabulate all other genes separately. As a sensitivity comparison, recompute BH independently for each method over the same intersection of finite raw p-values, retaining the original adjusted values. Do not select a method based on the number of discoveries. Small groups limit power and precision, tissue composition can change bulk expression, and agreement on the same animals provides no independent replication or causal evidence.

## Handoff and verification

Before execution pin R, Bioconductor, DESeq2, edgeR and dependencies including statmod in a locked environment with a digest. Save code SHA, input/output SHA256, sessionInfo(), parameters, seeds, timings, logs, exit codes, QC plots and per-gene tables. Changing sample mapping, counts, design or mask invalidates both fits and comparisons. A fit-specific change invalidates only that fit and downstream comparisons. Preserve previous runs. No existing result changes with this document.

Review the table above against `case_studies/GSE252887/brain_samples.csv`. On Windows with Git 2.55.0.windows.3 and Python 3.13.9, the following manifest check passed (SHA256 of the Git blob bytes `15092fb58be34bc7cced408ba30df1dbc54a0f6c5bfae6c825ff9b2b8666eb4b`).

```sh
python -c "import csv,hashlib,subprocess; b=subprocess.check_output(['git','show','103d793:case_studies/GSE252887/brain_samples.csv']); rows=list(csv.DictReader(b.decode().splitlines())); assert len(rows)==6; assert all(r['geo_accession']=='GSE252887' and r['gsm_accession']=='GSM'+str(8009830+i) and r['tissue']=='brain' and r['condition']==('control' if i<3 else 'heat_stress') and int(r['replicate'])==1+i%3 for i,r in enumerate(rows)); print(hashlib.sha256(b).hexdigest())"
```

Direct GEO and PMC web opens returned browser checks. Indexed GEO series and publisher Methods text supported the title and study checks. Live web pages were not hashed. `Get-Command Rscript -ErrorAction SilentlyContinue` found no Rscript on PATH. No R workflow was installed or executed. Code examples specify a future protocol and require testing against the locked versions.
