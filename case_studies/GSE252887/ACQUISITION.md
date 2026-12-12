# GSE252887 acquisition record

Data steward, [issue #2](https://github.com/ShankarD112/desker/issues/2), 2026-12-11.
**Verified public files and brain runs. Hold both differential expression branches.**

## Replay

From this folder, use Python 3.10+ with a new external cache. No packages or credentials required.

```sh
python verify_geo.py ../../../desker-gse-cache
python verify_geo.py ../../../desker-gse-cache --offline
```

Replace the example path with a directory outside the checkout. The script retrieves only metadata and four supplements (about 3.4 MB), checks content against [sources.tsv](sources.tsv), then rebuilds [brain_runs.tsv](brain_runs.tsv) in memory and compares it to the committed report. GEO hashes cover compressed bytes. ENA page order varies, so its byte count and SHA256 cover the header followed by lexicographically sorted data lines with LF endings and a final LF. Existing files are checked without replacement. On drift retain the old cache, fetch separately and review source, hash and manifest changes together. Changed sample identities or input matrix invalidate both downstream models and comparisons. Changed FASTQ data invalidate dependent quantifications. No previous real runs exist here.

## Evidence and limits

- [GEO family SOFT](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE252nnn/GSE252887/soft/GSE252887_family.soft.gz) and [ENA project](https://www.ebi.ac.uk/ena/browser/view/PRJNA1062909) agree on 12 GSM aliases. The six brain rows match the existing brain_samples.csv by tissue, treatment and title suffix. Each joins to one paired RNA-Seq run via GSM, BioSample and experiment. Replicate numbers identify title suffixes only. No animal pairing, sex, cage assignment or technical batch is established by this join.
- SOFT reports WT mouse, 24 months at exposure, TruSeq stranded mRNA with oligo-dT enrichment and planned paired 100-cycle chemistry. ENA reports 202 bases per read_count unit for all six runs. Check actual mate lengths and orientation before choosing counting flags. The two HTTPS paths per run use ENA's fastq_ftp hosts and paths. Sizes and MD5s are archive metadata. Budget 11,977,535,528 compressed bytes plus separate scratch, reference and output space. No FASTQs retrieved or tested. Require reviewed resource and version plans, reuse terms, mate pairing, byte and MD5 checks, local SHA256 and read QC before using reads.
- The merged gzip contains tab-separated data with 25,239 distinct nonempty symbol-like row labels, six brain and six liver columns. All 302,868 values are nonnegative integers. Candidate brain labels follow tissue, treatment and replicate in the titles, including the literal hyphen in BR_CO-2. Liver columns are excluded from brain totals. The three DEG CSVs each have 25,239 rows of summary statistics and cannot supply counts.
- The [study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11079080/) and SOFT need joint methods review. SOFT names featureCount and mm10 but does not explicitly certify the merged file's units, identifier release or a BR-to-GSM key. Obtain the original count export and column key or equivalent documented evidence, resolve quantifier and annotation provenance, and confirm independent animals before releasing a matrix. Never round or infer raw units from integers alone. If unresolved, keep this path blocked and assess an independently quantified branch under #8. No DE fits or biological conclusions.

## Execution log

Windows, Python 3.13.9 and curl 8.22.0. The GEO web query returned a CAPTCHA and the first sandboxed SOFT request failed DNS (curl 6). With network permission, curl -fsSL retrieved family SOFT, the two other DEG tables and ENA reports (first without aliases, then with aliases as pinned). The original python download_processed.py --file all --out CACHE retrieved merged and brain DEG. Temporary paths differed across execution contexts and SOFT initially sat outside CACHE, causing two file-not-found checks. Consolidating inputs in one temporary directory resolved both. Offline verification exited 0. A scratch SOFT containing only "bad" was rejected by acquire in offline mode with ValueError and exit 1 as expected.

A fresh online python verify_geo.py CACHE downloaded and checked all five GEO inputs before ENA timed out at 90 seconds (exit 1). If this recurs, rerun with the same cache or fetch the exact final URL from sources.tsv using `curl -fsSL "URL" -o CACHE/runs.tsv` into the missing file and rerun offline. The successful offline test used this curl-sourced ENA report. No hash exceptions allowed.

Adjudicator retry against the partially filled cache retrieved ENA successfully (exit 0, 8.8 s). A subsequent offline repeat with stricter checks for distinct runs, mate filenames and equal feature sets across all three DEG tables and merged data also passed.
