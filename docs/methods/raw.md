# GSE252887 | Raw-read sensitivity experiment

Methods B · [issue 8](https://github.com/ShankarD112/desker/issues/8) · planning only. Keep this branch disabled until the data, environment and compute gates below pass. No reads downloaded, software installed, mapping performed or biology inferred here.

## Which workflow generated the deposit?

[Roy et al.](https://doi.org/10.1038/s41598-024-60664-9) describe incompatible routes in adjacent Methods sections.

| Section | Processing | Inference |
|---|---|---|
| RNA-Seq data analysis | FastQC 0.11.2, Trimmomatic 0.32 (Q15, minimum 20), TopHat2 2.0.12, Bowtie2 2.2.3, SAMtools 0.1.19, Cufflinks 2.1.1 FPKM and HTSeq 0.6.1p1 counts | DESeq 1.18.0 |
| RNA sequence analysis | FastQC 0.11.9, Trimmomatic 0.39 (adapter and quality trimming, length 20), HISAT2 2.2.1 on mm10, Subread featureCounts 2.0.1 | DESeq2 1.22.2, FDR 0.05 |

[GSM8009834](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8009834) supports the second route. Use it as a reconstruction hypothesis. Do not borrow Q15 from the first route. Obtain author commands, library sheet, adapter file, index sources, feature definitions and original count provenance before claiming exact replication. The paper and sample describe TruSeq stranded mRNA, NovaSeq 6000 paired-end 100-cycle sequencing. The 20M target is not a measured depth.

## Prerequisites and comparison

1. Require #2's verified GSM → experiment → run → mate manifest for brain GSM8009830–35 only. Reconcile MD5, record downloaded SHA256, check gzip integrity, paired names, ordering, lengths and equal record totals. Preserve run QC before combining technical lanes per biological sample. Stop on mismatches or unresolved biological units.
2. Freeze the same mm10/GRCm38 FASTA and compatible GTF release for both routes. Record provider, assembly patch, contig set, URLs, licenses, byte hashes and index commands. Check contig names, lengths and exon gene_id coverage. A replacement annotation defines a new experiment. Pin Linux image by digest, package builds and dependencies including Java, SAMtools and strand inference tool. Save version output and locks. Missing builds block historical reproduction.
3. Inspect per-mate FastQC before and after paired trimming. Record adapter sequences and hash, thresholds, retention and orphan totals. Exclude orphans from the paired comparison. Review differential attrition across conditions before counting. Check reverse-strand expectation with RSeQC infer_experiment.py against nonoverlapping annotated genes on pilot alignments per library. Compare forward and reverse assignment reports, halt on weak or inconsistent orientation. Only if confirmed use RF for HISAT2 and reverse counting (-s 2).
4. Split the identical trimmed pairs between HISAT2 2.2.1 and proposed [STAR 2.7.11b](https://github.com/alexdobin/STAR/tree/2.7.11b) single-pass alignment. Supply equivalent annotated splice sites and log index parameters, read length overhang, seed, threads and multimapping limits. STAR uses a larger in-memory index. Different junction discovery, clipping and mapping quality conventions can change assignments even on identical reads.
5. Proposed common rule for both aligners uses Subread 2.0.1 featureCounts -p -B -C -t exon -g gene_id with the verified strand setting. Require both mates, exclude chimeric fragments, multimappers and ambiguous overlaps. Audit NH tags and secondary/supplementary records before counting. Check a known paired fixture counts once. [Subread 2.0.2 changed -p semantics](https://subread.sourceforge.net/), so a newer build needs explicit --countReadPairs and a separate validation. These choices are prospective.
6. Preserve per-library mapping, junction, discordant pair and assignment summaries, disjoint rejection reasons and gene-by-sample integer counts. Reconcile denominators. Hold #7's design, sample order, gene universe for paired comparisons and DESeq2 environment fixed. Report unmatched IDs separately, library totals, count correlations, signed effect changes, missing tests and FDR crossings. Treat comparison to the deposit as multi-factor sensitivity. Never select a route by discovery count.

## Budget and handoff

Use isolated dedicated compute. Start with a proposed 8 vCPU, 64 GiB RAM, four-hour cap per aligner for one representative library including indexing (64 vCPU-hours maximum across two pilots). Reserve both index sizes plus input bytes and at least four times the largest compressed library for scratch, then revise from measured peak usage before scaling. Price as instance-hours × quoted rate plus storage and transfer. No quote or spending authorized. Capture elapsed time, peak RSS, disk, commands, exit codes, stdout and stderr. Stop on limits. Changing reference invalidates indexes onward, trimming changes both alignments onward, counting changes matrices onward. Preserve prior runs. No existing output changes.

### Evidence check

Windows, Python 3.13.9. Direct web views of PMC and GSM hit a browser challenge and GSM8009830 was inaccessible in that viewer. Python urllib retrieval succeeded. The first XML excerpt failed Windows console encoding. Retrying with ascii() reproduced the XML digest and confirmed both sections. To inspect, run the following with Python and compare the printed SHA256 values in order. Source revisions may change bytes.

```python
import hashlib, re, urllib.request
for url in [
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11079080/fullTextXML",
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8009834&targ=self&form=text&view=full",
]:
    data = urllib.request.urlopen(url, timeout=60).read()
    print(hashlib.sha256(data).hexdigest())
    print(ascii(re.findall(".{0,200}(?:hisat|trimmomatic|paired.end|strand).{0,650}",
                           re.sub("<[^>]+>", "", data.decode()), re.I)))
```

- XML eb43bbf4d3bf518a325945b0d4aebc10c8f091252a92181afff61b5ac4502e7a
- GEO 6364b963829f96e74b1f6161265a92e6c020e368d1ca16f867bedc1e94b47c77
