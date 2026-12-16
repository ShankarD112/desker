# Desker bulk RNA-seq integration

Use a Linux workstation, VM, or approved compute environment with an installed container runtime. Nextflow runs locally; the browser is only an offline run-evidence viewer. The nf-core release pins the pipeline and its process tool definitions; environment.yml pins the launcher dependencies, not their transitive package builds. This is a first QC/alignment/quantification milestone, not differential expression or a reproduction of Desker's original case study.

```sh
conda env create --file rnaseq/environment.yml
conda activate desker-rnaseq
python rnaseq/fetch_demo.py demo
python rnaseq/run.py --samplesheet demo/samplesheet.csv --fasta demo/genome.fasta \
  --gtf demo/genes_with_empty_tid.gtf.gz --dataset GSE110004/SRR6357072 --runtime docker --runs ./rna-runs
```

The smoke dataset is a 50,000-pair subset of one public yeast library carried in the official nf-core test dataset. The downloader pins the exact URLs and verifies all four SHA-256 hashes. It is suitable only for exercising the pipeline; a single library is not an inferential analysis.

Choose exactly one available runtime: `docker`, `singularity`, `apptainer` or `conda`. Docker or the HPC runtime is a host prerequisite, not installed by the environment file. The Conda profile uses micromamba; process package environments are resolved by the pinned upstream workflow. For an initial run use tiny public FASTQs and a matching reference and annotation. No runtime installation, privileged configuration, Vercel transfer, SCC job submission, or private data upload happens automatically. Expect the first run to download the pinned upstream workflow and tool images/environments; allow adequate disk/RAM and confirm cluster policy first. Do not run it on a shared login node.

Exact sample sheet header: `sample,fastq_1,fastq_2,strandedness`. Paths are absolute or relative to the sheet; single-end rows have an empty second read, and strandedness is one of `auto`, `forward`, `reverse`, `unstranded`. Supply a compatible reference genome and annotation on disk. The launcher records the original and normalized sheet, FASTQ, FASTA and GTF SHA-256; invokes STAR+Salmon via the pinned upstream release; and records command, versions, timestamps and exit state. It accepts success only if reads quantify and the gene counts, STAR logs, trace and MultiQC are present. Different IDs and output directories prevent reruns from replacing previous results. Work and result artifacts can be large and are not meant for Git.

Open Desker home → **Bulk RNA-seq runs**, then choose the printed run's `run.json` from your file picker. Reopen it to refresh a state; a forced kill or host failure can leave stale running state. View actual artifacts on the machine where they were generated. `console.log` records failures. Do not publish the manifest by default: it contains paths and sample names. Desker can reopen completed run metadata without execution. The viewer does not start jobs or validate hashes independently, and this integration does not add an autonomous agent service.

Test the runner adapter (not the actual bioinformatics pipeline) with `python -m unittest discover -s rnaseq -p 'test_*.py'`.
