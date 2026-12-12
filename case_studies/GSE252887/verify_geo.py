"""Recheck a frozen GEO/ENA snapshot. Never downloads reads or authorizes DE."""
import argparse
import csv
import gzip
import hashlib
import io
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent
COLUMNS = "BR_CO_1 BR_CO-2 BR_CO_3 BR_HS_1 BR_HS_2 BR_HS_3".split()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def acquire(dest, offline):
    dest.mkdir(parents=True, exist_ok=True)
    with (ROOT / "sources.tsv").open() as f:
        for source in csv.DictReader(f, delimiter="\t"):
            file = dest / source["file"]
            print("Checking", file.name, source["url"], flush=True)
            cached = file.exists()
            if cached or offline:
                data = file.read_bytes()
            else:
                with urllib.request.urlopen(source["url"], timeout=90) as response:
                    data = response.read()
            if file.name == "runs.tsv":
                header, *rows = data.splitlines()
                data = b"\n".join([header] + sorted(rows)) + b"\n"
            require(len(data) == int(source["bytes"]) and
                    hashlib.sha256(data).hexdigest() == source["sha256"],
                    f"Source drift or corruption: {file}")
            if not cached:
                with file.open("xb") as out:
                    out.write(data)


def verify_tables(dest):
    with gzip.open(dest / "GSE252887_Processed_merged_all.txt.gz", "rt") as f:
        rows = csv.reader(f, delimiter="\t")
        header = next(rows)
        require(header[:7] == [""] + COLUMNS and len(header) == 13 and
                all(s.startswith("LIV_") for s in header[7:]), "Unexpected columns")
        genes = set()
        totals = [0] * 6
        for gene, *values in rows:
            require(gene.strip() and gene not in genes, f"Bad gene ID {gene}")
            genes.add(gene)
            require(len(values) == 12 and all(v.isascii() and v.isdecimal()
                                               for v in values), f"Bad values {gene}")
            for i, value in enumerate(values[:6]):
                totals[i] += int(value)
        require(len(genes) == 25239 and min(totals) > 0, "Check genes and libraries")
    for group in ("All", "Brain", "Liver"):
        with gzip.open(dest / f"GSE252887_DEG{group}HSvsControl.csv.gz", "rt") as f:
            rows = csv.reader(f)
            require(next(rows) == ["", "baseMean", "log2FoldChange", "lfcSE",
                                   "stat", "pvalue", "padj"], group)
            keys = set()
            for row in rows:
                require(len(row) == 7 and row[0] not in keys, group)
                keys.add(row[0])
            require(keys == genes, f"Feature mismatch: {group}")
    print(len(genes), "unique labels. Brain column sums:", totals)
    return totals


def manifest(dest, totals):
    with gzip.open(dest / "GSE252887_family.soft.gz", "rt", encoding="utf8") as f:
        blocks = f.read().split("^SAMPLE = ")[1:]
    samples = {block.splitlines()[0]: block.splitlines() for block in blocks}
    with (dest / "runs.tsv").open() as f:
        records = list(csv.DictReader(f, delimiter="\t"))
    runs = {row["sample_alias"]: row for row in records}
    require(len(samples) == len(runs) == len(records) == 12 and
            samples.keys() == runs.keys(), "GEO/ENA mismatch")
    require(len({r["run_accession"] for r in records}) == len(records),
            "Repeated run")
    with (ROOT / "brain_samples.csv").open() as f:
        cohort = list(csv.DictReader(f))
    buf = io.StringIO()
    out = csv.writer(buf, delimiter="\t", lineterminator="\n")
    out.writerow(["gsm", "title", "condition", "candidate_column", "column_sum",
                  "biosample", "experiment", "run", "layout", "instrument",
                  "ena_read_count", "bases", "r1_url", "r1_md5", "r1_bytes",
                  "r2_url", "r2_md5", "r2_bytes"])
    size = 0
    for i, (sample, column, total) in enumerate(zip(cohort, COLUMNS, totals, strict=True)):
        gsm = sample["gsm_accession"]
        treatment = "Control" if i < 3 else "Heat Stress"
        condition = treatment.lower().replace(" ", "_")
        replicate = str(i % 3 + 1)
        title = f"Brain {treatment}_{replicate}"
        require(list(sample.values()) == ["GSE252887", f"GSM{8009830+i}", "brain",
                                          condition, replicate], gsm)
        r = runs[gsm]
        bio, exp = r["sample_accession"], r["experiment_accession"]
        require({f"!Sample_title = {title}", "!Sample_characteristics_ch1 = tissue: Brain",
                 f"!Sample_characteristics_ch1 = treatment: {treatment}",
                 f"!Sample_relation = BioSample: https://www.ncbi.nlm.nih.gov/biosample/{bio}",
                 f"!Sample_relation = SRA: https://www.ncbi.nlm.nih.gov/sra?term={exp}"}
                .issubset(samples[gsm]), gsm)
        require(r["library_layout"] == "PAIRED" and r["library_strategy"] == "RNA-Seq"
                and r["study_accession"] == "PRJNA1062909", gsm)
        mates = []
        for url, md5, count in zip(*(r[k].split(";") for k in
                                     ("fastq_ftp", "fastq_md5", "fastq_bytes")), strict=True):
            mates.extend(["https://" + url, md5, count])
            size += int(count)
        require(len(mates) == 6 and all(
            mates[j * 3].endswith(f"/{r['run_accession']}_{j + 1}.fastq.gz")
            for j in range(2)), f"Unexpected mates: {gsm}")
        out.writerow([gsm, title, condition, column, total, bio, exp, r["run_accession"],
                      r["library_layout"], r["instrument_model"], r["read_count"],
                      r["base_count"], *mates])
    print("Brain FASTQ bytes (metadata only):", size)
    return buf.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--offline", action="store_true")
    args = parser.parse_args()
    acquire(args.dest, args.offline)
    report = manifest(args.dest, verify_tables(args.dest))
    require(report == (ROOT / "brain_runs.tsv").read_text(), "Manifest drift")
    print("Snapshot verified. DE blocked pending raw units and sample key.")
