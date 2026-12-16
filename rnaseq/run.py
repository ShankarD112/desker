#!/usr/bin/env python3
"""Run only the pinned upstream nf-core workflow; never executes uploaded code."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import uuid
from datetime import datetime, timezone

REVISION = "3.28.0"
REQUIRED = ["sample", "fastq_1", "fastq_2", "strandedness"]


def now():
    return datetime.now(timezone.utc).isoformat()


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": h.hexdigest()}


def input_path(s):
    p = Path(s).expanduser().resolve(strict=True)
    if not p.is_file() or not p.stat().st_size:
        raise ValueError(f"Not a nonempty input file: {p}")
    return p


def inputs(sheet, normalized):
    with sheet.open(newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != REQUIRED:
            raise ValueError("Use the exact nf-core sample sheet columns: " + ",".join(REQUIRED))
        rows = list(reader)
    if not rows:
        raise ValueError("Empty sample sheet")
    fastqs, samples = {}, set()
    for row in rows:
        sample = row["sample"]
        if not sample or not sample.isascii() or not all(c.isalnum() or c in "._-" for c in sample):
            raise ValueError("Sample names must contain letters, digits, dot, underscore or hyphen")
        if row["strandedness"] not in {"auto", "forward", "reverse", "unstranded"}:
            raise ValueError("Invalid strandedness")
        samples.add(sample)
        for field in ("fastq_1", "fastq_2"):
            value = row[field]
            if field == "fastq_2" and value == "":
                continue
            if not value or not value.endswith((".fq.gz", ".fastq.gz")):
                raise ValueError(f"{field} needs a local gzipped FASTQ path")
            p = input_path(sheet.parent / value)
            row[field] = str(p)
            if p not in fastqs:
                fastqs[p] = digest(p)
        if row["fastq_1"] == row["fastq_2"]:
            raise ValueError("R1 and R2 cannot be the same file")
    with normalized.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=REQUIRED)
        writer.writeheader()
        writer.writerows(rows)
    return sorted(samples), list(fastqs.values())


def save(path, record):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    tmp.replace(path)


def version(*args):
    try:
        p = subprocess.run(args, capture_output=True, text=True, timeout=30, check=False)
        return {"exit_code": p.returncode, "text": (p.stdout + p.stderr).strip()}
    except (OSError, subprocess.TimeoutExpired) as exc:
        return {"error": str(exc)}


def verify(out, samples):
    from collections import defaultdict
    found = defaultdict(list)
    for path in out.rglob("*"):
        if not path.is_file():
            continue
        if path.name == "salmon.merged.gene_counts.tsv":
            found["counts"].append(path)
        elif path.name == "multiqc_report.html":
            found["qc"].append(path)
        elif path.name.endswith("Log.final.out"):
            found["alignment"].append(path)
        elif "execution_trace" in path.name and path.suffix == ".txt":
            found["trace"].append(path)
        elif "software_versions" in path.name:
            found["software_versions"].append(path)
    if len(found["counts"]) != 1 or not all(found[key] for key in ("qc", "alignment", "trace")):
        raise ValueError("Missing or ambiguous counts, MultiQC, STAR logs or execution trace")
    genes, totals = 0, dict.fromkeys(samples, 0.0)
    with found["counts"][0].open(newline="", encoding="utf-8") as f:
        rows = csv.DictReader(f, delimiter="\t")
        if not rows.fieldnames or not set(samples) <= set(rows.fieldnames):
            raise ValueError(f"Counts columns do not cover samples: {samples}")
        for row in rows:
            genes += 1
            for sample in samples:
                count = float(row[sample])
                if not math.isfinite(count) or count < 0:
                    raise ValueError("Counts must be finite and nonnegative")
                totals[sample] += count
    if not genes or not any(totals.values()):
        raise ValueError("No positive quantified counts")
    if any(not p.stat().st_size for key in ("qc", "alignment", "trace") for p in found[key]):
        raise ValueError("An expected pipeline artifact is empty")
    return {key: [digest(p) for p in sorted(paths)] for key, paths in found.items()}, genes, totals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("samplesheet", "fasta", "gtf", "runs"):
        parser.add_argument("--" + field, type=Path, required=True)
    parser.add_argument("--dataset", required=True, help="Public accession or test-data label")
    parser.add_argument("--runtime", choices=["docker", "singularity", "apptainer", "conda"], required=True)
    args = parser.parse_args()
    os.umask(0o077)
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "-" + uuid.uuid4().hex[:10]
    run = args.runs.resolve() / run_id
    run.mkdir(parents=True)
    print(run, flush=True)
    record = {"schema": "desker.rnaseq/1", "run_id": run_id, "dataset": args.dataset,
              "started_at": now(), "pipeline": "nf-core/rnaseq", "revision": REVISION,
              "runtime": args.runtime, "status": "preparing", "exit_code": None}
    manifest = run / "run.json"
    save(manifest, record)
    try:
        sheet, fasta, gtf = map(input_path, (args.samplesheet, args.fasta, args.gtf))
        normalized = run / "samplesheet.csv"
        samples, reads = inputs(sheet, normalized)
        recorded = [digest(sheet), digest(normalized), digest(fasta), digest(gtf), *reads]
        record["inputs"], record["samples"] = recorded, samples
        out = run / "results"
        cmd = ["nextflow", "run", "nf-core/rnaseq", "-r", REVISION,
               "-profile", args.runtime, "-work-dir", str(run / "work"),
               "--input", str(normalized), "--outdir", str(out), "--fasta", str(fasta),
               "--gtf", str(gtf), "--aligner", "star_salmon", "--skip_bigwig", "--skip_bbsplit"]
        if args.runtime == "conda":
            config = run / "desker.config"
            config.write_text("conda.useMicromamba = true\n", encoding="utf-8")
            recorded.append(digest(config))
            cmd[1:1] = ["-c", str(config)]
        record["argv"] = cmd
        record["versions"] = {"nextflow": version("nextflow", "-version"), "java": version("java", "-version"),
                              "container_runtime": version("micromamba" if args.runtime == "conda" else args.runtime, "--version")}
        record["status"] = "running"
        save(manifest, record)
        with (run / "console.log").open("w", encoding="utf-8") as log:
            record["exit_code"] = subprocess.run(cmd, cwd=run, stdout=log, stderr=subprocess.STDOUT).returncode
        if record["exit_code"]:
            raise ValueError(f"Nextflow exited {record['exit_code']}; see console.log")
        if any(digest(Path(item["path"])) != item for item in recorded):
            raise ValueError("Inputs changed between acquisition and post-run verification")
        record["outputs"], record["genes"], record["counts_totals"] = verify(out, samples)
        record["status"] = "completed"
    except (OSError, ValueError, TypeError, OverflowError, KeyboardInterrupt) as exc:
        record["status"] = "failed"
        record["error"] = str(exc) or type(exc).__name__
    finally:
        record["ended_at"] = now()
        save(manifest, record)
    if record["status"] != "completed":
        print(record["error"])
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
