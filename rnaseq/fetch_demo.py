#!/usr/bin/env python3
"""Fetch one public yeast RNA-seq pair and matching nf-core test reference."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
from urllib.request import urlopen

BASE = "https://raw.githubusercontent.com/nf-core/test-datasets/"
READS = BASE + "9dd6d014f560e182047992834a8d267214fbccd1/testdata/GSE110004/"
REF = BASE + "626c8fab639062eade4b10747e919341cbf9b41a/reference/"
FILES = {
    "SRR6357072_1.fastq.gz": (READS, "6c92efe43dc8145951c4131cd30e3e169f9877f041fcf20c2577eeeb7ec2b6ed"),
    "SRR6357072_2.fastq.gz": (READS, "4501eb0062d4005cc1a4c836a86c036c15d3c38d685138d02675c5ecef84c0a3"),
    "genome.fasta": (REF, "df70973809f672aa58a414fef3f01e0e465bf26f10159174a616b0dee2d458e1"),
    "genes_with_empty_tid.gtf.gz": (REF, "913092a6524a7de2a95c3a1695d0dfc8143f047f4c9c9bc7b206719a7388242a"),
}


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(2**20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("target", type=Path, help="New directory to hold raw inputs")
    args = p.parse_args()
    os.umask(0o077)
    target = args.target.resolve()
    target.mkdir(parents=True, exist_ok=False)
    for name, (prefix, expected) in FILES.items():
        tmp = target / (name + ".partial")
        with urlopen(prefix + name, timeout=60) as incoming, tmp.open("xb") as out:
            shutil.copyfileobj(incoming, out)
        if sha(tmp) != expected:
            raise ValueError("Checksum mismatch: " + name)
        tmp.rename(target / name)
    with (target/"samplesheet.csv").open("x", newline="", encoding="utf8") as f:
        w=csv.writer(f)
        w.writerow(["sample","fastq_1","fastq_2","strandedness"])
        w.writerow(["WT_REP2","SRR6357072_1.fastq.gz","SRR6357072_2.fastq.gz","reverse"])
    print(target)


if __name__ == "__main__":
    main()
