#!/usr/bin/env python3
"""Download GEO processed supplementary files, record SHA256, and inspect headers.

This downloads only named publicly available processed files; it does NOT claim
that merged expression values are raw counts or that sample names match metadata.
Verify both before statistical testing.
"""
import argparse, hashlib, json, urllib.request
from pathlib import Path

FILES = {
 "merged": "GSE252887_Processed_merged_all.txt.gz",
 "brain_de": "GSE252887_DEGBrainHSvsControl.csv.gz",
}
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE252nnn/GSE252887/suppl/"

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", default="data/GSE252887")
    p.add_argument("--file", choices=list(FILES)+["all"], default="merged")
    args = p.parse_args()
    dest = Path(args.out); dest.mkdir(parents=True, exist_ok=True)
    keys = FILES if args.file == "all" else {args.file: FILES[args.file]}
    for key, name in keys.items():
        url = BASE + name; target = dest/name
        print("Retrieving", url, flush=True)
        urllib.request.urlretrieve(url,target)
        sha = hashlib.sha256(target.read_bytes()).hexdigest()
        manifest = {"source":url,"file":str(target),"size_bytes":target.stat().st_size,
                    "sha256":sha,"status":"downloaded_not_validated"}
        (dest/(name+".manifest.json")).write_text(json.dumps(manifest, indent=2)+"\n")
        print(json.dumps(manifest,indent=2))
    print("Next: verify processed matrix values, row/column names, and the 6 brain GSM sample mappings.")

if __name__ == "__main__":
    main()
