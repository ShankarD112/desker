import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

CODE = Path(__file__).with_name("run.py")
FAKE = '''
import gzip, os, sys
from pathlib import Path
if "-version" in sys.argv:
    print("test runner stand-in")
    sys.exit(0)
if os.environ.get("TEST_SCENARIO") == "fail":
    sys.exit(17)
out = Path(sys.argv[sys.argv.index("--outdir")+1])
for name, content in {
    "star_salmon/salmon.merged.gene_counts.tsv": "gene_id\\tWT\\ngene_1\\t3\\n",
    "star_salmon/WT.Log.final.out": "Number of input reads | 4",
    "multiqc/multiqc_report.html": "<html></html>",
    "pipeline_info/execution_trace_run.txt": "task_id"
}.items():
    f = out / name
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(content)
if os.environ.get("TEST_SCENARIO") == "mutate":
    (out.parent / "samplesheet.csv").write_text("changed")
'''


class TestRun(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        for name in ("reads.fq.gz", "ref.fa", "ref.gtf"):
            (self.root / name).write_text("synthetic")
        (self.root / "samples.csv").write_text("sample,fastq_1,fastq_2,strandedness\nWT,reads.fq.gz,,unstranded\n")
        fake = self.root / "nextflow"
        fake.write_text(f"#!{sys.executable}\n"+FAKE)
        fake.chmod(0o700)

    def receipt(self, scenario):
        env = {**os.environ, "PATH": f"{self.root}:{os.environ['PATH']}", "TEST_SCENARIO": scenario}
        p = subprocess.run([sys.executable, str(CODE), "--samplesheet", str(self.root/"samples.csv"),
                            "--fasta", str(self.root/"ref.fa"), "--gtf", str(self.root/"ref.gtf"),
                            "--dataset", "synthetic-test-only", "--runtime", "conda",
                            "--runs", str(self.root/"runs")], capture_output=True, text=True, env=env)
        manifest = Path(p.stdout.splitlines()[0]) / "run.json"
        return p, manifest, json.loads(manifest.read_text())

    def test_completed_evidence_survives_rerun(self):
        p, path, r = self.receipt("ok")
        self.assertEqual(p.returncode, 0, p.stderr or p.stdout)
        self.assertEqual((r["status"], r["counts_totals"]), ("completed", {"WT": 3.0}))
        self.assertEqual(r["inputs"][0]["sha256"], hashlib.sha256((self.root/"samples.csv").read_bytes()).hexdigest())
        original = path.read_bytes()
        _, other_path, _ = self.receipt("ok")
        self.assertNotEqual(other_path, path)
        self.assertEqual(path.read_bytes(), original)

    def test_failed_subprocess(self):
        p, _, r = self.receipt("fail")
        self.assertEqual((p.returncode,r["status"],r["exit_code"]), (1,"failed",17))
        self.assertNotIn("outputs", r)

    def test_mutated_input_is_not_success(self):
        p, _, r = self.receipt("mutate")
        self.assertEqual((p.returncode,r["status"],r["exit_code"]), (1,"failed",0))
        self.assertIn("Inputs changed", r["error"])


if __name__ == "__main__":
    unittest.main()
