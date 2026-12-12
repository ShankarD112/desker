"""Offline checks. Run from repository root with unittest discover -s tests."""

import hashlib
import subprocess
import tempfile
import unittest
from pathlib import Path

from tutorial import align


class SourceChecks(unittest.TestCase):
    def test_r_sources(self):
        paths = subprocess.check_output(
            ["git", "ls-files", "-z", "*.R", "*.r"]
        ).decode("utf-8").split("\0")
        if not any(paths):
            self.skipTest("No tracked R files")
        subprocess.run(["Rscript", "--version"], check=True)
        for path in filter(None, paths):
            subprocess.run([
                "Rscript", "--vanilla", "-e",
                "invisible(parse(file=commandArgs(TRUE)[1]))", path,
            ], check=True)
        for test in sorted(Path("tests").glob("test_*.R")):
            subprocess.run(["Rscript", "--vanilla", str(test)], check=True)

    def test_tracked_sources(self):
        paths = subprocess.check_output(
            ["git", "ls-files", "-z", "*.py", "*.js", "*.R", "*.r"]
        ).decode("utf-8").split("\0")
        for name in filter(None, paths):
            with self.subTest(name=name):
                text = Path(name).read_text(encoding="utf-8")
                if name.endswith(".py"):
                    compile(text, name, "exec")
                for number, line in enumerate(text.splitlines(), 1):
                    self.assertEqual(line, line.rstrip(), f"{name}:{number}")


class TutorialTests(unittest.TestCase):
    def test_fixture_identity(self):
        # Git may convert LF to CRLF on checkout. Hash canonical LF text.
        expected = {
            "reads_100.fastq": "c0e264a48465a970101c6150255abf285bed0531a7093eb55e097f1eb34da3d8",
            "reference_v1.fa": "854760da2448d0ecdb62434baff2e9cdb75a7570c1e3b0b460d9eb84557fb4da",
            "reference_v2.fa": "380163fc1bfcd366805330f7d9dec4c9908ea66d36a59a7e882aa727a8347046",
        }
        for name, digest in expected.items():
            data = (align.ROOT / name).read_bytes().replace(b"\r\n", b"\n")
            self.assertEqual(hashlib.sha256(data).hexdigest(), digest, name)

    def test_branches(self):
        for ref, trim, exact, relaxed in [
            ("v1", False, 60, 75),
            ("v1", True, 85, 100),
            ("v2", False, 72, 75),
            ("v2", True, 97, 100),
        ]:
            for allowed, expected in enumerate([exact, relaxed]):
                with self.subTest(ref=ref, trim=trim, allowed=allowed):
                    result = align.run(ref, trim, allowed)
                    self.assertEqual(result["total"], 100)
                    self.assertEqual(len({r["read"] for r in result["reads"]}), 100)
                    self.assertEqual(result["mapped"], expected)
                    self.assertEqual(sum(result["counts"].values()), expected)

    def test_bad_fastq(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "broken.fastq"
            for data in ["@id\nAC\n+\n", "@id\nAC\n+\n!\n", "@id\nAC\n-\n!!\n"]:
                path.write_text(data, encoding="ascii")
                with self.assertRaises(ValueError):
                    list(align.read_fastq(path))

    def test_multiple_hits_are_ambiguous(self):
        self.assertEqual(align.align("AC", {"x": "ACAC"}), (None, "ambiguous"))
