#!/usr/bin/env python3
"""Unit tests for scripts/check_decoy_regression.py (stdlib unittest, tiny fixtures).

Run: python3 -m unittest discover -s tests -p 'test_*.py'
"""

import contextlib
import gzip
import io
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import check_decoy_regression as cdr  # noqa: E402

FASTA = (
    ">TX1.1 cdna chromosome:X:1:1:100:1 gene:G1.1 gene_biotype:protein_coding "
    "transcript_biotype:protein_coding gene_symbol:Aaa description:x\nACGT\n"
    ">TX2.1 cdna chromosome:X:1:1:100:-1 gene:G1.1 gene_symbol:Aaa\nACGT\n"
    ">TX3.1 cdna chromosome:X:1:1:100:-1 gene:G2.1 gene_symbol:Bbb\nACGT\n"
    ">TX4.1 cdna chromosome:X:1:1:100:1 gene:G3.1 gene_symbol:Ccc\nACGT\n"
    ">TX5.1 cdna chromosome:X:1:1:100:1 gene:G4.1 gene_symbol:Ddd\nACGT\n"
)
HEADER = "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"


def quant(rows):
    return HEADER + "".join(f"{n}\t100\t90\t1.0\t{r}\n" for n, r in rows)


class DecoyRegressionTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = Path(self.tmp.name)
        with gzip.open(self.d / "cdna.fa.gz", "wt") as fh:
            fh.write(FASTA)
        (self.d / "nodecoy.sf").write_text(quant(
            [("TX1.1", 60), ("TX2.1", 40), ("TX3.1", 200), ("TX4.1", 0), ("TX5.1", 10)]))
        (self.d / "decoy.sf").write_text(quant(
            [("TX1.1", 58), ("TX2.1", 41), ("TX3.1", 20), ("TX4.1", 0), ("TX5.1", 10)]))

    def tearDown(self):
        self.tmp.cleanup()

    def run_main(self, *extra):
        argv = ["--decoy", str(self.d / "decoy.sf"), "--nodecoy", str(self.d / "nodecoy.sf"),
                "--fasta", str(self.d / "cdna.fa.gz"), *extra]
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = cdr.main(argv)
        return rc, buf.getvalue()

    def test_symbol_map_sums_all_transcripts(self):
        m = cdr.transcripts_by_symbol(self.d / "cdna.fa.gz", {"Aaa"})
        self.assertEqual(m["Aaa"], {"TX1.1", "TX2.1"})

    def status(self, nodecoy, decoy, tol=0.05):
        return cdr.compare(["A"], {"A": {"t"}}, {"t": decoy}, {"t": nodecoy}, tol)[0]["status"]

    def test_tolerance_limit_is_inclusive(self):
        for decoy in (95, 105):
            self.assertEqual(self.status(100, decoy), "OK")
        for decoy in (94.9, 105.1):
            self.assertIn("out of tolerance", self.status(100, decoy))

    def test_nan_never_passes(self):
        nan = float("nan")
        self.assertIn("non-finite", self.status(100, nan))
        self.assertIn("non-finite", self.status(nan, 100))
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(self.run_main("--genes", "Aaa", "--tolerance", "nan")[0], 2)

    def test_pass_within_tolerance(self):
        rc, out = self.run_main("--genes", "Aaa", "Ddd")
        self.assertEqual(rc, 0, out)
        self.assertIn("0.990", out)  # (58 + 41) / (60 + 40)
        self.assertIn("RESULT: PASS", out)

    def test_fail_out_of_tolerance(self):
        rc, out = self.run_main("--genes", "Aaa", "Bbb")
        self.assertEqual(rc, 1)
        self.assertIn("FAIL (out of tolerance)", out)
        self.assertIn("0.100", out)

    def test_fail_zero_nodecoy_reads(self):
        rc, out = self.run_main("--genes", "Ccc")
        self.assertEqual(rc, 1)
        self.assertIn("zero no-decoy reads", out)

    def test_fail_missing_gene(self):
        rc, out = self.run_main("--genes", "Aaa", "Zzz")
        self.assertEqual(rc, 1)
        self.assertIn("MISSING (not in FASTA)", out)

    def test_fail_transcripts_absent_from_quant(self):
        (self.d / "decoy.sf").write_text(quant([("TX1.1", 58)]))
        rc, out = self.run_main("--genes", "Bbb")
        self.assertEqual(rc, 1)
        self.assertIn("no transcripts in decoy quant.sf", out)

    def test_tolerance_is_two_sided(self):
        (self.d / "decoy.sf").write_text(quant([("TX5.1", 11)]))
        rc, _ = self.run_main("--genes", "Ddd")
        self.assertEqual(rc, 1)  # 1.10 > 1 + 0.05
        rc, _ = self.run_main("--genes", "Ddd", "--tolerance", "0.2")
        self.assertEqual(rc, 0)


if __name__ == "__main__":
    unittest.main()
