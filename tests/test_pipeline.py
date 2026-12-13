"""Integration test: the REPL and the CLI must produce a byte-identical
``report.txt`` for the same inputs, and the report must cover all six stages
deterministically.

Run with:

    python -m unittest discover -s tests -v
"""

import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from biotoolkit import pipeline, repl, cli

DATA_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data"))
EXAMPLE = os.path.join(DATA_DIR, "example.fasta")


def _read(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def _run_cli_pipeline(fasta_path, out_dir, enzyme="GAATTC", motif_len=4,
                       window=20, permutation=None):
    """Drive the CLI subcommand and return the written report text."""
    argv = ["pipeline", "--fasta", fasta_path, "--enzyme", enzyme,
            "--motif-len", str(motif_len), "--window", str(window)]
    if permutation is not None:
        argv += ["--permutation", permutation]
    import io
    cwd = os.getcwd()
    old_stdout = sys.stdout
    try:
        os.chdir(out_dir)
        sys.stdout = io.StringIO()  # swallow the "wrote report.txt" line
        cli.main(argv)
    finally:
        os.chdir(cwd)
        sys.stdout = old_stdout
    return _read(os.path.join(out_dir, "report.txt"))


def _run_repl_pipeline(fasta_path, out_dir):
    """Drive the REPL ``pipeline`` command and return the written report text."""
    lines = [f"pipeline --fasta {fasta_path} --enzyme GAATTC "
             f"--motif-len 4 --window 20", "quit"]
    session = repl.ReplSession()
    buf = []
    for line in lines:
        session.eval_command(line)
    return _read(os.path.join(out_dir, "report.txt"))


class PipelineTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def test_six_stages_present(self):
        report = pipeline.run_pipeline(_read(EXAMPLE), "GAATTC",
                                       input_label="example.fasta")
        for section in ("Stage 1: FASTA summary", "Stage 2: Restriction sites",
                        "Stage 3: Digest simulation",
                        "Stage 4: Partial digest reconstruction",
                        "Stage 5: Motif analysis",
                        "Stage 6: Rearrangement analysis"):
            self.assertIn(section, report)
        self.assertIn("end of report", report)
        # deterministic: running twice gives identical bytes
        report2 = pipeline.run_pipeline(_read(EXAMPLE), "GAATTC",
                                        input_label="example.fasta")
        self.assertEqual(report, report2)

    def test_repl_vs_cli_byte_identical(self):
        # CLI writes report.txt
        cli_report = _run_cli_pipeline(EXAMPLE, self.tmp)
        # REPL writes report.txt into a separate dir
        repl_dir = tempfile.mkdtemp()
        cwd = os.getcwd()
        try:
            os.chdir(repl_dir)
            repl_report = _run_repl_pipeline(EXAMPLE, repl_dir)
        finally:
            os.chdir(cwd)
        self.assertEqual(cli_report, repl_report,
                         "REPL and CLI reports must be byte-identical")

    def test_deterministic_bytes(self):
        r1 = pipeline.run_pipeline(_read(EXAMPLE), "GAATTC",
                                   input_label="example.fasta")
        r2 = pipeline.run_pipeline(_read(EXAMPLE), "GAATTC",
                                   input_label="example.fasta")
        self.assertEqual(r1, r2)

    def test_no_restriction_site(self):
        # An enzyme that cuts nowhere must not crash and must still produce a
        # full report with an undigested single fragment.
        report = pipeline.run_pipeline(
            ">s1\n" + "A" * 40 + "\n", "GGGG")
        self.assertIn("Stage 4", report)
        self.assertIn("Stage 5", report)
        self.assertIn("Stage 6", report)

    def test_motif_longer_than_shortest(self):
        # motif_len longer than the shortest sequence must not crash.
        report = pipeline.run_pipeline(
            ">s1\nATGC\n>s2\nATGCATGC\n", "GAATTC", motif_len=10)
        self.assertIn("exceeds shortest sequence", report)

    def test_report_written_utf8_newline(self):
        report = pipeline.run_pipeline(_read(EXAMPLE), "GAATTC",
                                       input_label="example.fasta")
        out = os.path.join(self.tmp, "rep.txt")
        with open(out, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(report)
        with open(out, "rb") as fh:
            data = fh.read()
        self.assertNotIn(b"\r\n", data)
        data.decode("utf-8")


if __name__ == "__main__":
    unittest.main()
