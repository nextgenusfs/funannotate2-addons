#!/usr/bin/env python3

import argparse
import io
import logging
import os
import shutil
import subprocess
import sys
import tempfile
import tracemalloc
import unittest
from unittest import mock

from funannotate2_addons.help_formatter import MyHelpFormatter, MyParser
from funannotate2_addons.log import LOGGER_NAME, _clear_handlers, finishLogging, startLogging
from funannotate2_addons.utilities import (
    NORMAL,
    download,
    execute,
    execute_timeout,
    memorycheck,
    runprocess,
    zopen,
)
from funannotate2_addons.utils import (
    find_funannotate_predict_results,
    get_default_output_dir,
    get_input_file,
    log_command,
    parse_funannotate_predict_dir,
    parse_gff3_for_transcript_ids,
    write_standardized_output,
)


class TestUtilsLogFormatterAndUtilities(unittest.TestCase):
    def setUp(self):
        self.test_dir = tempfile.mkdtemp()

    def tearDown(self):
        _clear_handlers(logging.getLogger(LOGGER_NAME))
        if tracemalloc.is_tracing():
            tracemalloc.stop()
        shutil.rmtree(self.test_dir)

    def test_predict_dir_discovery_trailing_slash_gbff_gff3_and_genome(self):
        run_dir = os.path.join(self.test_dir, "run")
        pred_dir = os.path.join(run_dir, "predict_results")
        os.makedirs(pred_dir)
        for name in (
            "species.proteins.fa",
            "species.transcripts.fa",
            "species.gbff",
            "species.gff3",
            "species.fasta",
        ):
            with open(os.path.join(pred_dir, name), "w") as f:
                f.write("data\n")

        # Parent dir finds all 5 including gff3, gbff, and <species>.fasta
        res_parent = find_funannotate_predict_results(run_dir + os.sep)
        self.assertTrue(res_parent["proteins"].endswith("species.proteins.fa"))
        self.assertTrue(res_parent["genbank"].endswith("species.gbff"))
        self.assertTrue(res_parent["gff3"].endswith("species.gff3"))
        self.assertTrue(res_parent["transcripts"].endswith("species.transcripts.fa"))
        self.assertTrue(res_parent["genome"].endswith("species.fasta"))

        # Trailing slash on predict_results/ resolves properly
        res_direct = parse_funannotate_predict_dir(pred_dir + os.sep)
        self.assertEqual(res_direct, res_parent)

        # Default output dir sits next to predict_results/, not inside it
        out_dir = get_default_output_dir(pred_dir + os.sep)
        self.assertEqual(
            os.path.normpath(out_dir),
            os.path.normpath(os.path.join(run_dir, "annotate_misc")),
        )

    def test_parse_gff3_for_transcript_ids_interleaved_parents(self):
        gff = os.path.join(self.test_dir, "models.gff3")
        with open(gff, "w") as f:
            f.write("##gff-version 3\n")
            f.write("c1\tf2\tmRNA\t1\t100\t.\t+\t.\tID=g1-T1;Parent=g1\n")
            f.write("c1\tf2\tmRNA\t1\t100\t.\t+\t.\tID=g1-T2;Parent=g1\n")
            f.write("c1\tf2\tCDS\t1\t50\t.\t+\t0\tID=cds1;Parent=g1-T1;protein_id=p1\n")
            f.write("c1\tf2\tCDS\t1\t50\t.\t+\t0\tID=cds2;Parent=g1-T2;protein_id=p2\n")
        mapping = parse_gff3_for_transcript_ids(gff)
        self.assertEqual(mapping, {"p1": "g1-T1", "p2": "g1-T2"})

    def test_write_standardized_output_alignment(self):
        out_tsv = os.path.join(self.test_dir, "std.annotations.txt")
        annots = {
            "prot1": {
                "gene_name": "actA",
                "description": "Actin",
                "cog_category": "Z",
                "nog_id": "COG5277",
                "ec_number": "1.1.1.1, 2.2.2.2",
                "interpro_domains": [{"id": "IPR000001", "description": "Dom"}],
                "signatures": [{"id": "PF00001", "description": "Sig"}],
                "go_terms": [{"id": "GO:0005515"}],
                "pathways": [{"database": "KEGG", "id": "map00010", "name": ""}],
                "prediction": "SP",
                "probability": 0.99,
                "has_signal_peptide": True,
                "cleavage_site": "17-18",
            }
        }
        self.assertTrue(
            write_standardized_output(
                annots, out_tsv, protein_to_transcript={"prot1": "g1-T1"}
            )
        )
        with open(out_tsv, "r") as f:
            content = f.read()
        self.assertIn("g1-T1\tname\tactA\n", content)
        self.assertIn("g1-T1\tnote\tEggNog:COG5277\n", content)
        self.assertIn("g1-T1\tnote\tPF00001 Sig\n", content)
        self.assertIn("g1-T1\tnote\tPathway:KEGG:map00010\n", content)
        self.assertIn("g1-T1\tnote\tSignalP:1-17\n", content)
        self.assertNotIn("map00010 \n", content)

    def test_get_input_file_precedence_warning(self):
        args = argparse.Namespace(file="direct.fa", input="predict_dir")
        with self.assertLogs("funannotate2_addons.utils", level="WARNING") as cm:
            self.assertEqual(get_input_file(args, "proteins"), "direct.fa")
        self.assertTrue(any("precedence" in m or "using --file" in m for m in cm.output))

    def test_logging_hierarchy_no_default_tracemalloc_and_logfile_replacement(self):
        log_file = os.path.join(self.test_dir, "nested", "run.log")
        logger = startLogging()
        self.assertFalse(tracemalloc.is_tracing())
        log_command(["echo", "hello world"])

        # Re-calling startLogging with logfile replaces handlers and writes file
        logger = startLogging(logfile=log_file)
        logger.info("hello file")
        log_command(["echo", "captured"])
        finishLogging(logger.info, "unit")
        self.assertEqual(len(logger.handlers), 0)

        with open(log_file, "r") as f:
            content = f.read()
        self.assertIn("hello file", content)
        self.assertIn("Executing command: echo captured", content)

        # Opt-in tracemalloc starts and stops cleanly
        logger = startLogging(trace_memory=True)
        self.assertTrue(tracemalloc.is_tracing())
        finishLogging(logger.info, "mem")
        self.assertFalse(tracemalloc.is_tracing())

    def test_help_formatter_and_myparser(self):
        os.environ.pop("COLUMNS", None)
        parser = MyParser(prog="f2a", formatter_class=MyHelpFormatter)
        parser.add_argument("--flag", action="store_true", help="Enable flag")
        parser.add_argument("--hidden", help=None, default="x")
        parser.add_argument("--count", type=int, default=4, help="Workers")
        help_text = parser.format_help()
        self.assertNotIn("COLUMNS", os.environ)
        self.assertNotIn("default: False", help_text)
        self.assertIn("(default: 4)", help_text)

        req_parser = MyParser(prog="leaf")
        req_parser.add_argument("--req", required=True)
        with mock.patch("sys.stderr", new_callable=io.StringIO) as err:
            with self.assertRaises(SystemExit) as cm:
                req_parser.parse_args([])
        self.assertEqual(cm.exception.code, 2)
        self.assertIn("usage: leaf", err.getvalue())

    def test_zopen_roundtrip_and_spaces_in_filename(self):
        for ext in (".gz", ".bz2", ".xz"):
            path = os.path.join(self.test_dir, f"my file ; test{ext}")
            with zopen(path, "w", external=NORMAL) as fh:
                fh.write("hello world\n")
            with zopen(path, "r", external=NORMAL) as fh:
                self.assertEqual(fh.read(), "hello world\n")

        # External pipe quoting handles spaces and shell metacharacters safely
        gz_path = os.path.join(self.test_dir, "space name $(echo bad).gz")
        with zopen(gz_path, "w", external=1) as fh:
            fh.write("safe payload\n")
        with zopen(gz_path, "r", external=1) as fh:
            self.assertEqual(fh.read(), "safe payload\n")

    def test_execute_and_execute_timeout_large_output(self):
        lines = list(execute([sys.executable, "-c", "print('a'); print('b')"]))
        self.assertEqual(lines, ["a\n", "b\n"])

        # >128 KiB stdout must not deadlock
        big_out = "".join(
            execute_timeout(
                [sys.executable, "-c", "print('x' * 150000)"], timeout=10
            )
        )
        self.assertEqual(len(big_out.strip()), 150000)

        with self.assertRaises(subprocess.TimeoutExpired):
            list(
                execute_timeout(
                    [sys.executable, "-c", "import time; time.sleep(5)"], timeout=0.2
                )
            )

    def test_runprocess_redirect_stdout_stderr(self):
        out_path = os.path.join(self.test_dir, "out.txt")
        err_path = os.path.join(self.test_dir, "err.txt")
        runprocess(
            [
                sys.executable,
                "-c",
                "import sys; print('out'); print('err', file=sys.stderr)",
            ],
            stdout=out_path,
            stderr=err_path,
        )
        with open(out_path) as f:
            self.assertEqual(f.read().strip(), "out")
        with open(err_path) as f:
            self.assertEqual(f.read().strip(), "err")

    def test_download_cleans_partial_file_and_keeps_tls(self):
        dest = os.path.join(self.test_dir, "file.bin")
        with mock.patch("funannotate2_addons.utilities.subprocess.run") as mock_run:
            download("https://example.com/a", dest, wget=True)
            cmd = mock_run.call_args.args[0]
            self.assertNotIn("--no-check-certificate", cmd)

        with mock.patch(
            "funannotate2_addons.utilities.urlopen",
            side_effect=OSError("connection reset"),
        ):
            with open(dest, "wb") as f:
                f.write(b"partial")
            with self.assertRaises(OSError):
                download("https://example.com/a", dest, wget=False)
            self.assertFalse(os.path.exists(dest))

    def test_memorycheck_fallback(self):
        with mock.patch("os.sysconf", side_effect=ValueError("unsupported")):
            with mock.patch("subprocess.check_output", return_value="8589934592\n"):
                self.assertAlmostEqual(memorycheck(), 8.0, places=2)


if __name__ == "__main__":
    unittest.main()
