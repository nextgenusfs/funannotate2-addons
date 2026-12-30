#!/usr/bin/env python3

import argparse
import json
import os
import shutil
import subprocess
import tempfile
import unittest
from unittest import mock

from funannotate2_addons.signalp6 import (
    get_version,
    parse_signalp,
    parse_signalp_json,
    run_signalp,
    run_signalp_cli,
    signalp_to_json,
)

SIGNALP6_LOCAL_ROOT = os.environ.get(
    "FUNANNOTATE2_ADDONS_SIGNALP6_LOCAL",
    "/Users/jon/software/f2_ecosystem/funannotate2-addons/local_tests/signalp6_test",
)
SIGNALP6_LOCAL_TXT = os.path.join(SIGNALP6_LOCAL_ROOT, "test2", "prediction_results.txt")
SIGNALP6_LOCAL_JSON = os.path.join(SIGNALP6_LOCAL_ROOT, "test2", "output.json")
SIGNALP6_LOCAL_ANNOTATIONS = os.path.join(
    SIGNALP6_LOCAL_ROOT, "test3", "signalp.annotations.txt"
)
HAS_SIGNALP6_LOCAL_FIXTURES = all(
    os.path.exists(path)
    for path in (SIGNALP6_LOCAL_TXT, SIGNALP6_LOCAL_JSON, SIGNALP6_LOCAL_ANNOTATIONS)
)


def _assert_valid_annotation_tsv(testcase, path, allowed_keys=("note",)):
    with open(path, "r") as f:
        lines = [line.rstrip("\r\n") for line in f]
    testcase.assertTrue(lines and lines[0] == "#gene_id\tannotation_type\tannotation_value")
    for line in lines[1:]:
        cols = line.split("\t")
        testcase.assertEqual(len(cols), 3, f"Expected 3 columns: {line!r}")
        gene_id, key, val = cols
        testcase.assertTrue(gene_id and not any(ch.isspace() for ch in gene_id))
        testcase.assertIn(key, allowed_keys)
        testcase.assertTrue(val)


class TestSignalp6(unittest.TestCase):
    def setUp(self):
        self.test_dir = tempfile.mkdtemp()

        self.sample_results_file = os.path.join(self.test_dir, "prediction_results.txt")
        with open(self.sample_results_file, "w") as f:
            f.write("# SignalP-6.0\tOrganism: Eukarya\tTimestamp: 20250804212443\n")
            f.write("# ID\tPrediction\tOTHER\tSP(Sec/SPI)\tCS Position\n")
            f.write("protein1\tOTHER\t1.000053\t0.000000\t\n")
            f.write("protein2\tSP\t0.000229\t0.999747\tCS pos: 17-18. Pr: 0.9751\n")
            f.write("protein3\tSP\t0.007633\t0.992322\tCS pos: 23-24. Pr: 0.6512\n")
            f.write("protein4\tOTHER\t1.000045\t0.000000\t\n")

        self.sample_json_file = os.path.join(self.test_dir, "prediction_results.json")
        with open(self.sample_json_file, "w") as f:
            json.dump(
                [
                    {"ID": "protein1", "PREDICTION": "OTHER", "PROB": "0.998", "CS_POS": "-"},
                    {"ID": "protein2", "PREDICTION": "SP", "PROB": "0.999", "CS_POS": "17-18"},
                ],
                f,
            )

        self.sample_fasta_file = os.path.join(self.test_dir, "proteins.fasta")
        with open(self.sample_fasta_file, "w") as f:
            f.write(">protein1\nMHACMHACMHACMHACMHAC\n")
            f.write(
                ">protein2\n"
                "MKLLVVLSLVLAFAVAFPQFVAQIHENLKKQGNFGEVFCLFEGSQNMQEQNKQVQYLQEQKLISEEDL\n"
            )

    def tearDown(self):
        shutil.rmtree(self.test_dir)

    @mock.patch("subprocess.run")
    def test_get_version(self, mock_run):
        mock_process = mock.Mock()
        mock_process.stdout = "SignalP version 6.0g"
        mock_process.returncode = 0
        mock_run.return_value = mock_process

        self.assertEqual(get_version("signalp6"), "6.0g")

    @mock.patch("subprocess.run")
    def test_get_version_error(self, mock_run):
        mock_run.side_effect = subprocess.SubprocessError("Command failed")
        self.assertIsNone(get_version("signalp6"))

    @mock.patch("subprocess.run")
    def test_get_version_missing_binary(self, mock_run):
        mock_run.side_effect = FileNotFoundError("signalp6 not found")
        self.assertIsNone(get_version("signalp6"))

    def test_parse_signalp(self):
        predictions = parse_signalp(self.sample_results_file)

        self.assertEqual(len(predictions), 4)
        self.assertFalse(predictions["protein1"]["has_signal_peptide"])
        self.assertEqual(predictions["protein1"]["probability"], 1.000053)
        self.assertTrue(predictions["protein2"]["has_signal_peptide"])
        self.assertEqual(predictions["protein2"]["probability"], 0.999747)
        self.assertEqual(predictions["protein2"]["cleavage_site"], "17-18")
        self.assertEqual(predictions["protein2"]["cleavage_prob"], 0.9751)
        self.assertEqual(predictions["protein3"]["cleavage_site"], "23-24")
        self.assertEqual(predictions["protein3"]["cleavage_prob"], 0.6512)

    def test_parse_signalp_normalizes_funannotate2_multitoken_headers(self):
        tab_file = os.path.join(self.test_dir, "f2_results.txt")
        out_tsv = os.path.join(self.test_dir, "signalp.annotations.txt")
        with open(tab_file, "w") as f:
            f.write("# SignalP-6.0\tOrganism: Eukarya\n")
            f.write("# ID\tPrediction\tOTHER\tSP(Sec/SPI)\tCS Position\n")
            f.write("FUN2_000001-T1 FUN2_000001\tOTHER\t0.999\t0.001\t\n")
            f.write(
                "FUN2_000014-T1 FUN2_000014\tSP\t0.000229\t0.999747\tCS pos: 17-18. Pr: 0.9751\n"
            )

        predictions = parse_signalp(tab_file, output_file=out_tsv)
        self.assertIn("FUN2_000001-T1", predictions)
        self.assertIn("FUN2_000014-T1", predictions)
        _assert_valid_annotation_tsv(self, out_tsv)
        with open(out_tsv, "r") as f:
            content = f.read()
        self.assertIn("FUN2_000014-T1\tnote\tSignalP:1-17\n", content)
        self.assertNotIn("FUN2_000014-T1 FUN2_000014", content)

    def test_parse_signalp_json_sequences_normalizes_multitoken_names(self):
        seq_json = os.path.join(self.test_dir, "real_output.json")
        out_tsv = os.path.join(self.test_dir, "real_json.annotations.txt")
        payload = {
            "SEQUENCES": {
                "FUN2_000014-T1 FUN2_000014": {
                    "Name": "FUN2_000014-T1 FUN2_000014",
                    "Prediction": "Signal Peptide (Sec/SPI)",
                    "Protein_types": ["OTHER", "Signal Peptide (Sec/SPI)"],
                    "Likelihood": [0.000253, 0.999747],
                    "CS_pos": "Cleavage site between pos. 17 and 18. Probability 0.975137",
                }
            }
        }
        with open(seq_json, "w") as f:
            json.dump(payload, f)

        predictions = parse_signalp_json(seq_json, output_file=out_tsv)
        self.assertIn("FUN2_000014-T1", predictions)
        self.assertEqual(predictions["FUN2_000014-T1"]["cleavage_site"], "17-18")
        _assert_valid_annotation_tsv(self, out_tsv)

    def test_parse_signalp_organism_other_nine_columns(self):
        other_file = os.path.join(self.test_dir, "other_results.txt")
        out_tsv = os.path.join(self.test_dir, "other.annotations.txt")
        with open(other_file, "w") as f:
            f.write("# SignalP-6.0\tOrganism: Other\n")
            f.write(
                "# ID\tPrediction\tOTHER\tSP(Sec/SPI)\tLIPO(Sec/SPII)\t"
                "TAT(Tat/SPI)\tTATLIPO(Tat/SPII)\tPILIN(Sec/SPIII)\tCS Position\n"
            )
            f.write(
                "prot_lipo\tLIPO\t0.01\t0.02\t0.95\t0.005\t0.01\t0.005\tCS pos: 19-20. Pr: 0.9100\n"
            )
            f.write(
                "prot_tat\tTAT\t0.01\t0.01\t0.01\t0.96\t0.005\t0.005\tCS pos: 28-29. Pr: 0.8800\n"
            )
            f.write(
                "prot_tatlipo\tTATLIPO\t0.01\t0.01\t0.02\t0.01\t0.94\t0.01\tCS pos: 21-22. Pr: 0.8500\n"
            )
            f.write(
                "prot_pilin\tPILIN\t0.01\t0.01\t0.01\t0.01\t0.01\t0.95\tCS pos: 12-13. Pr: 0.9000\n"
            )
            f.write(
                "prot_sp\tSP\t0.01\t0.98\t0.002\t0.002\t0.003\t0.003\tCS pos: 16-17. Pr: 0.9700\n"
            )

        preds = parse_signalp(other_file, output_file=out_tsv)
        self.assertAlmostEqual(preds["prot_lipo"]["probability"], 0.95)
        self.assertEqual(preds["prot_lipo"]["cleavage_site"], "19-20")
        self.assertAlmostEqual(preds["prot_tat"]["probability"], 0.96)
        self.assertEqual(preds["prot_tat"]["cleavage_site"], "28-29")
        self.assertAlmostEqual(preds["prot_tatlipo"]["probability"], 0.94)
        self.assertEqual(preds["prot_tatlipo"]["cleavage_site"], "21-22")
        self.assertAlmostEqual(preds["prot_pilin"]["probability"], 0.95)
        self.assertEqual(preds["prot_pilin"]["cleavage_site"], "12-13")
        self.assertAlmostEqual(preds["prot_sp"]["probability"], 0.98)
        self.assertEqual(preds["prot_sp"]["cleavage_site"], "16-17")
        _assert_valid_annotation_tsv(self, out_tsv)

    def test_parse_signalp_headerless_nine_columns_and_unknown_cs(self):
        tab_file = os.path.join(self.test_dir, "headerless_other.txt")
        with open(tab_file, "w") as f:
            f.write(
                "p1\tLIPO\t0.02\t0.01\t0.94\t0.01\t0.01\t0.01\tCS pos: ?\n"
            )
            f.write(
                "p2\tSP\t0.01\t0.97\t0.005\t0.005\t0.005\t0.005\tCS pos: 20-21. Pr: 0.92\n"
            )

        preds = parse_signalp(tab_file)
        self.assertIsNotNone(preds)
        self.assertAlmostEqual(preds["p1"]["probability"], 0.94)
        self.assertNotIn("cleavage_site", preds["p1"])
        self.assertEqual(preds["p2"]["cleavage_site"], "20-21")

    def test_parse_signalp_with_output_file(self):
        output_file = os.path.join(self.test_dir, "signalp.annotations.txt")
        parse_signalp(self.sample_results_file, output_file=output_file)

        self.assertTrue(os.path.exists(output_file))
        _assert_valid_annotation_tsv(self, output_file)
        with open(output_file, "r") as f:
            lines = f.readlines()

        self.assertEqual(len(lines), 3)
        self.assertIn("protein2\tnote\tSignalP:1-17", lines[1])
        self.assertIn("protein3\tnote\tSignalP:1-23", lines[2])

    def test_signalp_to_json(self):
        json_file = os.path.join(self.test_dir, "output.json")
        result = signalp_to_json(self.sample_results_file, json_file)

        self.assertTrue(result)
        with open(json_file, "r") as f:
            data = json.load(f)
        self.assertEqual(data["protein2"]["cleavage_site"], "17-18")

    def test_signalp_to_json_case_insensitive_extension(self):
        upper_json = os.path.join(self.test_dir, "PRED.JSON")
        with open(self.sample_json_file, "r") as src, open(upper_json, "w") as dst:
            dst.write(src.read())

        out_json = os.path.join(self.test_dir, "out.json")
        self.assertTrue(signalp_to_json(upper_json, out_json))

    def test_parse_signalp_json(self):
        predictions = parse_signalp_json(self.sample_json_file)
        self.assertFalse(predictions["protein1"]["has_signal_peptide"])
        self.assertTrue(predictions["protein2"]["has_signal_peptide"])
        self.assertEqual(predictions["protein2"]["cleavage_site"], "17-18")

    def test_run_signalp_cli_parse_json_single_pass(self):
        output_dir = os.path.join(self.test_dir, "signalp_json_output")
        args = argparse.Namespace(parse=self.sample_json_file, output=output_dir, json=True)

        with mock.patch("funannotate2_addons.signalp6.signalp_to_json") as mock_to_json:
            rc = run_signalp_cli(args)

        self.assertEqual(rc, 0)
        mock_to_json.assert_not_called()

        annotations_file = os.path.join(output_dir, "signalp.annotations.txt")
        json_file = os.path.join(output_dir, "signalp.json")
        self.assertTrue(os.path.exists(annotations_file))
        self.assertTrue(os.path.exists(json_file))
        _assert_valid_annotation_tsv(self, annotations_file)

    def test_run_signalp_cli_empty_valid_results_returns_zero(self):
        empty_file = os.path.join(self.test_dir, "empty_results.txt")
        with open(empty_file, "w") as f:
            f.write("# SignalP-6.0\tOrganism: Eukarya\n")
            f.write("# ID\tPrediction\tOTHER\tSP(Sec/SPI)\tCS Position\n")
        output_dir = os.path.join(self.test_dir, "empty_out")
        args = argparse.Namespace(parse=empty_file, output=output_dir, json=True)

        self.assertEqual(run_signalp_cli(args), 0)
        self.assertTrue(os.path.isfile(os.path.join(output_dir, "signalp.json")))

    def test_run_signalp_cli_errors_return_nonzero(self):
        missing_parse = argparse.Namespace(
            parse=os.path.join(self.test_dir, "missing.txt"), output=None, json=False
        )
        self.assertEqual(run_signalp_cli(missing_parse), 1)

        no_args = argparse.Namespace(parse=None, input=None, file=None)
        self.assertEqual(run_signalp_cli(no_args), 1)

        missing_fasta = argparse.Namespace(
            parse=None,
            input=None,
            file=os.path.join(self.test_dir, "missing.fa"),
            output=self.test_dir,
            json=False,
        )
        self.assertEqual(run_signalp_cli(missing_fasta), 1)

    @mock.patch("subprocess.run")
    @mock.patch("funannotate2_addons.signalp6.log_command")
    def test_run_signalp_and_missing_binary(self, mock_log_command, mock_run):
        mock_run.return_value = mock.Mock(returncode=0)
        output_dir = os.path.join(self.test_dir, "signalp_output")
        os.makedirs(output_dir)
        expected_output = os.path.join(output_dir, "prediction_results.txt")
        with open(expected_output, "w") as f:
            f.write("# SignalP-6.0\tOrganism: Eukarya\n")
            f.write("# ID\tPrediction\tOTHER\tSP(Sec/SPI)\tCS Position\n")
            f.write("protein1\tOTHER\t1.0\t0.0\t\n")

        result = run_signalp(
            input_file=self.sample_fasta_file,
            output_dir=output_dir,
            signalp_path="signalp6",
        )
        self.assertEqual(result, expected_output)
        call_args = mock_run.call_args[0][0]
        self.assertIn("none", call_args)

        mock_run.side_effect = FileNotFoundError("signalp6 not found")
        self.assertIsNone(
            run_signalp(self.sample_fasta_file, output_dir, signalp_path="signalp6")
        )


@unittest.skipUnless(
    HAS_SIGNALP6_LOCAL_FIXTURES,
    "local SignalP6 fixtures not available",
)
class TestSignalp6LocalFixtures(unittest.TestCase):
    def test_parse_real_signalp_tabular_fixture(self):
        predictions = parse_signalp(SIGNALP6_LOCAL_TXT)

        self.assertEqual(len(predictions), 65)
        self.assertFalse(predictions["FUN2_000001-T1"]["has_signal_peptide"])

        protein = predictions["FUN2_000014-T1"]
        self.assertEqual(protein["prediction"], "SP")
        self.assertAlmostEqual(protein["probability"], 0.999747, places=6)
        self.assertEqual(protein["cleavage_site"], "17-18")
        self.assertAlmostEqual(protein["cleavage_prob"], 0.9751, places=4)

    def test_parse_real_signalp_json_fixture_normalized_ids(self):
        tmp_dir = tempfile.mkdtemp()
        output_file = os.path.join(tmp_dir, "signalp_from_real_json.annotations.txt")
        try:
            predictions = parse_signalp_json(SIGNALP6_LOCAL_JSON, output_file=output_file)

            self.assertEqual(len(predictions), 65)
            self.assertFalse(predictions["FUN2_000001-T1"]["has_signal_peptide"])

            protein = predictions["FUN2_000014-T1"]
            self.assertEqual(protein["prediction"], "SP")
            self.assertAlmostEqual(protein["probability"], 0.9997, places=4)
            self.assertEqual(protein["cleavage_site"], "17-18")
            self.assertAlmostEqual(protein["cleavage_prob"], 0.975137, places=6)
            _assert_valid_annotation_tsv(self, output_file)
        finally:
            shutil.rmtree(tmp_dir)


if __name__ == "__main__":
    unittest.main()
