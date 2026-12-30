#!/usr/bin/env python3

import argparse
import json
import logging
import os
import shutil
import tempfile
import unittest
from unittest import mock

from funannotate2_addons.emapper import (
    emapper_to_json,
    get_eggnog_headers,
    get_version,
    parse_emapper_annotations,
    run_emapper,
    run_emapper_cli,
)
from funannotate2_addons.log import LOGGER_NAME, _clear_handlers


def _assert_valid_annotation_tsv(
    testcase, path, allowed_keys=("name", "note", "EC_number", "go_terms", "db_xref")
):
    with open(path, "r") as f:
        lines = [line.rstrip("\r\n") for line in f]
    testcase.assertTrue(
        lines and lines[0] == "#gene_id\tannotation_type\tannotation_value"
    )
    for line in lines[1:]:
        cols = line.split("\t")
        testcase.assertEqual(len(cols), 3, f"Expected 3 columns: {line!r}")
        gene_id, key, val = cols
        testcase.assertTrue(gene_id and not any(ch.isspace() for ch in gene_id))
        testcase.assertIn(key, allowed_keys)
        testcase.assertTrue(val)


class TestEmapper(unittest.TestCase):
    def setUp(self):
        self.test_dir = tempfile.mkdtemp()

        self.sample_emapper_file = os.path.join(
            self.test_dir, "sample.emapper.annotations"
        )
        with open(self.sample_emapper_file, "w") as f:
            f.write("##emapper-2.1.9\n")
            f.write(
                "#query\tseed_ortholog\teggNOG_OGs\tmax_annot_lvl\tCOG_category\tDescription\tPreferred_name\tGOs\tEC\tKEGG_ko\n"
            )
            f.write(
                "gene1\t1034452.ENOG4105E7Z\tCOG0513@1|root,1034452.ENOG4105E7Z@1034452|Fungi\t1034452|Fungi\tJ\tRNA helicase in E. coli cells\tgeneA\tGO:0003723,GO:0005524\t1.1.1.10,1.1.1.19\tK03257\n"
            )
            f.write(
                "gene2\t1034452.ENOG4105QR3\tCOG0789@1|root,2759.ENOG41052XC@2759|Eukaryota\t1|root\tK\tTranscription factor\tgeneB\tGO:0003700,GO:0006355\t-\t\n"
            )
            f.write("gene3\t-\t-\t-\t-\t-\t-\t-\t-\t-\n")

    def tearDown(self):
        _clear_handlers(logging.getLogger(LOGGER_NAME))
        shutil.rmtree(self.test_dir)

    @mock.patch("subprocess.run")
    def test_get_version(self, mock_run):
        mock_run.return_value = mock.Mock(stdout="emapper-2.1.9", returncode=0)
        self.assertEqual(get_version("emapper.py"), "2.1.9")

        mock_run.side_effect = FileNotFoundError("emapper.py missing")
        self.assertIsNone(get_version("emapper.py"))

    def test_get_eggnog_headers_returns_seven_tuple(self):
        headers = get_eggnog_headers(self.sample_emapper_file)
        self.assertEqual(len(headers), 7)
        self.assertEqual(headers, (0, 1, 2, 6, 4, 5, 8))

    def test_parse_emapper_multi_ec_nog_id_go_and_full_desc(self):
        out_tsv = os.path.join(self.test_dir, "emapper.annotations.txt")
        gene_dict = {}
        annotations = parse_emapper_annotations(
            self.sample_emapper_file, output_file=out_tsv, gene_dict=gene_dict
        )

        # Multi-EC numbers preserved verbatim (no os.path.commonprefix corruption)
        self.assertEqual(annotations["gene1"]["ec_number"], "1.1.1.10,1.1.1.19")
        # Description not chopped at "E. coli"
        self.assertEqual(
            annotations["gene1"]["description"], "RNA helicase in E. coli cells"
        )
        # COG prefix not corrupted to ENOG50COG0789
        self.assertEqual(annotations["gene2"]["nog_id"], "COG0789")
        self.assertEqual(
            annotations["gene1"]["go_terms"], ["GO:0003723", "GO:0005524"]
        )
        self.assertIn("gene1", gene_dict)

        _assert_valid_annotation_tsv(self, out_tsv)
        with open(out_tsv, "r") as f:
            content = f.read()
        self.assertIn("gene1\tEC_number\t1.1.1.10\n", content)
        self.assertIn("gene1\tEC_number\t1.1.1.19\n", content)
        self.assertNotIn("1.1.1.1\n", content)
        self.assertIn("gene1\tgo_terms\tGO:0003723\n", content)
        self.assertIn("gene2\tnote\tEggNog:COG0789\n", content)
        self.assertNotIn("ENOG50COG", content)

    def test_parse_emapper_v20_header_without_version_and_invalid_version(self):
        v20_file = os.path.join(self.test_dir, "v20.emapper.annotations")
        with open(v20_file, "w") as f:
            f.write(
                "#query_name\tseed_eggNOG_ortholog\teggNOG OGs\tbest_tax_level\tCOG cat\teggNOG free text desc.\n"
            )
            f.write("g1\t123.prot\tCOG0001@1|root\t1|root\tE\tDehydrogenase\n")
        annots = parse_emapper_annotations(v20_file)
        self.assertEqual(annots["g1"]["cog_category"], "E")
        self.assertEqual(annots["g1"]["description"], "Dehydrogenase")
        self.assertEqual(annots["g1"]["nog_id"], "COG0001")

        # Non-PEP-440 version string should not raise InvalidVersion
        bad_ver = os.path.join(self.test_dir, "badver.emapper.annotations")
        with open(bad_ver, "w") as f:
            f.write("## emapper-custom_build!\n")
            f.write(
                "#query\tseed_ortholog\teggNOG_OGs\tmax_annot_lvl\tCOG_category\tDescription\tPreferred_name\tGOs\tEC\n"
            )
            f.write("g2\ts1\t28A9Z@4751|Fungi\t4751|Fungi\tS\tUnknown protein\t\t\t\n")
        annots_bad = parse_emapper_annotations(bad_ver)
        self.assertEqual(annots_bad["g2"]["nog_id"], "ENOG5028A9Z")

    def test_parse_emapper_headerless_v212_fallback(self):
        hdrless = os.path.join(self.test_dir, "hdrless.emapper.annotations")
        with open(hdrless, "w") as f:
            f.write("##emapper-2.1.12\n")
            cols = [
                "g1",
                "seed1",
                "1e-50",
                "200.0",
                "COG0513@1|root",
                "1|root",
                "J",
                "RNA helicase",
                "hrpA",
                "GO:0003723",
                "3.6.4.13",
            ]
            f.write("\t".join(cols) + "\n")
        annots = parse_emapper_annotations(hdrless)
        self.assertEqual(annots["g1"]["gene_name"], "hrpA")
        self.assertEqual(annots["g1"]["ec_number"], "3.6.4.13")
        self.assertEqual(annots["g1"]["go_terms"], ["GO:0003723"])

    def test_parse_emapper_missing_file_returns_none(self):
        self.assertIsNone(
            parse_emapper_annotations(os.path.join(self.test_dir, "nonexistent.tsv"))
        )

    def test_emapper_to_json(self):
        json_file = os.path.join(self.test_dir, "output.json")
        self.assertTrue(emapper_to_json(self.sample_emapper_file, json_file))
        with open(json_file, "r") as f:
            data = json.load(f)
        self.assertEqual(data["gene1"]["ec_number"], "1.1.1.10,1.1.1.19")
        self.assertEqual(data["gene1"]["go_terms"], ["GO:0003723", "GO:0005524"])

    @mock.patch("subprocess.run")
    def test_run_emapper_cli_flags_and_missing_parent_dir(self, mock_run):
        hits_file = os.path.join(self.test_dir, "test.emapper.seed_orthologs")
        with open(hits_file, "w") as f:
            f.write("g1\tseed1\t1e-20\t100\n")
        fasta = os.path.join(self.test_dir, "proteins.fa")
        with open(fasta, "w") as f:
            f.write(">g1\nMSTN\n")

        out_prefix = os.path.join(self.test_dir, "nested", "emapper")

        def fake_run(cmd, **kwargs):
            with open(f"{out_prefix}.emapper.annotations", "w") as f:
                f.write("##emapper-2.1.12\n")
            return mock.Mock(returncode=0)

        mock_run.side_effect = fake_run

        res = run_emapper(
            input_file=None,
            output_prefix=out_prefix,
            no_search=True,
            seed_orthologs=hits_file,
            pfam_realign="realign",
            query_sgcov=0.5,
        )
        self.assertEqual(res, f"{out_prefix}.emapper.annotations")
        called_cmd = mock_run.call_args.args[0]
        self.assertIn("-m", called_cmd)
        self.assertEqual(called_cmd[called_cmd.index("-m") + 1], "no_search")
        self.assertNotIn("--no_search", called_cmd)
        self.assertIn("--annotate_hits_table", called_cmd)
        self.assertNotIn("--seed_orthologs", called_cmd)
        self.assertEqual(called_cmd[called_cmd.index("--pfam_realign") + 1], "realign")
        self.assertNotIn("--query_sgcov", called_cmd)

        # no_annot succeeds when .emapper.seed_orthologs is created
        no_annot_prefix = os.path.join(self.test_dir, "noannot", "emapper")

        def fake_no_annot(cmd, **kwargs):
            with open(f"{no_annot_prefix}.emapper.seed_orthologs", "w") as f:
                f.write("g1\tseed1\t1e-20\t100\n")
            return mock.Mock(returncode=0)

        mock_run.side_effect = fake_no_annot
        res_na = run_emapper(
            input_file=fasta,
            output_prefix=no_annot_prefix,
            no_annot=True,
        )
        self.assertEqual(res_na, f"{no_annot_prefix}.emapper.seed_orthologs")

        mock_run.side_effect = FileNotFoundError("emapper.py missing")
        self.assertIsNone(run_emapper(input_file=fasta, output_prefix=out_prefix))

    def test_run_emapper_cli_creates_log_single_pass_json_and_exit_codes(self):
        out_dir = os.path.join(self.test_dir, "parse_out")
        args = argparse.Namespace(
            input=None,
            file=None,
            parse=self.sample_emapper_file,
            output=out_dir,
            json=True,
        )
        with mock.patch("funannotate2_addons.emapper.emapper_to_json") as mock_to_json:
            rc = run_emapper_cli(args)

        self.assertEqual(rc, 0)
        mock_to_json.assert_not_called()
        self.assertTrue(os.path.isfile(os.path.join(out_dir, "sample.log")))
        self.assertGreater(os.path.getsize(os.path.join(out_dir, "sample.log")), 0)
        self.assertTrue(os.path.isfile(os.path.join(out_dir, "sample.json")))

        self.assertEqual(
            run_emapper_cli(
                argparse.Namespace(
                    input=None,
                    file=None,
                    parse=os.path.join(self.test_dir, "missing.tsv"),
                    output=out_dir,
                    json=False,
                )
            ),
            1,
        )
        self.assertEqual(
            run_emapper_cli(argparse.Namespace(input=None, file=None, parse=None)),
            1,
        )

    @mock.patch("funannotate2_addons.emapper.logger.error")
    @mock.patch("funannotate2_addons.emapper.get_input_file", return_value=None)
    def test_run_emapper_cli_missing_input_file(self, mock_get_input_file, mock_logger):
        args = mock.Mock(input="predict_dir", file=None, parse=None, no_search=False, mode="diamond")
        rc = run_emapper_cli(args)
        self.assertEqual(rc, 1)
        mock_get_input_file.assert_called_once_with(args, "proteins")
        mock_logger.assert_called_once_with("No protein FASTA file found")

    @mock.patch("funannotate2_addons.emapper.startLogging")
    @mock.patch("funannotate2_addons.emapper.parse_emapper_annotations")
    @mock.patch("funannotate2_addons.emapper.run_emapper")
    @mock.patch("funannotate2_addons.emapper.get_input_file")
    def test_run_emapper_cli_uses_stable_output_prefix(
        self,
        mock_get_input_file,
        mock_run_emapper,
        mock_parse_annotations,
        mock_start_logging,
    ):
        input_file = os.path.join(self.test_dir, "proteins.fa")
        with open(input_file, "w") as f:
            f.write(">gene1\nMSTNPKPQRIT\n")

        output_dir = os.path.join(self.test_dir, "output")
        expected_prefix = os.path.join(output_dir, "emapper")
        mock_get_input_file.return_value = input_file
        mock_run_emapper.return_value = f"{expected_prefix}.emapper.annotations"
        mock_parse_annotations.return_value = {"gene1": {"gene_name": "geneA"}}
        mock_start_logging.return_value = mock.Mock()

        args = argparse.Namespace(
            input="predict_dir",
            file=None,
            parse=None,
            output=output_dir,
            emapper_path="emapper.py",
            cpus=4,
            database=None,
            data_dir=None,
            temp_dir=None,
            resume=True,
            override=False,
            mode="diamond",
            tax_scope="auto",
            target_orthologs="all",
            sensmode="sensitive",
            no_annot=False,
            no_search=False,
            dmnd_db=None,
            seed_orthologs=None,
            report_orthologs=False,
            go_evidence=None,
            pfam_realign=None,
            seed_ortholog_score=None,
            seed_ortholog_evalue=None,
            query_cover=None,
            subject_cover=None,
            matrix=None,
            gapopen=None,
            gapextend=None,
            evalue=None,
            pident=None,
            json=False,
        )

        rc = run_emapper_cli(args)

        self.assertEqual(rc, 0)
        self.assertTrue(os.path.isdir(output_dir))
        self.assertEqual(
            mock_run_emapper.call_args.kwargs["output_prefix"], expected_prefix
        )
        self.assertTrue(mock_run_emapper.call_args.kwargs["resume"])
        mock_parse_annotations.assert_called_once_with(
            f"{expected_prefix}.emapper.annotations",
            output_file=f"{expected_prefix}.annotations.txt",
        )


if __name__ == "__main__":
    unittest.main()
