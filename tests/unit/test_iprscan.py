#!/usr/bin/env python3

import argparse
import json
import os
import shutil
import subprocess
import tempfile
import unittest
from unittest import mock

from funannotate2_addons.__main__ import parse_args
from funannotate2_addons.iprscan import (
    get_version,
    iprscan_to_json,
    parse_iprscan,
    parse_iprscan_tsv,
    parse_iprscan_xml,
    run_iprscan,
    run_iprscan_cli,
)

CURRENT_NAMESPACE_XML_FIXTURE = os.path.abspath(
    os.path.join(
        os.path.dirname(__file__),
        "..",
        "fixtures",
        "iprscan",
        "current_namespace_minimal.xml",
    )
)


def _assert_valid_annotation_tsv(
    testcase, path, allowed_keys=("db_xref", "note", "go_terms")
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


class TestIprscan(unittest.TestCase):
    def setUp(self):
        self.test_dir = tempfile.mkdtemp()

        self.sample_tsv_file = os.path.join(self.test_dir, "sample.tsv")
        with open(self.sample_tsv_file, "w") as f:
            f.write(
                "protein1\tMD5\t100\tPfam\tPF00001\tDNA binding domain\t10\t90\t1.2E-15\tT\t01-01-2023\tIPR000001\tDNA binding\tGO:0003677\tKEGG:00010 - Glycolysis|Reactome:00010 - Other\n"
            )
            f.write(
                "protein1\tMD5\t100\tSMART\tSM00001\tHelix-turn-helix\t15\t85\t2.3E-10\tT\t01-01-2023\tIPR000001\tDNA binding\tGO:0003677\t-\n"
            )
            f.write(
                "protein2\tMD5\t200\tPfam\tPF00002\tKinase domain\t20\t180\t5.4E-20\tT\t01-01-2023\tIPR000002\tProtein kinase\tGO:0004672\t-\n"
            )
            f.write(
                "protein3\tMD5\t150\tPfam\tPF00003\tUnknown function\t5\t145\t1.0E-5\tT\t01-01-2023\t-\t-\t-\n"
            )

        self.sample_xml_file = os.path.join(self.test_dir, "sample.xml")
        xml_content = """<?xml version="1.0" encoding="UTF-8"?>
<protein-matches xmlns="http://www.ebi.ac.uk/interpro/resources/schemas/interproscan5">
    <protein>
        <sequence md5="abc123">protein1</sequence>
        <xref id="paralogA"/>
        <xref id="paralogB"/>
        <matches>
            <pfam-match>
                <signature ac="PF00001" name="DNA_binding">
                    <entry ac="IPR000001" desc="DNA binding" name="DNA_binding" type="Domain"/>
                    <locations>
                        <pfam-location start="10" end="90" score="15.2" evalue="1.2E-15"/>
                    </locations>
                    <go-xrefs>
                        <go-xref id="GO:0003677" name="DNA binding"/>
                    </go-xrefs>
                    <pathway-xrefs>
                        <pathway-xref id="00010" db="KEGG" name="Glycolysis"/>
                        <pathway-xref id="00010" db="Reactome" name="Other"/>
                    </pathway-xrefs>
                </signature>
            </pfam-match>
        </matches>
    </protein>
    <protein>
        <sequence md5="def456">protein2</sequence>
        <matches>
            <pfam-match>
                <signature ac="PF00002" name="Kinase">
                    <entry ac="IPR000002" desc="Protein kinase" name="Kinase" type="Domain"/>
                    <locations>
                        <pfam-location start="20" end="180" score="20.4" evalue="5.4E-20"/>
                    </locations>
                    <go-xrefs>
                        <go-xref id="GO:0004672" name="protein kinase activity"/>
                    </go-xrefs>
                </signature>
            </pfam-match>
        </matches>
    </protein>
</protein-matches>"""
        with open(self.sample_xml_file, "w") as f:
            f.write(xml_content)

    def tearDown(self):
        shutil.rmtree(self.test_dir)

    @mock.patch("subprocess.run")
    def test_get_version(self, mock_run):
        mock_run.return_value = mock.Mock(
            stdout="InterProScan version 5.61-93.0", returncode=0
        )
        self.assertEqual(get_version("interproscan.sh"), "5.61-93.0")

    @mock.patch("subprocess.run")
    def test_get_version_error(self, mock_run):
        mock_run.side_effect = subprocess.SubprocessError("Command failed")
        self.assertIsNone(get_version("interproscan.sh"))

        mock_run.side_effect = FileNotFoundError("interproscan.sh missing")
        self.assertIsNone(get_version("interproscan.sh"))

    @mock.patch("subprocess.run")
    def test_run_iprscan_creates_parent_dir_and_omits_appl_goterms(self, mock_run):
        input_file = os.path.join(self.test_dir, "proteins.fa")
        with open(input_file, "w") as f:
            f.write(">protein1\nMSTNPKPQRIT\n")

        output_prefix = os.path.join(self.test_dir, "nested", "iprscan")
        expected_output = f"{output_prefix}.xml"

        def fake_run(cmd, **kwargs):
            with open(expected_output, "w") as out:
                out.write("<protein-matches />")
            return mock.Mock(returncode=0)

        mock_run.side_effect = fake_run

        result = run_iprscan(
            input_file=input_file,
            output_prefix=output_prefix,
            appl_goterms=True,
            iprlookup=False,
            goterms=True,
        )

        self.assertEqual(result, expected_output)
        called_cmd = mock_run.call_args.args[0]
        self.assertEqual(called_cmd[called_cmd.index("-o") + 1], expected_output)
        self.assertNotIn("-appl-goterms", called_cmd)

        mock_run.side_effect = FileNotFoundError("missing binary")
        self.assertIsNone(run_iprscan(input_file=input_file, output_prefix=output_prefix))

    def test_parse_iprscan_tsv_and_pathway_db_dedup(self):
        out_tsv = os.path.join(self.test_dir, "tsv_annotations.tsv")
        annotations = parse_iprscan_tsv(self.sample_tsv_file, output_file=out_tsv)

        self.assertEqual(len(annotations["protein1"]["signatures"]), 2)
        self.assertEqual(len(annotations["protein1"]["interpro_domains"]), 1)
        self.assertEqual(len(annotations["protein1"]["go_terms"]), 1)
        # Same pathway ID under KEGG and Reactome must both be retained
        self.assertEqual(len(annotations["protein1"]["pathways"]), 2)
        self.assertEqual(annotations["protein3"]["interpro_domains"], [])
        _assert_valid_annotation_tsv(self, out_tsv)

    def test_parse_iprscan_xml_streaming_multi_xref_and_pathway_db_dedup(self):
        out_tsv = os.path.join(self.test_dir, "xml_annotations.tsv")
        annotations = parse_iprscan_xml(self.sample_xml_file, output_file=out_tsv)

        self.assertIn("paralogA", annotations)
        self.assertIn("paralogB", annotations)
        self.assertIn("protein2", annotations)
        # Shared matches copied to both xrefs without mutation or loss
        self.assertEqual(len(annotations["paralogA"]["pathways"]), 2)
        self.assertEqual(len(annotations["paralogB"]["pathways"]), 2)
        self.assertEqual(annotations["paralogA"]["signatures"][0]["id"], "PF00001")
        self.assertEqual(annotations["paralogB"]["go_terms"][0]["id"], "GO:0003677")
        _assert_valid_annotation_tsv(self, out_tsv)

    def test_parse_iprscan_xml_current_namespace_and_xref(self):
        out_tsv = os.path.join(self.test_dir, "xml_current.tsv")
        annotations = parse_iprscan_xml(
            CURRENT_NAMESPACE_XML_FIXTURE, output_file=out_tsv
        )

        self.assertIn("FUN2_000001-T1", annotations)
        protein = annotations["FUN2_000001-T1"]
        self.assertEqual(protein["signatures"][0]["id"], "PF00001")
        self.assertEqual(protein["interpro_domains"][0]["id"], "IPR000001")
        self.assertEqual(protein["go_terms"][0]["id"], "GO:0003677")
        self.assertEqual(protein["pathways"][0]["id"], "map00010")
        _assert_valid_annotation_tsv(self, out_tsv)

    def test_parse_iprscan_dispatches_case_insensitively(self):
        upper_xml = os.path.join(self.test_dir, "UPPER_SAMPLE.XML")
        shutil.copy2(self.sample_xml_file, upper_xml)
        self.assertIn("paralogA", parse_iprscan(upper_xml))

        upper_tsv = os.path.join(self.test_dir, "UPPER_SAMPLE.TSV")
        shutil.copy2(self.sample_tsv_file, upper_tsv)
        self.assertIn("protein1", parse_iprscan(upper_tsv))

    def test_iprscan_format_choices_reject_unparseable_formats(self):
        for bad_fmt in ("HTML", "JSON", "GFF3"):
            with self.assertRaises(SystemExit):
                with mock.patch("sys.stderr"):
                    parse_args(["iprscan", "--format", bad_fmt])

    def test_iprscan_to_json(self):
        json_file = os.path.join(self.test_dir, "output.json")
        self.assertTrue(iprscan_to_json(self.sample_tsv_file, json_file))
        with open(json_file, "r") as f:
            data = json.load(f)
        self.assertIn("protein1", data)
        self.assertIn("protein2", data)

    def test_run_iprscan_cli_single_pass_json_empty_and_errors(self):
        out_dir = os.path.join(self.test_dir, "cli_out")
        args = argparse.Namespace(
            parse=self.sample_tsv_file, output=out_dir, json=True
        )
        with mock.patch("funannotate2_addons.iprscan.iprscan_to_json") as mock_to_json:
            rc = run_iprscan_cli(args)
        self.assertEqual(rc, 0)
        mock_to_json.assert_not_called()
        self.assertTrue(os.path.isfile(os.path.join(out_dir, "iprscan.json")))

        # Empty valid XML returns exit 0
        empty_xml = os.path.join(self.test_dir, "empty.xml")
        with open(empty_xml, "w") as f:
            f.write("<protein-matches />")
        self.assertEqual(
            run_iprscan_cli(
                argparse.Namespace(parse=empty_xml, output=out_dir, json=True)
            ),
            0,
        )

        # Errors return exit 1
        self.assertEqual(
            run_iprscan_cli(
                argparse.Namespace(
                    parse=os.path.join(self.test_dir, "missing.xml"),
                    output=out_dir,
                    json=False,
                )
            ),
            1,
        )
        self.assertEqual(
            run_iprscan_cli(
                argparse.Namespace(parse=None, input=None, file=None)
            ),
            1,
        )

    @mock.patch("funannotate2_addons.iprscan.logger.error")
    def test_parse_iprscan_rejects_unsupported_extension(self, mock_logger):
        unsupported_file = os.path.join(self.test_dir, "sample.txt")
        with open(unsupported_file, "w") as f:
            f.write("unsupported")

        self.assertIsNone(parse_iprscan(unsupported_file))
        mock_logger.assert_called_once_with(
            f"Unsupported file format: {unsupported_file}"
        )


if __name__ == "__main__":
    unittest.main()
