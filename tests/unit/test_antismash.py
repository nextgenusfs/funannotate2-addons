#!/usr/bin/env python3

import argparse
import json
import os
import shutil
import subprocess
import tempfile
import unittest
from unittest import mock

import gb_io

from funannotate2_addons.antismash import (
    antismash_to_json,
    extract_clusters,
    get_version,
    parse_antismash_gbk,
    run_antismash,
    run_antismash_cli,
)

ANTISMASH_LOCAL_GBK = os.environ.get(
    "FUNANNOTATE2_ADDONS_ANTISMASH_GBK",
    "/Users/jon/software/f2_ecosystem/funannotate2-addons/local_tests/antismash_pverr/antismash_fe857478/Pseudogymnoascus_verrucosus.gbk",
)
HAS_ANTISMASH_LOCAL_GBK = os.path.exists(ANTISMASH_LOCAL_GBK)


def _assert_valid_annotation_tsv(testcase, path, allowed_keys=("note",)):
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


class TestAntismash(unittest.TestCase):
    def setUp(self):
        self.test_dir = tempfile.mkdtemp()

        self.sample_gbk_file = os.path.join(self.test_dir, "sample.gbk")
        with open(self.sample_gbk_file, "w") as f:
            f.write(
                "LOCUS       sample_region001          50 bp    DNA     linear   UNK 01-JAN-1980\n"
            )
            f.write("DEFINITION  sample_region001\n")
            f.write("ACCESSION   sample_region001\n")
            f.write("VERSION     sample_region001\n")
            f.write("KEYWORDS    .\n")
            f.write("SOURCE      .\n")
            f.write("  ORGANISM  .\n")
            f.write("            .\n")
            f.write("FEATURES             Location/Qualifiers\n")
            f.write("     source          1..50\n")
            f.write('                     /organism="Test organism"\n')
            f.write("     region          1..50\n")
            f.write('                     /region_number="1"\n')
            f.write('                     /product="T1PKS"\n')
            f.write('                     /product="NRPS"\n')
            f.write('                     /candidate_cluster_number="1"\n')
            f.write("     CDS             10..30\n")
            f.write('                     /gene="gene1"\n')
            f.write('                     /locus_tag="gene1"\n')
            f.write(
                '                     /gene_functions="biosynthetic (rule-based-clusters) T1PKS: PKS_KS"\n'
            )
            f.write(
                '                     /sec_met_domain="PKS_KS (E-value: 1.2e-162, bitscore:\n'
            )
            f.write(
                '                     534.7, seeds: 2284, tool: rule-based-clusters)"\n'
            )
            f.write(
                '                     /NRPS_PKS="Domain: PKS_KR (26-118). E-value: 7.5e-08. Score: 24.3."\n'
            )
            f.write('                     /translation="MTEST"\n')
            # Second isoform sharing locus_tag="gene1" should not duplicate
            f.write("     CDS             10..30\n")
            f.write('                     /locus_tag="gene1"\n')
            f.write(
                '                     /gene_functions="biosynthetic (rule-based-clusters) T1PKS: PKS_KS"\n'
            )
            f.write(
                '                     /sec_met_domain="PKS_KS (E-value: 1.2e-162, bitscore: 534.7)"\n'
            )
            # Reverse-strand tailoring gene with biosynthetic-additional must NOT be backbone
            f.write("     CDS             complement(join(32..38,40..45))\n")
            f.write('                     /locus_tag="gene2"\n')
            f.write(
                '                     /gene_functions="biosynthetic-additional (rule-based-clusters) Abhydrolase_6"\n'
            )
            f.write(
                '                     /gene_functions="biosynthetic-additional (smcogs) SMCOG1093:Beta-ketoacyl synthase"\n'
            )
            f.write('                     /translation="MHYPO"\n')
            # Feature with Order location should not crash parser
            f.write("     misc_feature    order(1..5,8..12)\n")
            f.write('                     /note="order test"\n')
            f.write("ORIGIN\n")
            f.write(
                "        1 atgcgatcga tcgatcgatc gatcgatcga tcgatcgatc gatcgatcga\n"
            )
            f.write("//\n")

    def tearDown(self):
        shutil.rmtree(self.test_dir)

    @mock.patch("subprocess.run")
    def test_get_version(self, mock_run):
        mock_process = mock.Mock(stdout="antiSMASH version 8.0.0", returncode=0)
        mock_run.return_value = mock_process
        self.assertEqual(get_version("antismash"), "8.0.0")

    @mock.patch("subprocess.run")
    def test_get_version_error(self, mock_run):
        mock_run.side_effect = subprocess.SubprocessError("Command failed")
        self.assertIsNone(get_version("antismash"))

        mock_run.side_effect = FileNotFoundError("antismash not found")
        self.assertIsNone(get_version("antismash"))

    def test_parse_antismash_gbk_hybrid_evalues_backbone_and_dedup(self):
        annot_file = os.path.join(self.test_dir, "antismash.annotations.txt")
        clusters_file = os.path.join(self.test_dir, "antismash.clusters.txt")

        backbone_domains, backbone_subtype, backbone_enzymes, cluster_genes = (
            parse_antismash_gbk(
                self.sample_gbk_file,
                annotations_file=annot_file,
                clusters_file=clusters_file,
            )
        )

        # Hybrid multi-product cluster preserved
        self.assertEqual(backbone_subtype["cluster_1"], ["T1PKS", "NRPS"])

        # Isoform sharing locus_tag="gene1" deduplicated
        self.assertEqual(cluster_genes["cluster_1"], ["gene1", "gene2"])

        # Only core biosynthetic gene is classified as backbone enzyme
        self.assertEqual(backbone_enzymes["cluster_1"], ["gene1"])
        self.assertNotIn("gene2", backbone_enzymes["cluster_1"])

        # Scientific-notation E-value preserved for both sec_met_domain and NRPS_PKS
        gene1_annots = "\n".join(backbone_domains["gene1"])
        self.assertIn("PKS_KS (E-value: 1.2e-162)", gene1_annots)
        self.assertIn("PKS_KR (E-value: 7.5e-08)", gene1_annots)
        self.assertEqual(gene1_annots.count("PKS_KS"), 1)

        # SMCOG extracted for gene2
        self.assertIn("SMCOG1093: Beta-ketoacyl synthase", "\n".join(backbone_domains["gene2"]))

        # clusters.txt formatted cleanly without raw Python list repr
        with open(clusters_file, "r") as f:
            clusters_text = f.read()
        self.assertIn("#Type: T1PKS, NRPS\n", clusters_text)
        self.assertNotIn("[", clusters_text)

        _assert_valid_annotation_tsv(self, annot_file)

    def test_extract_clusters_slices_and_shifts_coordinates(self):
        # Build a GenBank record with a region starting at offset 10
        seq = b"A" * 10 + b"ATGC" * 10 + b"T" * 10
        rec = gb_io.Record(seq, name="chr1", length=len(seq), molecule_type="DNA")
        rec.features.append(
            gb_io.Feature(
                "region",
                gb_io.Range(10, 50),
                [
                    gb_io.Qualifier("region_number", "1"),
                    gb_io.Qualifier("product", "T1PKS/NRPS"),
                ],
            )
        )
        rec.features.append(
            gb_io.Feature(
                "CDS",
                gb_io.Range(15, 25),
                [gb_io.Qualifier("locus_tag", "g1")],
            )
        )
        rec.features.append(
            gb_io.Feature(
                "CDS",
                gb_io.Complement(gb_io.Join([gb_io.Range(30, 36), gb_io.Range(40, 48)])),
                [gb_io.Qualifier("locus_tag", "g2")],
            )
        )
        # Outside region; must be excluded
        rec.features.append(
            gb_io.Feature(
                "CDS",
                gb_io.Range(0, 8),
                [gb_io.Qualifier("locus_tag", "outside")],
            )
        )

        gbk_path = os.path.join(self.test_dir, "multi.gbk")
        with open(gbk_path, "wb") as fh:
            gb_io.dump(rec, fh)

        out_dir = os.path.join(self.test_dir, "extracted")
        files = extract_clusters(gbk_path, out_dir)
        self.assertEqual(len(files), 1)
        self.assertTrue(os.path.isfile(files[0]))
        self.assertNotIn("/", os.path.basename(files[0]))

        reloaded = gb_io.load(files[0])
        self.assertEqual(len(reloaded), 1)
        sub = reloaded[0]
        self.assertEqual(bytes(sub.sequence), b"ATGC" * 10)
        cds_tags = []
        for feat in sub.features:
            if feat.kind == "CDS":
                tag = [q.value for q in feat.qualifiers if q.key == "locus_tag"][0]
                cds_tags.append(tag)
                if tag == "g1":
                    self.assertEqual(feat.location.start, 5)
                    self.assertEqual(feat.location.end, 15)
                elif tag == "g2":
                    self.assertIsInstance(feat.location, gb_io.Complement)
                    self.assertEqual(feat.location.location.locations[0].start, 20)
                    self.assertEqual(feat.location.location.locations[1].end, 38)
        self.assertEqual(cds_tags, ["g1", "g2"])

    def test_antismash_to_json_consistent_type_list(self):
        # Record with no product emits ["unknown"] consistently
        no_prod_gbk = os.path.join(self.test_dir, "noprod.gbk")
        rec = gb_io.Record(b"ACGT" * 10, name="c1", length=40, molecule_type="DNA")
        rec.features.append(
            gb_io.Feature(
                "region",
                gb_io.Range(0, 40),
                [gb_io.Qualifier("region_number", "1")],
            )
        )
        with open(no_prod_gbk, "wb") as fh:
            gb_io.dump(rec, fh)

        json_file = os.path.join(self.test_dir, "output.json")
        self.assertTrue(antismash_to_json(no_prod_gbk, json_file))
        with open(json_file, "r") as f:
            data = json.load(f)
        self.assertEqual(data["clusters"]["cluster_1"]["type"], ["unknown"])

    @mock.patch("subprocess.run")
    def test_run_antismash_parent_dir_named_clusters_and_cleanup(self, mock_run):
        parent_dir = os.path.join(self.test_dir, "my_clusters_project")
        os.makedirs(parent_dir)

        def fake_run(cmd, **kwargs):
            out_dir = cmd[cmd.index("--output-dir") + 1]
            with open(os.path.join(out_dir, "genome.gbk"), "w") as out:
                out.write("//\n")
            with open(os.path.join(out_dir, "genome.region001.gbk"), "w") as out:
                out.write("//\n")
            return mock.Mock(returncode=0)

        mock_run.side_effect = fake_run
        result = run_antismash(self.sample_gbk_file, parent_dir)
        self.assertIsNotNone(result)
        self.assertTrue(result.endswith("genome.gbk"))

        before_dirs = set(os.listdir(parent_dir))
        mock_run.side_effect = FileNotFoundError("antismash missing")
        self.assertIsNone(run_antismash(self.sample_gbk_file, parent_dir))
        after_dirs = set(os.listdir(parent_dir))
        self.assertEqual(before_dirs, after_dirs)

    def test_run_antismash_cli_single_pass_json_and_exit_codes(self):
        out_dir = os.path.join(self.test_dir, "cli_out")
        args = argparse.Namespace(
            parse=self.sample_gbk_file,
            output=out_dir,
            json=True,
            extract_clusters=False,
        )
        with mock.patch(
            "funannotate2_addons.antismash.parse_antismash_gbk",
            wraps=parse_antismash_gbk,
        ) as spy_parse:
            rc = run_antismash_cli(args)

        self.assertEqual(rc, 0)
        spy_parse.assert_called_once()
        self.assertTrue(os.path.isfile(os.path.join(out_dir, "antismash.json")))

        # Error cases return exit code 1
        self.assertEqual(
            run_antismash_cli(
                argparse.Namespace(
                    parse=os.path.join(self.test_dir, "nope.gbk"),
                    output=out_dir,
                    json=False,
                    extract_clusters=False,
                )
            ),
            1,
        )
        self.assertEqual(
            run_antismash_cli(
                argparse.Namespace(
                    parse=None,
                    input=None,
                    file=None,
                    output=out_dir,
                    json=False,
                    extract_clusters=False,
                )
            ),
            1,
        )

        # Case-insensitive .GBFF extension accepted
        gbff_file = os.path.join(self.test_dir, "SAMPLE.GBFF")
        shutil.copy2(self.sample_gbk_file, gbff_file)
        with mock.patch(
            "funannotate2_addons.antismash.run_antismash",
            return_value=self.sample_gbk_file,
        ) as mock_run_as:
            rc_gbff = run_antismash_cli(
                argparse.Namespace(
                    parse=None,
                    input=None,
                    file=gbff_file,
                    output=out_dir,
                    antismash_path="antismash",
                    cpus=1,
                    taxon="fungi",
                    fullhmmer=False,
                    cassis=False,
                    clusterhmmer=False,
                    tigrfam=False,
                    asf=False,
                    cc_mibig=False,
                    cb_general=False,
                    cb_subclusters=False,
                    cb_knownclusters=False,
                    pfam2go=False,
                    rre=False,
                    smcog_trees=False,
                    tfbs=False,
                    html_description="antiSMASH results",
                    json=False,
                    extract_clusters=False,
                )
            )
        self.assertEqual(rc_gbff, 0)
        mock_run_as.assert_called_once()


@unittest.skipUnless(
    HAS_ANTISMASH_LOCAL_GBK,
    "local antiSMASH GenBank fixture not available",
)
class TestAntismashLocalFixtures(unittest.TestCase):
    def test_parse_real_antismash_genbank_fixture(self):
        backbone_domains, backbone_subtype, backbone_enzymes, cluster_genes = (
            parse_antismash_gbk(ANTISMASH_LOCAL_GBK)
        )

        self.assertEqual(len(cluster_genes), 28)
        self.assertEqual(backbone_subtype["cluster_1"], ["T1PKS"])
        self.assertEqual(backbone_subtype["cluster_28"], ["terpene"])
        self.assertEqual(len(cluster_genes["cluster_1"]), 30)
        self.assertIn("FUN2_000393", cluster_genes["cluster_1"])
        self.assertIn("FUN2_000393", backbone_enzymes["cluster_1"])
        self.assertIn("FUN2_011547", backbone_enzymes["cluster_28"])

        annotations = "\n".join(backbone_domains["FUN2_000393"])
        self.assertIn("SMCOG1093", annotations)
        self.assertIn("antiSMASH domain: itr_KS", annotations)


if __name__ == "__main__":
    unittest.main()
