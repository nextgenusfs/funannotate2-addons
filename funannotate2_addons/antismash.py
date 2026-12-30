#!/usr/bin/env python3

import argparse
import json
import logging
import os
import re
import shutil
import subprocess
import uuid

import gb_io

from .help_formatter import MyHelpFormatter
from .log import _clear_handlers, startLogging
from .utils import get_default_output_dir, get_input_file, log_command

logger = logging.getLogger(__name__)

_EVALUE_RE = re.compile(r"E-value:\s*([0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?)")
_CORE_BIOSYNTHETIC_RE = re.compile(
    r"\bbiosynthetic\s*\(\s*rule-based-clusters\s*\)", re.IGNORECASE
)
_SAFE_FILENAME_RE = re.compile(r"[^A-Za-z0-9._-]")
_GBK_EXTENSIONS = (".gbk", ".gbff", ".gb")


def get_version(antismash_path):
    """
    Get the version of antiSMASH.

    Args:
        antismash_path (str): Path to the antismash executable

    Returns:
        str: Version of antiSMASH
    """
    try:
        cmd = [antismash_path, "--version"]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
        for line in proc.stdout.split("\n"):
            if "antiSMASH" in line and "version" in line:
                return line.split("version")[1].strip()
        return None
    except (subprocess.SubprocessError, OSError) as e:
        logger.error(f"Error getting antiSMASH version: {e}")
        return None


def run_antismash(
    input_file,
    output_dir,
    antismash_path="antismash",
    cpu=1,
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
):
    """
    Run antiSMASH on a GenBank file.

    Returns:
        str: Path to the output GenBank file
    """
    if not os.path.isfile(input_file):
        logger.error(f"Input file not found: {input_file}")
        return None

    unique_id = str(uuid.uuid4())[:8]
    antismash_output_dir = os.path.join(output_dir, f"antismash_{unique_id}")

    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(antismash_output_dir, exist_ok=False)
    logger.info(f"Created unique antiSMASH output directory: {antismash_output_dir}")

    cmd = [
        antismash_path,
        input_file,
        "--output-dir",
        antismash_output_dir,
        "--cpus",
        str(cpu),
    ]

    if taxon:
        cmd.extend(["--taxon", taxon])
    cmd.extend(["--genefinding-tool", "none"])

    if fullhmmer:
        cmd.append("--fullhmmer")
    if cassis:
        cmd.append("--cassis")
    if clusterhmmer:
        cmd.append("--clusterhmmer")
    if tigrfam:
        cmd.append("--tigrfam")
    if asf:
        cmd.append("--asf")
    if cc_mibig:
        cmd.append("--cc-mibig")
    if cb_general:
        cmd.append("--cb-general")
    if cb_subclusters:
        cmd.append("--cb-subclusters")
    if cb_knownclusters:
        cmd.append("--cb-knownclusters")
    if pfam2go:
        cmd.append("--pfam2go")
    if rre:
        cmd.append("--rre")
    if smcog_trees:
        cmd.append("--smcog-trees")
    if tfbs:
        cmd.append("--tfbs")

    if html_description:
        cmd.extend(["--html-description", html_description])

    log_command(cmd)
    try:
        log_file = os.path.join(output_dir, "antismash.log")
        with open(log_file, "w") as log_fh:
            logger.info(f"Redirecting antiSMASH output to {log_file}")
            subprocess.run(cmd, check=True, stdout=log_fh, stderr=log_fh)

        gbk_files = []
        for root, _, files in os.walk(antismash_output_dir):
            for filename in files:
                lower = filename.lower()
                if lower.endswith(_GBK_EXTENSIONS) and ".region" not in lower:
                    gbk_files.append(os.path.join(root, filename))
        gbk_files.sort()

        if gbk_files:
            main_file = None
            for gbk_file in gbk_files:
                basename = os.path.basename(gbk_file).lower()
                if ".region" not in basename and "cluster" not in basename:
                    main_file = gbk_file
                    break

            result_file = main_file if main_file else gbk_files[0]
            logger.info(f"antiSMASH completed successfully: {result_file}")
            return result_file
        else:
            logger.error(
                f"antiSMASH output GenBank file not found in {antismash_output_dir}"
            )
            return None
    except (subprocess.SubprocessError, OSError) as e:
        if os.path.isdir(antismash_output_dir) and not os.listdir(antismash_output_dir):
            shutil.rmtree(antismash_output_dir, ignore_errors=True)
        logger.error(f"Error running antiSMASH: {e}")
        return None


def _qualifiers_to_dict(qualifiers):
    """
    Convert gb_io qualifiers list to dictionary format.

    Args:
        qualifiers: List of gb_io.Qualifier objects

    Returns:
        dict: Dictionary with qualifier keys and lists of values
    """
    qual_dict = {}
    for qual in qualifiers:
        qual_dict.setdefault(qual.key, []).append(qual.value)
    return qual_dict


def _location_bounds(loc):
    """Recursively compute normalized 0-based half-open (start, end) bounds for a gb_io.Location."""
    if isinstance(loc, (gb_io.Range, gb_io.Between)):
        return (min(loc.start, loc.end), max(loc.start, loc.end))
    if isinstance(loc, gb_io.Complement):
        return _location_bounds(loc.location)
    if isinstance(loc, (gb_io.Join, gb_io.Order, gb_io.Bond, gb_io.OneOf)):
        bounds = [
            b for sub in loc.locations if (b := _location_bounds(sub)) is not None
        ]
        if not bounds:
            return None
        return (min(b[0] for b in bounds), max(b[1] for b in bounds))
    if isinstance(loc, gb_io.External):
        return None
    # Fallback for unexpected location types exposing start/end
    start = getattr(loc, "start", None)
    end = getattr(loc, "end", None)
    if start is not None and end is not None:
        return (min(start, end), max(start, end))
    return None


def _shift_location(loc, offset):
    """Recursively shift a gb_io.Location by subtracting ``offset``."""
    if isinstance(loc, gb_io.Range):
        return gb_io.Range(
            loc.start - offset,
            loc.end - offset,
            before=loc.before,
            after=loc.after,
        )
    if isinstance(loc, gb_io.Between):
        return gb_io.Between(loc.start - offset, loc.end - offset)
    if isinstance(loc, gb_io.Complement):
        return gb_io.Complement(_shift_location(loc.location, offset))
    if isinstance(loc, gb_io.Join):
        return gb_io.Join([_shift_location(sub, offset) for sub in loc.locations])
    if isinstance(loc, gb_io.Order):
        return gb_io.Order([_shift_location(sub, offset) for sub in loc.locations])
    if isinstance(loc, gb_io.Bond):
        return gb_io.Bond([_shift_location(sub, offset) for sub in loc.locations])
    if isinstance(loc, gb_io.OneOf):
        return gb_io.OneOf([_shift_location(sub, offset) for sub in loc.locations])
    if isinstance(loc, gb_io.External):
        return gb_io.External(loc.accession, loc.location)
    return loc


def _extract_evalue(text):
    match = _EVALUE_RE.search(text)
    return match.group(1) if match else "unknown"


def _store_domain_info(domains_found, domain_name, source, evalue="unknown"):
    """Record domain info without clobbering a known E-value with 'unknown'."""
    if not domain_name:
        return
    existing = domains_found.get(domain_name)
    if existing is None:
        entry = {"source": source}
        if evalue != "unknown":
            entry["evalue"] = evalue
        domains_found[domain_name] = entry
        return
    if evalue != "unknown":
        existing["evalue"] = evalue
        existing["source"] = source


def _write_antismash_json(
    backbone_domains, backbone_subtype, backbone_enzymes, cluster_genes, output_file
):
    data = {
        "clusters": {},
        "backbone_domains": backbone_domains,
        "backbone_enzymes": backbone_enzymes,
    }

    for cluster_id, genes in cluster_genes.items():
        data["clusters"][cluster_id] = {
            "type": backbone_subtype.get(cluster_id, ["unknown"]),
            "genes": genes,
            "backbone_enzymes": backbone_enzymes.get(cluster_id, []),
        }

    try:
        with open(output_file, "w") as f:
            json.dump(data, f, indent=2)
        return True
    except Exception as e:
        logger.error(f"Error writing antiSMASH JSON file: {e}")
        return False


def parse_antismash_gbk(
    input_file, output_dir=None, annotations_file=None, clusters_file=None
):
    """
    Parse antiSMASH GenBank output and extract cluster information.

    Args:
        input_file (str): Path to antiSMASH GenBank output file
        output_dir (str, optional): Directory to store extracted cluster information
        annotations_file (str, optional): Path to output annotations file
        clusters_file (str, optional): Path to output clusters file

    Returns:
        tuple: (backbone_domains, backbone_subtype, backbone_enzymes, cluster_genes)
    """
    if not os.path.isfile(input_file):
        logger.error(f"Input file not found: {input_file}")
        return None, None, None, None

    if output_dir and not os.path.isdir(output_dir):
        os.makedirs(output_dir, exist_ok=True)

    backbone_domains = {}
    backbone_subtype = {}
    backbone_enzymes = {}
    cluster_genes = {}
    seen_domain_annots = {}

    try:
        counter = 1
        with open(input_file, "rb") as f:
            for record in gb_io.iter(f):
                regions = []
                cds_features = []
                for feature in record.features:
                    if feature.kind == "region":
                        regions.append(feature)
                    elif feature.kind == "CDS":
                        bounds = _location_bounds(feature.location)
                        if bounds is not None:
                            cds_features.append((bounds[0], bounds[1], feature))

                for cluster in regions:
                    cluster_quals = _qualifiers_to_dict(cluster.qualifiers)
                    if "region_number" not in cluster_quals:
                        continue

                    cluster_bounds = _location_bounds(cluster.location)
                    if cluster_bounds is None:
                        continue
                    cluster_start, cluster_end = cluster_bounds

                    cluster_id = f"cluster_{counter}"

                    if "product" in cluster_quals:
                        products = []
                        for raw_prod in cluster_quals["product"]:
                            prod = (raw_prod or "").strip()
                            if prod and prod not in products:
                                products.append(prod)
                        if products:
                            backbone_subtype[cluster_id] = products

                    cluster_genes[cluster_id] = []
                    seen_cluster_genes = set()

                    for cds_start, cds_end, feature in cds_features:
                        if not (cds_start >= cluster_start and cds_end <= cluster_end):
                            continue

                        feature_quals = _qualifiers_to_dict(feature.qualifiers)

                        gene_id = None
                        if "locus_tag" in feature_quals:
                            gene_id = feature_quals["locus_tag"][0]
                        elif "protein_id" in feature_quals:
                            gene_id = feature_quals["protein_id"][0]
                        elif "gene" in feature_quals:
                            gene_id = feature_quals["gene"][0]

                        if not gene_id:
                            continue

                        if gene_id not in seen_cluster_genes:
                            seen_cluster_genes.add(gene_id)
                            cluster_genes[cluster_id].append(gene_id)

                        annotations = []
                        domains_found = {}
                        is_backbone_enzyme = False

                        for gene_func in feature_quals.get("gene_functions", []):
                            if not gene_func:
                                continue
                            gene_func_clean = " ".join(gene_func.split())
                            gene_func_lower = gene_func_clean.lower()

                            if "smcogs" in gene_func_lower and "SMCOG" in gene_func_clean:
                                smcog_match = gene_func_clean.split("SMCOG", 1)[1]
                                if ":" in smcog_match:
                                    smcog_id = "SMCOG" + smcog_match.split(":", 1)[0]
                                    smcog_desc = smcog_match.split(":", 1)[1].strip()
                                    annotations.append(
                                        f"note\t{smcog_id}: {smcog_desc}"
                                    )

                            elif "biosynthetic" in gene_func_lower and (
                                "rule-based-clusters" in gene_func_lower
                            ):
                                if _CORE_BIOSYNTHETIC_RE.search(gene_func_clean):
                                    is_backbone_enzyme = True
                                parts = gene_func_clean.split(")")
                                if len(parts) >= 2:
                                    domain_name = parts[1].split(":")[-1].strip()
                                    _store_domain_info(
                                        domains_found, domain_name, "biosynthetic"
                                    )

                        for domain in feature_quals.get("sec_met_domain", []):
                            if not domain:
                                continue
                            domain_clean = " ".join(domain.split())
                            if "(" in domain_clean:
                                domain_name = domain_clean.split("(", 1)[0].strip()
                                domain_info = domain_clean.split("(", 1)[1].split(
                                    ")", 1
                                )[0]
                                evalue = _extract_evalue(domain_info)
                                _store_domain_info(
                                    domains_found, domain_name, "sec_met", evalue
                                )

                        for nrps_pks in feature_quals.get("NRPS_PKS", []):
                            if not nrps_pks:
                                continue
                            nrps_pks_clean = " ".join(nrps_pks.split())
                            if "Domain:" in nrps_pks_clean:
                                domain_part = nrps_pks_clean.split("Domain:", 1)[
                                    1
                                ].strip()
                                domain_name = domain_part.split("(", 1)[0].strip()
                                evalue = _extract_evalue(nrps_pks_clean)
                                _store_domain_info(
                                    domains_found, domain_name, "NRPS_PKS", evalue
                                )

                        for domain_name, info in domains_found.items():
                            if "evalue" in info and info["evalue"] != "unknown":
                                annotations.append(
                                    f"note\tantiSMASH domain: {domain_name} (E-value: {info['evalue']})"
                                )
                            else:
                                annotations.append(
                                    f"note\tantiSMASH domain: {domain_name}"
                                )

                        if annotations:
                            gene_annots = backbone_domains.setdefault(gene_id, [])
                            seen_set = seen_domain_annots.setdefault(gene_id, set())
                            for annot in annotations:
                                if annot not in seen_set:
                                    seen_set.add(annot)
                                    gene_annots.append(annot)

                        if is_backbone_enzyme:
                            enzymes = backbone_enzymes.setdefault(cluster_id, [])
                            if gene_id not in enzymes:
                                enzymes.append(gene_id)

                    counter += 1

        if annotations_file:
            with open(annotations_file, "w") as f:
                f.write("#gene_id\tannotation_type\tannotation_value\n")

                for cluster_id, genes in cluster_genes.items():
                    cluster_type = backbone_subtype.get(cluster_id, ["unknown"])
                    type_str = ",".join(cluster_type)
                    for gene_id in genes:
                        f.write(
                            f"{gene_id}\tnote\tantiSMASH: {cluster_id} [{type_str}]\n"
                        )

                for gene_id, annotations in backbone_domains.items():
                    for annotation in annotations:
                        if "\t" in annotation:
                            ann_type, ann_value = annotation.split("\t", 1)
                            f.write(f"{gene_id}\t{ann_type}\t{ann_value}\n")
                        else:
                            f.write(f"{gene_id}\tsec_met_domain\t{annotation}\n")

        if clusters_file:
            with open(clusters_file, "w") as f:
                for cluster_id, genes in cluster_genes.items():
                    cluster_types = backbone_subtype.get(cluster_id, ["unknown"])
                    backbone = ", ".join(backbone_enzymes.get(cluster_id, []))
                    f.write(f"#Cluster: {cluster_id}\n")
                    f.write(f"#Type: {', '.join(cluster_types)}\n")
                    f.write(f"#Backbone enzymes: {backbone}\n")
                    f.write(f"#Genes: {', '.join(genes)}\n\n")

        return backbone_domains, backbone_subtype, backbone_enzymes, cluster_genes

    except Exception as e:
        logger.error(f"Error parsing antiSMASH GenBank file: {e}")
        return None, None, None, None


def extract_clusters(input_file, output_dir):
    """
    Extract individual cluster GenBank files from antiSMASH output.

    Args:
        input_file (str): Path to antiSMASH GenBank output file
        output_dir (str): Directory to store extracted cluster files

    Returns:
        list: Paths to extracted cluster files
    """
    if not os.path.isfile(input_file):
        logger.error(f"Input file not found: {input_file}")
        return []

    os.makedirs(output_dir, exist_ok=True)
    cluster_files = []

    try:
        with open(input_file, "rb") as f:
            for record_idx, record in enumerate(gb_io.iter(f)):
                seq_len = len(record.sequence)
                regions = [feat for feat in record.features if feat.kind == "region"]

                for cluster in regions:
                    cluster_quals = _qualifiers_to_dict(cluster.qualifiers)
                    if "region_number" not in cluster_quals:
                        continue

                    bounds = _location_bounds(cluster.location)
                    if bounds is None:
                        continue
                    start = max(0, bounds[0])
                    end = min(seq_len, bounds[1])
                    if start >= end:
                        continue

                    region_num = cluster_quals["region_number"][0]
                    cluster_id = f"chr{record_idx + 1}_region_{region_num}"
                    if "product" in cluster_quals and cluster_quals["product"]:
                        products = [
                            p.strip() for p in cluster_quals["product"] if p and p.strip()
                        ]
                        if products:
                            cluster_id = f"{cluster_id}_{'_'.join(products)}"

                    safe_id = _SAFE_FILENAME_RE.sub("_", cluster_id)
                    subseq = record.sequence[start:end]
                    shifted_features = []
                    for feat in record.features:
                        feat_bounds = _location_bounds(feat.location)
                        if feat_bounds is None:
                            continue
                        if feat_bounds[0] >= start and feat_bounds[1] <= end:
                            shifted_features.append(
                                gb_io.Feature(
                                    feat.kind,
                                    _shift_location(feat.location, start),
                                    [q.copy() for q in feat.qualifiers],
                                )
                            )

                    cluster_record = gb_io.Record(
                        subseq,
                        name=safe_id,
                        length=len(subseq),
                        molecule_type=record.molecule_type,
                        division=record.division,
                        definition=record.definition,
                        source=record.source,
                        features=shifted_features,
                    )

                    cluster_file = os.path.join(output_dir, f"{safe_id}.gbk")
                    with open(cluster_file, "wb") as out_fh:
                        gb_io.dump(cluster_record, out_fh)
                    cluster_files.append(cluster_file)

        return cluster_files

    except Exception as e:
        logger.error(f"Error extracting clusters from antiSMASH GenBank file: {e}")
        return []


def antismash_to_json(input_file, output_file):
    """
    Convert antiSMASH cluster information to JSON format.

    Args:
        input_file (str): Path to antiSMASH GenBank output file
        output_file (str): Path to output JSON file

    Returns:
        bool: True if successful, False otherwise
    """
    backbone_domains, backbone_subtype, backbone_enzymes, cluster_genes = (
        parse_antismash_gbk(input_file)
    )

    if backbone_domains is None:
        return False

    return _write_antismash_json(
        backbone_domains, backbone_subtype, backbone_enzymes, cluster_genes, output_file
    )


def antismash_subparser(subparsers):
    """
    Add argparse subparser for antiSMASH functionality.

    Args:
        subparsers: argparse subparsers object
    """
    parser = subparsers.add_parser(
        "antismash",
        description="Run antiSMASH and parse results",
        help="Run antiSMASH and parse results",
        formatter_class=MyHelpFormatter,
    )

    input_group = parser.add_argument_group("Input/Output")
    input_group.add_argument(
        "-i",
        "--input",
        help="Path to funannotate2 predict output directory",
    )
    input_group.add_argument(
        "-f",
        "--file",
        help="Path to GenBank file (.gbk or .gbff) (alternative to --input)",
    )
    input_group.add_argument(
        "--parse",
        help="Path to pre-computed antiSMASH GenBank output file to parse (skips running antiSMASH)",
    )
    input_group.add_argument(
        "-o", "--output", help="Output directory (default: input_dir/annotate_misc)"
    )
    input_group.add_argument(
        "--antismash_path", default="antismash", help="Path to antismash executable"
    )

    antismash_group = parser.add_argument_group("antiSMASH options")
    antismash_group.add_argument(
        "--cpus", type=int, default=1, help="Number of CPU cores to use"
    )
    antismash_group.add_argument(
        "--taxon",
        default="fungi",
        choices=["bacteria", "fungi"],
        help="Taxonomy of the input genome (default: fungi)",
    )

    additional_group = parser.add_argument_group("Additional analysis")
    additional_group.add_argument(
        "--fullhmmer",
        action="store_true",
        help="Run a whole-genome HMMer analysis using Pfam profiles",
    )
    additional_group.add_argument(
        "--cassis",
        action="store_true",
        help="Motif based prediction of SM gene cluster regions",
    )
    additional_group.add_argument(
        "--clusterhmmer",
        action="store_true",
        help="Run a cluster-limited HMMer analysis using Pfam profiles",
    )
    additional_group.add_argument(
        "--tigrfam",
        action="store_true",
        help="Annotate clusters using TIGRFam profiles",
    )
    additional_group.add_argument(
        "--asf",
        action="store_true",
        help="Run active site finder analysis",
    )
    additional_group.add_argument(
        "--cc-mibig",
        action="store_true",
        help="Run a comparison against the MIBiG dataset",
    )
    additional_group.add_argument(
        "--cb-general",
        action="store_true",
        help="Compare identified clusters against a database of antiSMASH-predicted clusters",
    )
    additional_group.add_argument(
        "--cb-subclusters",
        action="store_true",
        help="Compare identified clusters against known subclusters",
    )
    additional_group.add_argument(
        "--cb-knownclusters",
        action="store_true",
        help="Compare identified clusters against known gene clusters from the MIBiG database",
    )
    additional_group.add_argument(
        "--pfam2go",
        action="store_true",
        help="Run Pfam to Gene Ontology mapping module",
    )
    additional_group.add_argument(
        "--rre",
        action="store_true",
        help="Run RREFinder precision mode on all RiPP gene clusters",
    )
    additional_group.add_argument(
        "--smcog-trees",
        action="store_true",
        dest="smcog_trees",
        help="Generate phylogenetic trees of sec. met. cluster orthologous groups",
    )
    additional_group.add_argument(
        "--tfbs",
        action="store_true",
        help="Run TFBS finder on all gene clusters",
    )

    html_group = parser.add_argument_group("HTML output")
    html_group.add_argument(
        "--html-description",
        default="antiSMASH results",
        help="Description for HTML output (HTML is always enabled)",
    )

    format_group = parser.add_argument_group("Output format")
    format_group.add_argument(
        "--json", action="store_true", help="Output cluster information in JSON format"
    )
    format_group.add_argument(
        "--extract-clusters",
        action="store_true",
        help="Extract individual cluster GenBank files",
    )

    parser.set_defaults(func=run_antismash_cli)


def _process_antismash_gbk(gbk_file, output_dir, args):
    annotations_file = os.path.join(output_dir, "antismash.annotations.txt")
    clusters_file = os.path.join(output_dir, "antismash.clusters.txt")

    backbone_domains, backbone_subtype, backbone_enzymes, cluster_genes = (
        parse_antismash_gbk(
            input_file=gbk_file,
            output_dir=output_dir,
            annotations_file=annotations_file,
            clusters_file=clusters_file,
        )
    )

    if backbone_domains is None:
        logger.error(f"Failed to parse clusters from {gbk_file}")
        return 1

    logger.info(f"Parsed {len(cluster_genes)} clusters from {gbk_file}")
    logger.info(f"Wrote annotations to {annotations_file}")
    logger.info(f"Wrote cluster information to {clusters_file}")

    if args.extract_clusters:
        clusters_dir = os.path.join(output_dir, "clusters")
        cluster_files = extract_clusters(gbk_file, clusters_dir)
        if cluster_files:
            logger.info(
                f"Extracted {len(cluster_files)} cluster files to {clusters_dir}"
            )

    if args.json:
        json_file = os.path.join(output_dir, "antismash.json")
        if _write_antismash_json(
            backbone_domains,
            backbone_subtype,
            backbone_enzymes,
            cluster_genes,
            json_file,
        ):
            logger.info(f"Wrote JSON cluster information to {json_file}")
        else:
            logger.error(f"Failed to write JSON cluster information to {json_file}")
            return 1

    return 0


def run_antismash_cli(args):
    """
    Command-line interface for running antiSMASH.

    Args:
        args: argparse arguments

    Returns:
        int: Exit status code (0 on success, 1 on failure)
    """
    if args.parse:
        if not os.path.isfile(args.parse):
            logger.error(f"Parse file not found: {args.parse}")
            return 1

        if args.output:
            output_dir = args.output
        else:
            output_dir = os.path.dirname(args.parse) or os.getcwd()

        os.makedirs(output_dir, exist_ok=True)
        logger.info(f"Parsing pre-computed antiSMASH results: {args.parse}")
        return _process_antismash_gbk(args.parse, output_dir, args)

    if not args.input and not args.file:
        logger.error("Either --input, --file, or --parse must be specified")
        return 1

    input_file = get_input_file(args, "genbank")

    if not input_file:
        logger.error("No GenBank file found")
        return 1

    if args.file:
        logger.info(f"Using GenBank file: {input_file}")
    else:
        logger.info(
            f"Using GenBank file from funannotate2 predict directory: {input_file}"
        )

    if args.output:
        output_dir = args.output
    elif args.input and not args.file:
        output_dir = get_default_output_dir(args.input)
    else:
        output_dir = os.path.dirname(args.file) or os.getcwd()

    os.makedirs(output_dir, exist_ok=True)

    if not input_file.lower().endswith(_GBK_EXTENSIONS):
        logger.error(
            f"Input file must be a GenBank file (.gbk, .gbff, or .gb): {input_file}"
        )
        return 1

    gbk_file = run_antismash(
        input_file=input_file,
        output_dir=output_dir,
        antismash_path=args.antismash_path,
        cpu=args.cpus,
        taxon=args.taxon,
        fullhmmer=args.fullhmmer,
        cassis=args.cassis,
        clusterhmmer=args.clusterhmmer,
        tigrfam=args.tigrfam,
        asf=args.asf,
        cc_mibig=args.cc_mibig,
        cb_general=args.cb_general,
        cb_subclusters=args.cb_subclusters,
        cb_knownclusters=args.cb_knownclusters,
        pfam2go=args.pfam2go,
        rre=args.rre,
        smcog_trees=args.smcog_trees,
        tfbs=args.tfbs,
        html_description=args.html_description,
    )

    if not gbk_file:
        logger.error("Failed to run antiSMASH")
        return 1

    return _process_antismash_gbk(gbk_file, output_dir, args)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run antiSMASH and parse results")
    subparsers = parser.add_subparsers(dest="command")
    antismash_subparser(subparsers)
    parsed_args = parser.parse_args()

    if parsed_args.command == "antismash":
        startLogging()
        try:
            exit_code = run_antismash_cli(parsed_args)
        finally:
            _clear_handlers(logging.getLogger("funannotate2_addons"))
        raise SystemExit(exit_code)
    else:
        parser.print_help()
