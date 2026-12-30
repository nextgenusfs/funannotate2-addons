#!/usr/bin/env python3

import argparse
import json
import logging
import os
import subprocess
import xml.etree.ElementTree as ET

from .help_formatter import MyHelpFormatter
from .log import _clear_handlers, startLogging
from .utils import get_default_output_dir, get_input_file, log_command

logger = logging.getLogger(__name__)


def _new_annotation_entry():
    return {
        "interpro_domains": [],
        "go_terms": [],
        "pathways": [],
        "signatures": [],
    }


def _new_seen_sets():
    return {
        "interpro_domains": set(),
        "go_terms": set(),
        "pathways": set(),
        "signatures": set(),
    }


def _merge_annotation_entry(target, seen, source):
    for sig in source["signatures"]:
        key = sig["id"]
        if key not in seen["signatures"]:
            seen["signatures"].add(key)
            target["signatures"].append(dict(sig))

    for domain in source["interpro_domains"]:
        key = domain["id"]
        if key not in seen["interpro_domains"]:
            seen["interpro_domains"].add(key)
            target["interpro_domains"].append(dict(domain))

    for go in source["go_terms"]:
        key = go["id"]
        if key not in seen["go_terms"]:
            seen["go_terms"].add(key)
            target["go_terms"].append(dict(go))

    for pathway in source["pathways"]:
        key = (pathway["database"], pathway["id"])
        if key not in seen["pathways"]:
            seen["pathways"].add(key)
            target["pathways"].append(dict(pathway))


def _write_iprscan_annotations(output_file, annotations):
    """Write standardized 3-column funannotate2 annotations TSV for InterProScan."""
    with open(output_file, "w") as out:
        out.write("#gene_id\tannotation_type\tannotation_value\n")

        for protein_id, annot in annotations.items():
            for domain in annot["interpro_domains"]:
                out.write(f"{protein_id}\tdb_xref\tInterPro:{domain['id']}\n")
                desc = domain.get("description") or domain.get("name") or ""
                if desc and desc != "-":
                    out.write(f"{protein_id}\tnote\tInterPro:{domain['id']} {desc}\n")

            for sig in annot["signatures"]:
                desc = sig.get("description") or sig.get("name") or ""
                if desc and desc != "-":
                    out.write(f"{protein_id}\tnote\t{sig['id']} {desc}\n")
                else:
                    out.write(f"{protein_id}\tnote\t{sig['id']}\n")

            for go in annot["go_terms"]:
                out.write(f"{protein_id}\tgo_terms\t{go['id']}\n")

            for pathway in annot["pathways"]:
                if pathway.get("name"):
                    out.write(
                        f"{protein_id}\tnote\tPathway:{pathway['database']}:{pathway['id']} {pathway['name']}\n"
                    )
                else:
                    out.write(
                        f"{protein_id}\tnote\tPathway:{pathway['database']}:{pathway['id']}\n"
                    )


def _write_json(annotations, output_file):
    try:
        with open(output_file, "w") as f:
            json.dump(annotations, f, indent=2)
        return True
    except OSError as e:
        logger.error(f"Error writing JSON annotations to {output_file}: {e}")
        return False


def get_version(iprscan_path):
    """
    Get the version of InterProScan.

    Args:
        iprscan_path (str): Path to the interproscan.sh script

    Returns:
        str: Version of InterProScan
    """
    try:
        cmd = [iprscan_path, "--version"]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
        for line in proc.stdout.split("\n"):
            if "InterProScan version" in line:
                return line.split("version", 1)[1].strip()
        return None
    except (subprocess.SubprocessError, OSError) as e:
        logger.error(f"Error getting InterProScan version: {e}")
        return None


def run_iprscan(
    input_file,
    output_prefix,
    iprscan_path="interproscan.sh",
    cpu=1,
    applications=None,
    goterms=True,
    pathways=True,
    iprlookup=True,
    appl_goterms=False,
    tempdir=None,
    disable_precalc=False,
    disable_residue_annot=False,
    seqtype="p",
    mode="standalone",
    format="XML",
):
    """
    Run InterProScan on a protein FASTA file.

    Returns:
        str: Path to the output file
    """
    if not os.path.isfile(input_file):
        logger.error(f"Input file not found: {input_file}")
        return None

    output_dir = os.path.dirname(output_prefix)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    if appl_goterms:
        logger.warning(
            "Ignoring unsupported InterProScan option '-appl-goterms' (not valid in InterProScan 5)"
        )

    if not iprlookup and (goterms or pathways):
        logger.warning(
            "InterProScan automatically enables -iprlookup when -goterms or -pa is set"
        )

    output_file = f"{output_prefix}.{format.lower()}"
    cmd = [
        iprscan_path,
        "--input",
        input_file,
        "-o",
        output_file,
        "-f",
        format,
        "-cpu",
        str(cpu),
    ]

    if applications:
        cmd.extend(["-appl", ",".join(applications)])
    if goterms:
        cmd.append("-goterms")
    if pathways:
        cmd.append("-pa")
    if iprlookup:
        cmd.append("-iprlookup")
    if tempdir:
        cmd.extend(["-T", tempdir])
    if disable_precalc:
        cmd.append("-dp")
    if disable_residue_annot:
        cmd.append("-dra")
    if seqtype:
        cmd.extend(["-t", seqtype])
    if mode:
        cmd.extend(["-mode", mode])

    log_command(cmd)
    try:
        log_file = f"{output_prefix}.iprscan.log"
        with open(log_file, "w") as log_fh:
            logger.info(f"Redirecting InterProScan output to {log_file}")
            subprocess.run(cmd, check=True, stdout=log_fh, stderr=log_fh)

        if os.path.isfile(output_file):
            logger.info(f"InterProScan completed successfully: {output_file}")
            return output_file
        else:
            logger.error(f"InterProScan output file not found: {output_file}")
            return None
    except (subprocess.SubprocessError, OSError) as e:
        logger.error(f"Error running InterProScan: {e}")
        return None


def parse_iprscan_xml(input_file, output_file=None, gene_dict=None):
    """
    Stream-parse InterProScan XML output and convert to a standardized format.

    Uses ``xml.etree.ElementTree.iterparse`` so multi-gigabyte fungal XML files
    do not need to fit in memory, parses ``<matches>`` once per ``<protein>``,
    and deduplicates entries in O(1) using per-protein sets.

    Args:
        input_file (str): Path to InterProScan XML output file
        output_file (str, optional): Path to output file
        gene_dict (dict, optional): Unused; kept for backwards API compatibility

    Returns:
        dict: Dictionary of annotations keyed by protein ID
    """
    if not os.path.isfile(input_file):
        logger.error(f"Input file not found: {input_file}")
        return None

    annotations = {}
    seen_by_protein = {}
    root = None
    namespace = ""
    protein_tag = "protein"
    xref_tag = "xref"
    sequence_tag = "sequence"
    matches_tag = "matches"
    signature_tag = "signature"
    entry_tag = "entry"
    go_xref_tag = "go-xref"
    go_term_tag = "go-term"
    pathway_xref_tag = "pathway-xref"
    pathway_tag = "pathway"

    def qname(tag):
        return f"{{{namespace}}}{tag}" if namespace else tag

    try:
        context = ET.iterparse(input_file, events=("start", "end"))
        for event, elem in context:
            if event == "start":
                if root is None:
                    root = elem
                    if root.tag.startswith("{"):
                        namespace = root.tag.split("}", 1)[0].strip("{")
                    protein_tag = qname("protein")
                    xref_tag = qname("xref")
                    sequence_tag = qname("sequence")
                    matches_tag = qname("matches")
                    signature_tag = qname("signature")
                    entry_tag = qname("entry")
                    go_xref_tag = qname("go-xref")
                    go_term_tag = qname("go-term")
                    pathway_xref_tag = qname("pathway-xref")
                    pathway_tag = qname("pathway")
                continue

            if elem.tag != protein_tag:
                continue

            protein_ids = [
                xref.attrib["id"]
                for xref in elem.findall(xref_tag)
                if xref.attrib.get("id")
            ]
            if not protein_ids:
                attr_id = elem.attrib.get("id", "")
                if attr_id:
                    protein_ids = [attr_id]
            if not protein_ids:
                sequence = elem.find(sequence_tag)
                if sequence is not None and sequence.text and sequence.text.strip():
                    protein_ids = [sequence.text.strip()]

            if protein_ids:
                parsed = _new_annotation_entry()
                local_seen = _new_seen_sets()

                matches = elem.find(matches_tag)
                if matches is not None:
                    for match in matches:
                        if not match.tag.split("}")[-1].endswith("-match"):
                            continue

                        signature = match.find(signature_tag)
                        if signature is None:
                            continue

                        sig_acc = signature.attrib.get("ac", "")
                        if sig_acc and sig_acc not in local_seen["signatures"]:
                            local_seen["signatures"].add(sig_acc)
                            parsed["signatures"].append(
                                {
                                    "id": sig_acc,
                                    "name": signature.attrib.get("name", ""),
                                    "description": signature.attrib.get("desc", ""),
                                }
                            )

                        entry = signature.find(entry_tag)
                        if entry is not None:
                            entry_acc = entry.attrib.get("ac", "")
                            if (
                                entry_acc
                                and entry_acc not in local_seen["interpro_domains"]
                            ):
                                local_seen["interpro_domains"].add(entry_acc)
                                parsed["interpro_domains"].append(
                                    {
                                        "id": entry_acc,
                                        "name": entry.attrib.get("name", ""),
                                        "description": entry.attrib.get("desc", ""),
                                    }
                                )

                        go_terms = signature.findall(f".//{go_xref_tag}")
                        if not go_terms:
                            go_terms = match.findall(f".//{go_term_tag}")
                        for go_term in go_terms:
                            go_id = go_term.attrib.get("id", "")
                            if go_id and go_id not in local_seen["go_terms"]:
                                local_seen["go_terms"].add(go_id)
                                parsed["go_terms"].append(
                                    {
                                        "id": go_id,
                                        "name": go_term.attrib.get("name", ""),
                                        "category": go_term.attrib.get("category", ""),
                                    }
                                )

                        pathways = signature.findall(f".//{pathway_xref_tag}")
                        if not pathways:
                            pathways = match.findall(f".//{pathway_tag}")
                        for pathway in pathways:
                            pathway_id = pathway.attrib.get("id", "")
                            pathway_db = pathway.attrib.get("db", "")
                            pathway_key = (pathway_db, pathway_id)
                            if (
                                pathway_id
                                and pathway_key not in local_seen["pathways"]
                            ):
                                local_seen["pathways"].add(pathway_key)
                                parsed["pathways"].append(
                                    {
                                        "id": pathway_id,
                                        "name": pathway.attrib.get("name", ""),
                                        "database": pathway_db,
                                    }
                                )

                for protein_id in protein_ids:
                    target = annotations.setdefault(protein_id, _new_annotation_entry())
                    target_seen = seen_by_protein.setdefault(
                        protein_id, _new_seen_sets()
                    )
                    _merge_annotation_entry(target, target_seen, parsed)

            elem.clear()
            if root is not None:
                root.clear()

    except (ET.ParseError, OSError) as e:
        logger.error(f"Error parsing XML file: {e}")
        return None

    if output_file:
        _write_iprscan_annotations(output_file, annotations)

    return annotations


def parse_iprscan_tsv(input_file, output_file=None, gene_dict=None):
    """
    Parse InterProScan TSV output and convert to a standardized format.

    Args:
        input_file (str): Path to InterProScan TSV output file
        output_file (str, optional): Path to output file
        gene_dict (dict, optional): Unused; kept for backwards API compatibility

    Returns:
        dict: Dictionary of annotations keyed by protein ID
    """
    if not os.path.isfile(input_file):
        logger.error(f"Input file not found: {input_file}")
        return None

    annotations = {}
    seen_by_protein = {}

    try:
        with open(input_file, "r") as f:
            for line in f:
                if line.startswith("#"):
                    continue

                raw_line = line.rstrip("\r\n")
                if not raw_line.strip():
                    continue

                fields = raw_line.split("\t")
                if len(fields) < 11:
                    continue

                protein_id = fields[0].strip()
                if not protein_id:
                    continue

                analysis = fields[3].strip()
                signature_acc = fields[4].strip()
                signature_desc = fields[5].strip()

                interpro_acc = (
                    fields[11].strip()
                    if len(fields) > 11 and fields[11].strip() not in ("", "-")
                    else None
                )
                interpro_desc = (
                    fields[12].strip()
                    if len(fields) > 12 and fields[12].strip() not in ("", "-")
                    else ""
                )

                go_terms = []
                if len(fields) > 13 and fields[13].strip() not in ("", "-"):
                    go_terms = fields[13].split("|")

                pathways = []
                if len(fields) > 14 and fields[14].strip() not in ("", "-"):
                    pathways = fields[14].split("|")

                entry = annotations.setdefault(protein_id, _new_annotation_entry())
                seen = seen_by_protein.setdefault(protein_id, _new_seen_sets())

                if signature_acc and signature_acc not in seen["signatures"]:
                    seen["signatures"].add(signature_acc)
                    entry["signatures"].append(
                        {
                            "id": signature_acc,
                            "name": analysis,
                            "description": signature_desc,
                        }
                    )

                if interpro_acc and interpro_acc not in seen["interpro_domains"]:
                    seen["interpro_domains"].add(interpro_acc)
                    entry["interpro_domains"].append(
                        {"id": interpro_acc, "name": "", "description": interpro_desc}
                    )

                for go_term in go_terms:
                    go_id = go_term.split("(", 1)[0].strip()
                    if go_id and go_id not in seen["go_terms"]:
                        seen["go_terms"].add(go_id)
                        entry["go_terms"].append(
                            {"id": go_id, "name": "", "category": ""}
                        )

                for pathway in pathways:
                    pathway_parts = pathway.split(":", 1)
                    if len(pathway_parts) > 1:
                        pathway_db, pathway_id_name = pathway_parts
                        pathway_db = pathway_db.strip()
                        pathway_id, pathway_name = (
                            pathway_id_name.split(" - ", 1)
                            if " - " in pathway_id_name
                            else (pathway_id_name, "")
                        )
                        pathway_id = pathway_id.strip()
                        pathway_name = pathway_name.strip()
                        pathway_key = (pathway_db, pathway_id)

                        if pathway_id and pathway_key not in seen["pathways"]:
                            seen["pathways"].add(pathway_key)
                            entry["pathways"].append(
                                {
                                    "id": pathway_id,
                                    "name": pathway_name,
                                    "database": pathway_db,
                                }
                            )
    except OSError as e:
        logger.error(f"Error reading TSV file: {e}")
        return None

    if output_file:
        _write_iprscan_annotations(output_file, annotations)

    return annotations


def parse_iprscan(input_file, output_file=None, gene_dict=None):
    """
    Parse InterProScan output and convert to a standardized format.

    Args:
        input_file (str): Path to InterProScan output file (.xml or .tsv)
        output_file (str, optional): Path to output file
        gene_dict (dict, optional): Unused; kept for backwards API compatibility

    Returns:
        dict: Dictionary of annotations keyed by protein ID
    """
    lower = input_file.lower()
    if lower.endswith(".xml"):
        return parse_iprscan_xml(input_file, output_file, gene_dict)
    elif lower.endswith(".tsv"):
        return parse_iprscan_tsv(input_file, output_file, gene_dict)
    else:
        logger.error(f"Unsupported file format: {input_file}")
        return None


def iprscan_to_json(input_file, output_file):
    """
    Convert InterProScan annotations to JSON format.

    Args:
        input_file (str): Path to InterProScan output file
        output_file (str): Path to output JSON file

    Returns:
        bool: True if successful, False otherwise
    """
    annotations = parse_iprscan(input_file)
    if annotations is not None:
        return _write_json(annotations, output_file)
    return False


def iprscan_subparser(subparsers):
    """
    Add argparse subparser for InterProScan functionality.

    Args:
        subparsers: argparse subparsers object
    """
    parser = subparsers.add_parser(
        "iprscan",
        description="Run InterProScan and parse results",
        help="Run InterProScan and parse results",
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
        help="Path to protein FASTA file (alternative to --input)",
    )
    input_group.add_argument(
        "--parse",
        help="Path to pre-computed InterProScan output file (XML or TSV) to parse (skips running InterProScan)",
    )
    input_group.add_argument(
        "-o", "--output", help="Output directory (default: input_dir/annotate_misc)"
    )
    input_group.add_argument(
        "--iprscan_path",
        default="interproscan.sh",
        help="Path to interproscan.sh script",
    )

    iprscan_group = parser.add_argument_group("InterProScan options")
    iprscan_group.add_argument(
        "--cpus", type=int, default=1, help="Number of CPU cores to use"
    )
    iprscan_group.add_argument(
        "--applications", help="Comma-separated list of applications to run"
    )
    iprscan_group.add_argument(
        "--no-goterms",
        action="store_false",
        dest="goterms",
        help="Disable GO term lookup",
    )
    iprscan_group.add_argument(
        "--no-pathways",
        action="store_false",
        dest="pathways",
        help="Disable pathway lookup",
    )
    iprscan_group.add_argument(
        "--no-iprlookup",
        action="store_false",
        dest="iprlookup",
        help="Disable InterPro lookup (only effective with --no-goterms and --no-pathways)",
    )
    iprscan_group.add_argument("--tempdir", help="Directory for temporary files")
    iprscan_group.add_argument(
        "--disable-precalc",
        action="store_true",
        help="Disable precalculated match lookup",
    )
    iprscan_group.add_argument(
        "--disable-residue-annot",
        action="store_true",
        help="Disable residue-level annotations",
    )
    iprscan_group.add_argument(
        "--seqtype",
        default="p",
        choices=["p", "n"],
        help="Sequence type (p: protein, n: nucleotide)",
    )
    iprscan_group.add_argument(
        "--mode",
        default="standalone",
        choices=["standalone", "binary", "convert"],
        help="Mode",
    )
    iprscan_group.add_argument(
        "--format",
        default="XML",
        choices=["XML", "TSV"],
        help="Output format",
    )

    format_group = parser.add_argument_group("Output format")
    format_group.add_argument(
        "--json", action="store_true", help="Output annotations in JSON format"
    )

    parser.set_defaults(func=run_iprscan_cli)


def run_iprscan_cli(args):
    """
    Command-line interface for running InterProScan.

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
        logger.info(f"Parsing pre-computed InterProScan results: {args.parse}")

        annotations_file = os.path.join(output_dir, "iprscan.annotations.txt")
        annotations = parse_iprscan(args.parse, output_file=annotations_file)

        if annotations is None:
            logger.error(f"Failed to parse annotations from {args.parse}")
            return 1

        logger.info(f"Parsed {len(annotations)} annotations from {args.parse}")
        logger.info(f"Wrote annotations to {annotations_file}")

        if args.json:
            json_file = os.path.join(output_dir, "iprscan.json")
            if _write_json(annotations, json_file):
                logger.info(f"Wrote JSON annotations to {json_file}")
            else:
                logger.error(f"Failed to write JSON annotations to {json_file}")
                return 1

        return 0

    if not args.input and not args.file:
        logger.error("Either --input, --file, or --parse must be specified")
        return 1

    input_file = get_input_file(args, "proteins")

    if not input_file:
        logger.error("No protein FASTA file found")
        return 1

    if args.output:
        output_dir = args.output
    elif args.input and not args.file:
        output_dir = get_default_output_dir(args.input)
    else:
        output_dir = os.path.dirname(args.file) or os.getcwd()

    os.makedirs(output_dir, exist_ok=True)

    output_prefix = os.path.join(output_dir, "iprscan")
    applications = args.applications.split(",") if args.applications else None

    output_file = run_iprscan(
        input_file=input_file,
        output_prefix=output_prefix,
        iprscan_path=args.iprscan_path,
        cpu=args.cpus,
        applications=applications,
        goterms=args.goterms,
        pathways=args.pathways,
        iprlookup=args.iprlookup,
        tempdir=args.tempdir,
        disable_precalc=args.disable_precalc,
        disable_residue_annot=args.disable_residue_annot,
        seqtype=args.seqtype,
        mode=args.mode,
        format=args.format,
    )

    if not output_file:
        logger.error("Failed to run InterProScan")
        return 1

    funannotate_file = f"{output_prefix}.annotations.txt"
    annotations = parse_iprscan(output_file, output_file=funannotate_file)

    if annotations is None:
        logger.error(f"Failed to parse annotations from {output_file}")
        return 1

    logger.info(f"Parsed {len(annotations)} annotations from {output_file}")
    logger.info(f"Wrote annotations to {funannotate_file}")

    if args.json:
        json_file = os.path.join(output_dir, "iprscan.json")
        if _write_json(annotations, json_file):
            logger.info(f"Wrote JSON annotations to {json_file}")
        else:
            logger.error(f"Failed to write JSON annotations to {json_file}")
            return 1

    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run InterProScan and parse results")
    subparsers = parser.add_subparsers(dest="command")
    iprscan_subparser(subparsers)
    parsed_args = parser.parse_args()

    if parsed_args.command == "iprscan":
        startLogging()
        try:
            exit_code = run_iprscan_cli(parsed_args)
        finally:
            _clear_handlers(logging.getLogger("funannotate2_addons"))
        raise SystemExit(exit_code)
    else:
        parser.print_help()
