#!/usr/bin/env python3

import argparse
import itertools
import json
import logging
import os
import re
import subprocess

from packaging import version

from .help_formatter import MyHelpFormatter
from .log import _clear_handlers, startLogging
from .utils import get_default_output_dir, get_input_file, log_command

logger = logging.getLogger(__name__)

_VERSION_LINE_RE = re.compile(r"^#+\s*emapper-(\S+)")
_GO_ID_RE = re.compile(r"GO:\d+", re.IGNORECASE)
_KNOWN_OG_PREFIXES = ("COG", "KOG", "arCOG", "ENOG")
_VALID_GENE_NAME_RE = re.compile(r"[a-zA-Z]")


def get_version(emapper_path):
    """
    Get the version of eggnog-mapper.

    Args:
        emapper_path (str): Path to the emapper.py executable

    Returns:
        str: Version of eggnog-mapper
    """
    try:
        cmd = [emapper_path, "--version"]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
        for line in proc.stdout.split("\n"):
            if line.startswith("emapper-"):
                return line.split("emapper-", 1)[1].strip()
        return None
    except (subprocess.SubprocessError, OSError) as e:
        logger.error(f"Error getting eggnog-mapper version: {e}")
        return None


def run_emapper(
    input_file,
    output_prefix,
    emapper_path="emapper.py",
    cpu=1,
    database=None,
    data_dir=None,
    temp_dir=None,
    resume=False,
    override=False,
    mode="diamond",
    tax_scope=None,
    target_orthologs=None,
    sensmode="default",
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
    query_sgcov=None,
    subject_sgcov=None,
):
    """
    Run eggnog-mapper on a protein FASTA file or existing seed orthologs table.

    Returns:
        str: Path to the annotations output file (or seed orthologs file when ``no_annot=True``)
    """
    effective_mode = "no_search" if no_search else mode

    if effective_mode != "no_search":
        if not input_file or not os.path.isfile(input_file):
            logger.error(f"Input file not found: {input_file}")
            return None
    elif input_file and not os.path.isfile(input_file):
        logger.error(f"Input file not found: {input_file}")
        return None

    output_dir = os.path.dirname(output_prefix)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    if query_sgcov is not None or subject_sgcov is not None:
        logger.warning(
            "Ignoring unsupported eggnog-mapper options query_sgcov/subject_sgcov"
        )

    cmd = [emapper_path]
    if input_file:
        cmd.extend(["-i", input_file])

    cmd.extend(["--output", output_prefix, "--cpu", str(cpu)])

    if database:
        cmd.extend(["--database", database])
    if data_dir:
        cmd.extend(["--data_dir", data_dir])
    if temp_dir:
        cmd.extend(["--temp_dir", temp_dir])
    if resume:
        cmd.append("--resume")
    if override:
        cmd.append("--override")
    if effective_mode:
        cmd.extend(["-m", effective_mode])
    if tax_scope:
        cmd.extend(["--tax_scope", tax_scope])
    if target_orthologs:
        cmd.extend(["--target_orthologs", target_orthologs])
    if sensmode and effective_mode == "diamond":
        cmd.extend(["--sensmode", sensmode])
    if no_annot:
        cmd.append("--no_annot")
    if dmnd_db:
        cmd.extend(["--dmnd_db", dmnd_db])
    if seed_orthologs:
        cmd.extend(["--annotate_hits_table", seed_orthologs])
    if report_orthologs:
        cmd.append("--report_orthologs")
    if go_evidence:
        cmd.extend(["--go_evidence", go_evidence])
    if pfam_realign is True:
        cmd.extend(["--pfam_realign", "realign"])
    elif isinstance(pfam_realign, str) and pfam_realign.lower() != "none":
        cmd.extend(["--pfam_realign", pfam_realign])
    if seed_ortholog_score is not None:
        cmd.extend(["--seed_ortholog_score", str(seed_ortholog_score)])
    if seed_ortholog_evalue is not None:
        cmd.extend(["--seed_ortholog_evalue", str(seed_ortholog_evalue)])
    if query_cover is not None:
        cmd.extend(["--query_cover", str(query_cover)])
    if subject_cover is not None:
        cmd.extend(["--subject_cover", str(subject_cover)])
    if matrix:
        cmd.extend(["--matrix", matrix])
    if gapopen is not None:
        cmd.extend(["--gapopen", str(gapopen)])
    if gapextend is not None:
        cmd.extend(["--gapextend", str(gapextend)])
    if evalue is not None:
        cmd.extend(["--evalue", str(evalue)])
    if pident is not None:
        cmd.extend(["--pident", str(pident)])

    log_command(cmd)
    try:
        log_file = f"{output_prefix}.emapper.log"
        with open(log_file, "w") as log_fh:
            logger.info(f"Redirecting eggnog-mapper output to {log_file}")
            subprocess.run(cmd, check=True, stdout=log_fh, stderr=log_fh)

        if no_annot:
            for suffix in (".emapper.seed_orthologs", ".emapper.hits"):
                candidate = f"{output_prefix}{suffix}"
                if os.path.isfile(candidate):
                    logger.info(f"eggnog-mapper completed successfully: {candidate}")
                    return candidate
            logger.error(
                f"eggnog-mapper seed orthologs/hits output not found for prefix: {output_prefix}"
            )
            return None

        annotations_file = f"{output_prefix}.emapper.annotations"
        if os.path.isfile(annotations_file):
            logger.info(f"eggnog-mapper completed successfully: {annotations_file}")
            return annotations_file
        else:
            logger.error(f"eggnog-mapper output file not found: {annotations_file}")
            return None
    except (subprocess.SubprocessError, OSError) as e:
        logger.error(f"Error running eggnog-mapper: {e}")
        return None


def _parse_version_safe(version_str):
    if not version_str:
        return None
    try:
        return version.parse(version_str)
    except version.InvalidVersion:
        logger.debug(f"Could not parse eggNOG-mapper version string: {version_str}")
        return None


def _detect_eggnog_header_and_version(input_file):
    """
    Scan the comment header block of an eggnog-mapper annotations file once to
    detect both its version string and column indices.

    Returns:
        tuple: (indices_dict, emapper_version)
    """
    indices = {
        "query": None,
        "seed_ortholog": None,
        "og": None,
        "max_annot_lvl": None,
        "gene": None,
        "cog": None,
        "desc": None,
        "go": None,
        "ec": None,
    }
    emapper_version = None
    comment_header_lines = []

    with open(input_file, "r") as f:
        for line in f:
            if not line.startswith("#"):
                break
            stripped = line.rstrip("\r\n")
            ver_match = _VERSION_LINE_RE.match(stripped)
            if ver_match and emapper_version is None:
                emapper_version = ver_match.group(1).strip()
            if "\t" in stripped and not stripped.startswith("##"):
                comment_header_lines.append(stripped)

    exact_map = {
        "query": "query",
        "query_name": "query",
        "seed_ortholog": "seed_ortholog",
        "seed_eggnog_ortholog": "seed_ortholog",
        "eggnog_ogs": "og",
        "eggnog ogs": "og",
        "max_annot_lvl": "max_annot_lvl",
        "best_tax_level": "max_annot_lvl",
        "preferred_name": "gene",
        "cog_category": "cog",
        "cog cat": "cog",
        "description": "desc",
        "eggnog free text desc.": "desc",
        "gos": "go",
        "go": "go",
        "ec": "ec",
    }

    # Exact header pass
    for raw_header in comment_header_lines:
        header = raw_header.lstrip("#").lstrip().split("\t")
        candidate = dict(indices)
        for i, col in enumerate(header):
            key = exact_map.get(col.strip().lower())
            if key is not None and candidate[key] is None:
                candidate[key] = i
        if candidate["query"] is not None:
            logger.debug(f"Found header: {header}")
            return candidate, emapper_version

    # Flexible header pass (runs even when no version comment is present)
    for raw_header in comment_header_lines:
        header = raw_header.lstrip("#").lstrip().split("\t")
        logger.debug(f"Trying alternative header: {header}")
        candidate = dict(indices)
        for i, col in enumerate(header):
            col_lower = col.strip().lower()
            if candidate["query"] is None and (
                col_lower == "query" or "query" in col_lower
            ):
                candidate["query"] = i
            elif candidate["cog"] is None and (
                "cog" in col_lower and ("category" in col_lower or "cat" in col_lower)
            ):
                candidate["cog"] = i
            elif candidate["max_annot_lvl"] is None and (
                "max_annot" in col_lower or "best_tax" in col_lower
            ):
                candidate["max_annot_lvl"] = i
            elif candidate["seed_ortholog"] is None and (
                col_lower == "seed_ortholog"
                or "seed" in col_lower
                or "ortholog" in col_lower
            ):
                candidate["seed_ortholog"] = i
            elif candidate["og"] is None and (
                "eggnog_og" in col_lower
                or "eggnog og" in col_lower
                or col_lower in ("og", "ogs")
            ):
                candidate["og"] = i
            elif candidate["gene"] is None and (
                "preferred" in col_lower or col_lower in ("gene", "gene_name", "name")
            ):
                candidate["gene"] = i
            elif candidate["desc"] is None and (
                col_lower == "description" or "desc" in col_lower
            ):
                candidate["desc"] = i
            elif candidate["go"] is None and col_lower in ("gos", "go", "go_terms"):
                candidate["go"] = i
            elif candidate["ec"] is None and (
                col_lower == "ec" or col_lower.startswith("ec_")
            ):
                candidate["ec"] = i
        if candidate["query"] is not None:
            return candidate, emapper_version

    # Headerless fallback based on version
    if indices["query"] is None and emapper_version:
        logger.warning(
            f"No header found in {input_file}, guessing based on version {emapper_version}"
        )
        ver_obj = _parse_version_safe(emapper_version)
        if ver_obj is not None and ver_obj < version.parse("2.0.0"):
            indices.update(
                {"query": 0, "seed_ortholog": 1, "og": 4, "gene": 5, "cog": 6, "desc": 7}
            )
        elif ver_obj is not None and ver_obj < version.parse("2.1.2"):
            indices.update(
                {
                    "query": 0,
                    "seed_ortholog": 1,
                    "og": 4,
                    "gene": 5,
                    "cog": 6,
                    "desc": 7,
                    "ec": 13,
                }
            )
        else:
            # eggNOG-mapper v2.1.2+ default 21-column TSV layout
            indices.update(
                {
                    "query": 0,
                    "seed_ortholog": 1,
                    "og": 4,
                    "max_annot_lvl": 5,
                    "cog": 6,
                    "desc": 7,
                    "gene": 8,
                    "go": 9,
                    "ec": 10,
                }
            )

    return indices, emapper_version


def get_eggnog_headers(input_file):
    """
    Get the column indices for different data types in eggnog-mapper output.

    Args:
        input_file (str): Path to eggnog-mapper annotations file

    Returns:
        tuple: Indices for query_name, seed_ortholog, ortholog_group, gene_name,
               COG_category, description, EC_number
    """
    indices, _ = _detect_eggnog_header_and_version(input_file)
    return (
        indices["query"],
        indices["seed_ortholog"],
        indices["og"],
        indices["gene"],
        indices["cog"],
        indices["desc"],
        indices["ec"],
    )


def _extract_nog_id(og_field, max_annot_lvl=None, prefix="ENOG50"):
    """Extract the most informative orthologous group ID without corrupting COG/KOG/ENOG prefixes."""
    if not og_field:
        return None

    entries = [part.strip() for part in og_field.split(",") if part.strip()]
    if not entries:
        return None

    selected_acc = None
    target_tax = str(max_annot_lvl).strip() if max_annot_lvl else ""

    if target_tax:
        target_taxid = target_tax.split("|", 1)[0]
        for entry in entries:
            if "@" in entry:
                acc, tax = entry.split("@", 1)
                tax_id = tax.split("|", 1)[0]
                if tax == target_tax or tax_id == target_taxid:
                    selected_acc = acc.strip()
                    break
            elif target_taxid in entry:
                selected_acc = entry.split("|", 1)[0].strip()
                break

    if not selected_acc:
        # Prefer the most specific (last) '@' entry in eggNOG_OGs
        for entry in reversed(entries):
            if "@" in entry:
                selected_acc = entry.split("@", 1)[0].strip()
                break

    if not selected_acc:
        return None

    if selected_acc.startswith(_KNOWN_OG_PREFIXES):
        return selected_acc
    return f"{prefix}{selected_acc}"


def _col(fields, idx):
    if idx is not None and idx < len(fields):
        return fields[idx]
    return None


def _write_emapper_json(annotations, output_file):
    json_output = {}
    for query, annot in annotations.items():
        json_output[query] = {
            "seed_ortholog": annot.get("seed_ortholog"),
            "eggnog_ogs": annot.get("eggnog_ogs"),
            "nog_id": annot.get("nog_id"),
            "gene_name": annot.get("gene_name"),
            "cog_category": annot.get("cog_category"),
            "description": annot.get("description"),
            "ec_number": annot.get("ec_number"),
            "go_terms": annot.get("go_terms", []),
        }

    try:
        with open(output_file, "w") as f:
            json.dump(json_output, f, indent=2)
        return True
    except OSError as e:
        logger.error(f"Error writing JSON annotations to {output_file}: {e}")
        return False


def parse_emapper_annotations(input_file, output_file=None, gene_dict=None):
    """
    Parse eggnog-mapper annotations file and convert to a standardized format.

    Args:
        input_file (str): Path to eggnog-mapper annotations file
        output_file (str, optional): Path to output file
        gene_dict (dict, optional): Dictionary of gene information

    Returns:
        dict: Dictionary of annotations keyed by gene ID
    """
    if not os.path.isfile(input_file):
        logger.error(f"Input file not found: {input_file}")
        return None

    indices, emapper_version = _detect_eggnog_header_and_version(input_file)
    query_idx = indices["query"]
    seed_ortholog_idx = indices["seed_ortholog"]
    og_idx = indices["og"]
    max_annot_lvl_idx = indices["max_annot_lvl"]
    gene_idx = indices["gene"]
    cog_idx = indices["cog"]
    desc_idx = indices["desc"]
    go_idx = indices["go"]
    ec_idx = indices["ec"]

    logger.debug(
        f"Column indices: query={query_idx}, seed_ortholog={seed_ortholog_idx}, "
        f"og={og_idx}, max_annot_lvl={max_annot_lvl_idx}, gene={gene_idx}, "
        f"cog={cog_idx}, desc={desc_idx}, go={go_idx}, ec={ec_idx}"
    )

    if query_idx is None:
        logger.error(f"Could not determine column indices for {input_file}")
        try:
            with open(input_file, "r") as f:
                first_lines = list(itertools.islice(f, 10))
                logger.debug(
                    f"First few lines of {input_file}:\n{''.join(first_lines)}"
                )
        except Exception as e:
            logger.debug(f"Error reading file for debugging: {e}")
        return None

    logger.debug(f"Detected eggNOG-mapper version: {emapper_version}")
    ver_obj = _parse_version_safe(emapper_version)
    version_lt_2 = ver_obj is not None and ver_obj < version.parse("2.0.0")
    logger.debug(f"Version < 2.0.0: {version_lt_2}")

    annotations = {}
    line_count = 0
    parsed_count = 0
    error_count = 0

    with open(input_file, "r") as f:
        for line_num, line in enumerate(f, 1):
            line_count += 1

            if line.startswith("#"):
                continue

            raw_line = line.rstrip("\r\n")
            if not raw_line.strip():
                continue

            try:
                fields = ["" if x == "-" else x for x in raw_line.split("\t")]

                if parsed_count < 3:
                    logger.debug(f"Line {line_num}: {fields}")

                if query_idx >= len(fields):
                    logger.debug(
                        f"Line {line_num} has {len(fields)} fields, missing query column {query_idx}"
                    )
                    error_count += 1
                    continue

                query = fields[query_idx].strip()
                if not query:
                    logger.debug(f"Line {line_num}: Invalid query ID: {query!r}")
                    error_count += 1
                    continue

                if query in annotations:
                    continue

                seed_ortholog = _col(fields, seed_ortholog_idx)
                og_field = _col(fields, og_idx)
                max_annot_lvl = _col(fields, max_annot_lvl_idx)
                gene_name = _col(fields, gene_idx)
                cog_category = _col(fields, cog_idx)
                description = _col(fields, desc_idx)
                go_field = _col(fields, go_idx)
                ec_field = _col(fields, ec_idx)

                if version_lt_2:
                    ec_number = None
                elif ec_field:
                    ec_items = []
                    for ec_item in ec_field.split(","):
                        ec_clean = ec_item.strip()
                        if ec_clean and ec_clean != "-" and ec_clean not in ec_items:
                            ec_items.append(ec_clean)
                    ec_number = ",".join(ec_items) if ec_items else None
                else:
                    ec_number = None

                go_terms = []
                if go_field:
                    for raw_go in go_field.split(","):
                        match = _GO_ID_RE.search(raw_go)
                        if match:
                            go_id = match.group(0).upper()
                            if go_id not in go_terms:
                                go_terms.append(go_id)

                nog_id = _extract_nog_id(og_field, max_annot_lvl=max_annot_lvl)

                formatted_cog = None
                if cog_category:
                    cog_clean = cog_category.replace(" ", "")
                    if len(cog_clean) > 1:
                        formatted_cog = ",".join(list(cog_clean))
                    elif cog_clean:
                        formatted_cog = cog_clean

                annotations[query] = {
                    "seed_ortholog": seed_ortholog,
                    "eggnog_ogs": og_field,
                    "nog_id": nog_id,
                    "gene_name": gene_name,
                    "cog_category": formatted_cog,
                    "description": description,
                    "ec_number": ec_number,
                    "go_terms": go_terms,
                }
                parsed_count += 1

                if gene_dict is not None and gene_name and description:
                    if (
                        "_" not in gene_name
                        and "." not in gene_name
                        and _VALID_GENE_NAME_RE.search(gene_name)
                        and len(gene_name) > 2
                    ):
                        gene_dict.setdefault(query, []).append(
                            {
                                "name": gene_name,
                                "product": description,
                                "source": "EggNog-Mapper",
                            }
                        )

            except Exception as e:
                logger.debug(f"Error processing line {line_num}: {e}")
                error_count += 1

    logger.info(
        f"Processed {line_count} lines, parsed {parsed_count} annotations, encountered {error_count} errors"
    )

    if output_file:
        with open(output_file, "w") as out:
            out.write("#gene_id\tannotation_type\tannotation_value\n")

            for query, annot in annotations.items():
                if annot["gene_name"]:
                    out.write(f"{query}\tname\t{annot['gene_name']}\n")

                if annot["description"]:
                    out.write(f"{query}\tnote\t{annot['description']}\n")

                if annot["cog_category"]:
                    out.write(f"{query}\tnote\tCOG:{annot['cog_category']}\n")

                if annot["nog_id"]:
                    out.write(f"{query}\tnote\tEggNog:{annot['nog_id']}\n")
                elif annot["eggnog_ogs"]:
                    out.write(f"{query}\tnote\teggNOG:{annot['eggnog_ogs']}\n")

                if annot["ec_number"]:
                    for ec in annot["ec_number"].split(","):
                        ec_clean = ec.strip()
                        if ec_clean:
                            out.write(f"{query}\tEC_number\t{ec_clean}\n")

                for go_id in annot["go_terms"]:
                    out.write(f"{query}\tgo_terms\t{go_id}\n")

    return annotations


def emapper_to_json(input_file, output_file):
    """
    Convert eggnog-mapper annotations to JSON format.

    Args:
        input_file (str): Path to eggnog-mapper annotations file
        output_file (str): Path to output JSON file

    Returns:
        bool: True if successful, False otherwise
    """
    annotations = parse_emapper_annotations(input_file)
    if annotations is not None:
        return _write_emapper_json(annotations, output_file)
    return False


def emapper_subparser(subparsers):
    """
    Add argparse subparser for eggnog-mapper functionality.

    Args:
        subparsers: argparse subparsers object
    """
    parser = subparsers.add_parser(
        "emapper",
        description="Run eggnog-mapper and parse results",
        help="Run eggnog-mapper and parse results",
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
        help="Path to pre-computed eggNOG-mapper annotations file to parse (skips running eggnog-mapper)",
    )
    input_group.add_argument(
        "-o", "--output", help="Output directory (default: input_dir/annotate_misc)"
    )
    input_group.add_argument(
        "--emapper_path", default="emapper.py", help="Path to emapper.py executable"
    )

    emapper_group = parser.add_argument_group("EggNOG-mapper options")
    emapper_group.add_argument(
        "--cpus", type=int, default=1, help="Number of CPU cores to use"
    )
    emapper_group.add_argument(
        "--database", help="Specify the target database for sequence searches"
    )
    emapper_group.add_argument(
        "--data_dir", help="Directory with eggnog-mapper databases"
    )
    emapper_group.add_argument("--temp_dir", help="Where temporary files are created")
    emapper_group.add_argument(
        "--resume", action="store_true", help="Continue previous run"
    )
    emapper_group.add_argument(
        "--override", action="store_true", help="Override existing output files"
    )
    emapper_group.add_argument(
        "--mode",
        default="diamond",
        choices=["diamond", "hmmer", "mmseqs", "no_search"],
        help="Search mode",
    )
    emapper_group.add_argument(
        "--tax_scope", default="auto", help="Taxonomic scope for orthology assignment"
    )
    emapper_group.add_argument(
        "--target_orthologs",
        default="all",
        choices=["one2one", "many2one", "one2many", "many2many", "all"],
        help="Type of orthologs to use for functional transfer",
    )
    emapper_group.add_argument(
        "--sensmode",
        default="sensitive",
        choices=[
            "default",
            "fast",
            "mid-sensitive",
            "sensitive",
            "more-sensitive",
            "very-sensitive",
            "ultra-sensitive",
        ],
        help="Diamond sensitivity mode",
    )
    emapper_group.add_argument(
        "--no_annot",
        action="store_true",
        help="Skip functional annotation, reporting only orthologs",
    )
    emapper_group.add_argument(
        "--no_search",
        action="store_true",
        help="Skip sequence search, use existing hits file (maps to -m no_search)",
    )
    emapper_group.add_argument("--dmnd_db", help="Path to diamond database")
    emapper_group.add_argument(
        "--seed_orthologs",
        help="Path to seed orthologs file (maps to --annotate_hits_table)",
    )
    emapper_group.add_argument(
        "--report_orthologs",
        action="store_true",
        help="Include NOG alignments in output",
    )
    emapper_group.add_argument("--go_evidence", help="Filter GO terms by evidence")
    emapper_group.add_argument(
        "--pfam_realign",
        choices=["none", "realign", "denovo"],
        default=None,
        help="Realign PFAM domains (none, realign, or denovo)",
    )

    advanced_group = parser.add_argument_group("Advanced options")
    advanced_group.add_argument(
        "--seed_ortholog_score", type=float, help="Min score for seed orthologs"
    )
    advanced_group.add_argument(
        "--seed_ortholog_evalue", type=float, help="Max E-value for seed orthologs"
    )
    advanced_group.add_argument("--query_cover", type=float, help="Min query coverage")
    advanced_group.add_argument(
        "--subject_cover", type=float, help="Min subject coverage"
    )
    advanced_group.add_argument("--matrix", help="Scoring matrix")
    advanced_group.add_argument("--gapopen", type=int, help="Gap open penalty")
    advanced_group.add_argument("--gapextend", type=int, help="Gap extend penalty")
    advanced_group.add_argument("--evalue", type=float, help="Max E-value")
    advanced_group.add_argument("--pident", type=float, help="Min percent identity")

    format_group = parser.add_argument_group("Output format")
    format_group.add_argument(
        "--json", action="store_true", help="Output annotations in JSON format"
    )

    parser.set_defaults(func=run_emapper_cli)


def run_emapper_cli(args):
    """
    Command-line interface for running eggnog-mapper.

    Args:
        args: argparse arguments

    Returns:
        int: Exit status code (0 on success, 1 on failure)
    """
    if not args.input and not args.file and not args.parse:
        logger.error("Either --input, --file, or --parse must be specified")
        return 1

    if args.parse:
        if not os.path.isfile(args.parse):
            logger.error(f"Annotations file not found: {args.parse}")
            return 1

        if args.output:
            output_dir = args.output
        else:
            output_dir = os.path.dirname(args.parse) or os.getcwd()

        os.makedirs(output_dir, exist_ok=True)

        base_name = os.path.basename(args.parse)
        if base_name.endswith(".emapper.annotations"):
            prefix = base_name[: -len(".emapper.annotations")]
        else:
            prefix = os.path.splitext(base_name)[0]

        output_prefix = os.path.join(output_dir, prefix)
        log_file = f"{output_prefix}.log"
        log = startLogging(logfile=log_file)

        log.info(f"Parsing pre-calculated annotations file: {args.parse}")

        funannotate_file = f"{output_prefix}.annotations.txt"
        annotations = parse_emapper_annotations(
            args.parse, output_file=funannotate_file
        )

        if annotations is None:
            log.error(f"Failed to parse annotations from {args.parse}")
            return 1

        log.info(f"Parsed {len(annotations)} annotations from {args.parse}")
        log.info(f"Wrote annotations to {funannotate_file}")

        if args.json:
            json_file = os.path.join(output_dir, f"{prefix}.json")
            if _write_emapper_json(annotations, json_file):
                log.info(f"Wrote JSON annotations to {json_file}")
            else:
                log.error(f"Failed to write JSON annotations to {json_file}")
                return 1

        return 0

    no_search = bool(getattr(args, "no_search", False)) or (
        getattr(args, "mode", None) == "no_search"
    )
    input_file = get_input_file(args, "proteins") if not no_search else None

    if not no_search and not input_file:
        logger.error("No protein FASTA file found")
        return 1

    if args.output:
        output_dir = args.output
    elif args.input and not args.file:
        output_dir = get_default_output_dir(args.input)
    elif args.file:
        output_dir = os.path.dirname(args.file) or os.getcwd()
    elif getattr(args, "seed_orthologs", None):
        output_dir = os.path.dirname(args.seed_orthologs) or os.getcwd()
    else:
        output_dir = os.getcwd()

    os.makedirs(output_dir, exist_ok=True)

    output_prefix = os.path.join(output_dir, "emapper")
    log_file = f"{output_prefix}.log"
    log = startLogging(logfile=log_file)

    log.info(f"Setting up eggnog-mapper run with input file: {input_file}")

    annotations_file = run_emapper(
        input_file=input_file,
        output_prefix=output_prefix,
        emapper_path=args.emapper_path,
        cpu=args.cpus,
        database=args.database,
        data_dir=args.data_dir,
        temp_dir=args.temp_dir,
        resume=args.resume,
        override=args.override,
        mode=args.mode,
        tax_scope=args.tax_scope,
        target_orthologs=args.target_orthologs,
        sensmode=args.sensmode,
        no_annot=args.no_annot,
        no_search=args.no_search,
        dmnd_db=args.dmnd_db,
        seed_orthologs=args.seed_orthologs,
        report_orthologs=args.report_orthologs,
        go_evidence=args.go_evidence,
        pfam_realign=args.pfam_realign,
        seed_ortholog_score=args.seed_ortholog_score,
        seed_ortholog_evalue=args.seed_ortholog_evalue,
        query_cover=args.query_cover,
        subject_cover=args.subject_cover,
        matrix=args.matrix,
        gapopen=args.gapopen,
        gapextend=args.gapextend,
        evalue=args.evalue,
        pident=args.pident,
    )

    if not annotations_file:
        log.error("Failed to run eggnog-mapper")
        return 1

    if args.no_annot:
        log.info(f"Completed --no_annot run: {annotations_file}")
        return 0

    funannotate_file = f"{output_prefix}.annotations.txt"
    annotations = parse_emapper_annotations(
        annotations_file, output_file=funannotate_file
    )

    if annotations is None:
        log.error(f"Failed to parse annotations from {annotations_file}")
        return 1

    log.info(f"Parsed {len(annotations)} annotations from {annotations_file}")
    log.info(f"Wrote annotations to {funannotate_file}")

    if args.json:
        json_file = os.path.join(output_dir, "emapper.json")
        if _write_emapper_json(annotations, json_file):
            log.info(f"Wrote JSON annotations to {json_file}")
        else:
            log.error(f"Failed to write JSON annotations to {json_file}")
            return 1

    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run eggnog-mapper and parse results")
    subparsers = parser.add_subparsers(dest="command")
    emapper_subparser(subparsers)
    parsed_args = parser.parse_args()

    if parsed_args.command == "emapper":
        startLogging()
        try:
            exit_code = run_emapper_cli(parsed_args)
        finally:
            _clear_handlers(logging.getLogger("funannotate2_addons"))
        raise SystemExit(exit_code)
    else:
        parser.print_help()
