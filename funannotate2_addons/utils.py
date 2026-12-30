#!/usr/bin/env python3

import logging
import os
import re
import shlex
from typing import List, Union

# Set up logger
logger = logging.getLogger(__name__)

_NON_GENOME_FASTA_SUFFIXES = (
    ".proteins.fa",
    ".proteins.fasta",
    ".transcripts.fa",
    ".transcripts.fasta",
    ".cds-transcripts.fa",
    ".cds-transcripts.fasta",
    ".mrna-transcripts.fa",
    ".mrna-transcripts.fasta",
)


def log_command(cmd: Union[List[str], str]) -> None:
    """
    Log a command to the terminal using the logger.

    Args:
        cmd: The command to log, either as a list of arguments or a string.
    """
    if isinstance(cmd, list):
        formatted_cmd = " ".join(shlex.quote(str(arg)) for arg in cmd)
    else:
        formatted_cmd = str(cmd)

    logger.info(f"Executing command: {formatted_cmd}")


def _scan_predict_results_dir(predict_results):
    """Scan a predict_results directory once and collect recognized output files."""
    results = {}
    if not os.path.isdir(predict_results):
        return results

    entries = sorted(os.listdir(predict_results))
    protein_files = []
    gbk_files = []
    gff_files = []
    transcript_files = []
    scaffold_genome_files = []
    generic_genome_files = []

    for filename in entries:
        lower = filename.lower()
        if lower.endswith((".proteins.fa", ".proteins.fasta")):
            protein_files.append(filename)
        elif lower.endswith((".gbk", ".gbff", ".gb")):
            gbk_files.append(filename)
        elif lower.endswith((".gff3", ".gff")):
            gff_files.append(filename)
        elif lower.endswith((".transcripts.fa", ".transcripts.fasta")):
            transcript_files.append(filename)
        elif lower.endswith((".scaffolds.fa", ".scaffolds.fasta")):
            scaffold_genome_files.append(filename)
        elif lower.endswith((".fasta", ".fa")) and not lower.endswith(
            _NON_GENOME_FASTA_SUFFIXES
        ):
            generic_genome_files.append(filename)

    if protein_files:
        results["proteins"] = os.path.join(predict_results, protein_files[0])
    if gbk_files:
        results["genbank"] = os.path.join(predict_results, gbk_files[0])
    if gff_files:
        results["gff3"] = os.path.join(predict_results, gff_files[0])
    if transcript_files:
        results["transcripts"] = os.path.join(predict_results, transcript_files[0])

    genome_files = scaffold_genome_files or generic_genome_files
    if genome_files:
        results["genome"] = os.path.join(predict_results, genome_files[0])

    return results


def find_funannotate_predict_results(input_dir):
    """
    Find funannotate2 predict results in the given directory.

    Args:
        input_dir (str): Path to funannotate2 output directory

    Returns:
        dict: Dictionary with paths to relevant files
    """
    if not input_dir:
        return {}

    norm_dir = os.path.normpath(input_dir)
    if not os.path.isdir(norm_dir):
        logger.error(f"Input directory not found: {input_dir}")
        return {}

    predict_results = os.path.join(norm_dir, "predict_results")
    if not os.path.isdir(predict_results):
        logger.error(f"predict_results directory not found in {input_dir}")
        return {}

    results = _scan_predict_results_dir(predict_results)

    if "proteins" not in results:
        logger.warning("Protein FASTA file not found in predict_results")

    return results


def parse_gff3_for_transcript_ids(gff3_file):
    """
    Parse GFF3 file to extract transcript IDs and their corresponding protein IDs.

    Args:
        gff3_file (str): Path to GFF3 file

    Returns:
        dict: Dictionary mapping protein IDs to transcript IDs
    """
    protein_to_transcript = {}

    if not os.path.isfile(gff3_file):
        logger.error(f"GFF3 file not found: {gff3_file}")
        return protein_to_transcript

    try:
        with open(gff3_file, "r") as f:
            current_mrna_id = None

            for line in f:
                if line.startswith("#") or not line.strip():
                    continue

                fields = line.rstrip("\r\n").split("\t")
                if len(fields) < 9:
                    continue

                feature_type = fields[2]
                attributes = fields[8]

                if feature_type == "mRNA":
                    id_match = re.search(r"(?:^|;)ID=([^;]+)", attributes)
                    if id_match:
                        current_mrna_id = id_match.group(1)

                elif feature_type == "CDS":
                    protein_id_match = re.search(
                        r"(?:^|;)protein_id=([^;]+)", attributes
                    )
                    if protein_id_match:
                        protein_id = protein_id_match.group(1)
                        parent_match = re.search(
                            r"(?:^|;)Parent=([^;]+)", attributes
                        )
                        if parent_match:
                            parents = [
                                p.strip()
                                for p in parent_match.group(1).split(",")
                                if p.strip()
                            ]
                            if parents:
                                protein_to_transcript[protein_id] = parents[0]
                                continue
                        if current_mrna_id:
                            protein_to_transcript[protein_id] = current_mrna_id

    except Exception as e:
        logger.error(f"Error parsing GFF3 file: {e}")

    return protein_to_transcript


def get_default_output_dir(input_dir):
    """
    Get the default output directory for funannotate2-addons.

    Args:
        input_dir (str): Path to funannotate2 predict output directory

    Returns:
        str: Path to default output directory
    """
    norm_dir = os.path.normpath(input_dir)
    if os.path.basename(norm_dir) == "predict_results":
        base_dir = os.path.dirname(norm_dir) or "."
    else:
        base_dir = norm_dir

    output_dir = os.path.join(base_dir, "annotate_misc")
    os.makedirs(output_dir, exist_ok=True)

    return output_dir


def write_standardized_output(annotations, output_file, protein_to_transcript=None):
    """
    Write annotations to a standardized 3-column TSV file.

    Args:
        annotations (dict): Dictionary of annotations
        output_file (str): Path to output file
        protein_to_transcript (dict, optional): Dictionary mapping protein IDs to transcript IDs

    Returns:
        bool: True if successful, False otherwise
    """
    try:
        with open(output_file, "w") as out:
            out.write("#gene_id\tannotation_type\tannotation_value\n")

            for entity_id, annot in annotations.items():
                if protein_to_transcript and entity_id in protein_to_transcript:
                    entity_id = protein_to_transcript[entity_id]

                if isinstance(annot, dict):
                    if annot.get("gene_name"):
                        out.write(f"{entity_id}\tname\t{annot['gene_name']}\n")

                    if annot.get("description"):
                        out.write(f"{entity_id}\tnote\t{annot['description']}\n")

                    if annot.get("cog_category"):
                        out.write(f"{entity_id}\tnote\tCOG:{annot['cog_category']}\n")

                    if annot.get("nog_id"):
                        out.write(f"{entity_id}\tnote\tEggNog:{annot['nog_id']}\n")
                    elif annot.get("eggnog_ogs"):
                        out.write(f"{entity_id}\tnote\teggNOG:{annot['eggnog_ogs']}\n")

                    if annot.get("ec_number"):
                        for ec in annot["ec_number"].split(","):
                            ec_val = ec.strip()
                            if ec_val:
                                out.write(f"{entity_id}\tEC_number\t{ec_val}\n")

                    if "interpro_domains" in annot:
                        for domain in annot["interpro_domains"]:
                            out.write(f"{entity_id}\tdb_xref\tInterPro:{domain['id']}\n")
                            desc = (
                                domain.get("description")
                                or domain.get("name")
                                or ""
                            )
                            if desc and desc != "-":
                                out.write(
                                    f"{entity_id}\tnote\tInterPro:{domain['id']} {desc}\n"
                                )

                    if "signatures" in annot:
                        for sig in annot["signatures"]:
                            desc = sig.get("description") or sig.get("name") or ""
                            if desc and desc != "-":
                                out.write(f"{entity_id}\tnote\t{sig['id']} {desc}\n")
                            else:
                                out.write(f"{entity_id}\tnote\t{sig['id']}\n")

                    if "go_terms" in annot:
                        for go in annot["go_terms"]:
                            out.write(f"{entity_id}\tgo_terms\t{go['id']}\n")

                    if "pathways" in annot:
                        for pathway in annot["pathways"]:
                            name = pathway.get("name", "")
                            if name:
                                out.write(
                                    f"{entity_id}\tnote\tPathway:{pathway['database']}:{pathway['id']} {name}\n"
                                )
                            else:
                                out.write(
                                    f"{entity_id}\tnote\tPathway:{pathway['database']}:{pathway['id']}\n"
                                )

                    if "prediction" in annot and annot.get("has_signal_peptide", False):
                        cleavage_pos = annot.get("cleavage_site")
                        if cleavage_pos and "-" in cleavage_pos:
                            annotation = f"SignalP:1-{cleavage_pos.split('-')[0]}"
                        else:
                            annotation = f"SignalP:{annot['prediction']}"
                        out.write(f"{entity_id}\tnote\t{annotation}\n")

                elif isinstance(annot, list):
                    for item in annot:
                        if isinstance(item, dict):
                            if "type" in item and "value" in item:
                                out.write(
                                    f"{entity_id}\t{item['type']}\t{item['value']}\n"
                                )
                        else:
                            out.write(f"{entity_id}\tnote\t{item}\n")

                elif isinstance(annot, str):
                    out.write(f"{entity_id}\tnote\t{annot}\n")

        return True

    except Exception as e:
        logger.error(f"Error writing standardized output: {e}")
        return False


def parse_funannotate_predict_dir(input_dir):
    """
    Parse funannotate2 predict output directory and return paths to relevant files.

    Args:
        input_dir (str): Path to funannotate2 output directory or predict_results directory

    Returns:
        dict: Dictionary with paths to relevant files
    """
    if not input_dir:
        return {}

    norm_dir = os.path.normpath(input_dir)
    if os.path.basename(norm_dir) == "predict_results" and os.path.isdir(norm_dir):
        return _scan_predict_results_dir(norm_dir)

    return find_funannotate_predict_results(norm_dir)


def get_input_file(args, file_type):
    """
    Get input file from either direct file input or funannotate2 predict directory.

    Args:
        args: argparse arguments
        file_type (str): Type of file to get ('proteins', 'genbank', 'gff3', 'genome', 'transcripts')

    Returns:
        str: Path to input file
    """
    has_file = bool(getattr(args, "file", None))
    has_input = bool(getattr(args, "input", None))
    if has_file and has_input:
        logger.warning(
            "Both --file and --input were specified; using --file (%s)", args.file
        )
    if has_file:
        return args.file

    if has_input:
        predict_files = parse_funannotate_predict_dir(args.input)
        if file_type in predict_files:
            return predict_files[file_type]

    return None
