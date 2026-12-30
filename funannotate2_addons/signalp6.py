#!/usr/bin/env python3

import argparse
import json
import logging
import os
import re
import shutil
import subprocess
import uuid

from .help_formatter import MyHelpFormatter
from .log import _clear_handlers, startLogging
from .utils import get_default_output_dir, get_input_file, log_command

logger = logging.getLogger(__name__)

_CS_TABULAR_RE = re.compile(r"CS pos:\s*(\d+-\d+)(?:\.\s*Pr:\s*([0-9.]+))?")
_CS_JSON_RE = re.compile(
    r"Cleavage site between pos\.\s*(\d+)\s+and\s+(\d+)(?:\.\s*Probability\s*([0-9.]+))?"
)


def _normalize_protein_id(raw_id):
    """Extract the first whitespace-delimited token from a FASTA/SignalP ID."""
    tokens = str(raw_id).strip().split()
    return tokens[0] if tokens else ""


def _signalp_annotation_value(prediction):
    """Format a standardized SignalP annotation value."""
    cleavage_pos = prediction.get("cleavage_site")
    if cleavage_pos and "-" in cleavage_pos:
        return f"SignalP:1-{cleavage_pos.split('-')[0]}"
    return f"SignalP:{prediction['prediction']}"


def _write_signalp_annotations(output_file, predictions):
    """Write standardized SignalP annotations."""
    with open(output_file, "w") as out:
        out.write("#gene_id\tannotation_type\tannotation_value\n")
        for protein_id, pred in predictions.items():
            if pred["has_signal_peptide"]:
                annotation = _signalp_annotation_value(pred)
                out.write(f"{protein_id}\tnote\t{annotation}\n")


def _normalize_signalp_prediction(prediction):
    """Normalize SignalP prediction labels across text and JSON outputs."""
    prediction_map = {
        "other": "OTHER",
        "sp": "SP",
        "signal peptide (sec/spi)": "SP",
        "signal peptide": "SP",
        "lipoprotein signal peptide (sec/spii)": "LIPO",
        "tat signal peptide (tat/spi)": "TAT",
        "tat lipoprotein signal peptide (tat/spii)": "TATLIPO",
        "pilin-like signal peptide (sec/spiii)": "PILIN",
        "pilin-like signal peptide": "PILIN",
    }
    normalized = prediction_map.get(str(prediction).strip().lower())
    if normalized:
        return normalized
    return str(prediction).strip().upper()


def _header_col_to_pred(col_name):
    """Map a SignalP tabular probability column header to a normalized label."""
    lower = col_name.strip().lower()
    if lower == "other":
        return "OTHER"
    if "tatlipo" in lower or "tat/spii" in lower:
        return "TATLIPO"
    if "pilin" in lower or "sec/spiii" in lower:
        return "PILIN"
    if "lipo" in lower or "sec/spii" in lower:
        return "LIPO"
    if "tat" in lower:
        return "TAT"
    if lower == "sp" or lower.startswith("sp(") or "sec/spi" in lower:
        return "SP"
    return None


def _parse_signalp6_sequence_json_entry(entry):
    """Parse a real SignalP 6 JSON SEQUENCES entry."""
    protein_id = _normalize_protein_id(entry["Name"])
    prediction = _normalize_signalp_prediction(entry["Prediction"])
    protein_types = entry.get("Protein_types", [])
    likelihoods = entry.get("Likelihood", [])

    probabilities = {}
    for label, value in zip(protein_types, likelihoods):
        probabilities[_normalize_signalp_prediction(label)] = float(value)

    parsed = {
        "prediction": prediction,
        "probability": probabilities.get(
            prediction,
            max((float(value) for value in likelihoods), default=0.0),
        ),
        "has_signal_peptide": prediction != "OTHER",
    }

    if "OTHER" in probabilities:
        parsed["other_prob"] = probabilities["OTHER"]
    if "SP" in probabilities:
        parsed["sp_prob"] = probabilities["SP"]

    cleavage_info = str(entry.get("CS_pos", "")).strip()
    if cleavage_info:
        match = _CS_JSON_RE.search(cleavage_info)
        if match:
            parsed["cleavage_site"] = f"{match.group(1)}-{match.group(2)}"
            if match.group(3):
                parsed["cleavage_prob"] = float(match.group(3))

    return protein_id, parsed


def _write_json(data, output_file):
    try:
        with open(output_file, "w") as f:
            json.dump(data, f, indent=2)
        return True
    except OSError as e:
        logger.error(f"Error writing JSON file {output_file}: {e}")
        return False


def get_version(signalp_path):
    """
    Get the version of SignalP.

    Args:
        signalp_path (str): Path to the signalp executable

    Returns:
        str: Version of SignalP
    """
    try:
        cmd = [signalp_path, "--version"]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
        for line in proc.stdout.split("\n"):
            if "SignalP" in line and "version" in line:
                return line.split("version")[1].strip()
        return None
    except (subprocess.SubprocessError, OSError) as e:
        logger.error(f"Error getting SignalP version: {e}")
        return None


def run_signalp(
    input_file,
    output_dir,
    signalp_path="signalp6",
    organism="eukarya",
    format="none",
    mode="fast",
    bsize=10,
    write_procs=8,
):
    """
    Run SignalP 6.0 on a protein FASTA file.

    Args:
        input_file (str): Path to input protein FASTA file
        output_dir (str): Directory for output files
        signalp_path (str): Path to signalp6 executable
        organism (str): Organism group (eukarya, other, euk)
        format (str): Output format (txt, png, eps, all, none)
        mode (str): Prediction mode (fast, slow, slow-sequential)
        bsize (int): Batch size for prediction
        write_procs (int): Number of parallel processes for writing output

    Returns:
        str: Path to the main output file (prediction_results.txt)
    """
    if not os.path.isfile(input_file):
        logger.error(f"Input file not found: {input_file}")
        return None

    os.makedirs(output_dir, exist_ok=True)

    cmd = [
        signalp_path,
        "--fastafile",
        input_file,
        "--output_dir",
        output_dir,
    ]

    if organism:
        cmd.extend(["--organism", organism])
    if format:
        cmd.extend(["--format", format])
    if mode:
        cmd.extend(["--mode", mode])
    if bsize:
        cmd.extend(["--bsize", str(bsize)])
    if write_procs:
        cmd.extend(["--write_procs", str(write_procs)])

    log_command(cmd)
    try:
        log_file = os.path.join(output_dir, "signalp6.log")
        with open(log_file, "w") as log_fh:
            logger.info(f"Redirecting SignalP output to {log_file}")
            subprocess.run(cmd, check=True, stdout=log_fh, stderr=log_fh)

        output_file = os.path.join(output_dir, "prediction_results.txt")

        if os.path.isfile(output_file):
            logger.info(f"SignalP completed successfully: {output_file}")
            return output_file
        else:
            logger.error(f"SignalP output file not found: {output_file}")
            return None
    except (subprocess.SubprocessError, OSError) as e:
        logger.error(f"Error running SignalP: {e}")
        return None


def parse_signalp(input_file, output_file=None, gene_dict=None):
    """
    Parse SignalP 6.0 tabular output and convert to a standardized format.

    Supports both 5-column (``eukarya``) and 9-column (``other``) layouts by
    deriving probability and cleavage-site column indices from the header line.

    Args:
        input_file (str): Path to SignalP 6.0 output file
        output_file (str, optional): Path to output file
        gene_dict (dict, optional): Unused; kept for backwards API compatibility

    Returns:
        dict: Dictionary of signal peptide predictions keyed by normalized protein ID
    """
    if not os.path.isfile(input_file):
        logger.error(f"Input file not found: {input_file}")
        return None

    predictions = {}
    prob_cols = {"OTHER": 2, "SP": 3}
    cs_col_idx = 4
    header_parsed = False

    try:
        with open(input_file, "r") as f:
            for line in f:
                if line.startswith("#"):
                    if "\t" in line:
                        header_cols = [
                            c.strip()
                            for c in line.lstrip("#").rstrip("\r\n").split("\t")
                        ]
                        if len(header_cols) >= 4 and header_cols[0].lower() == "id":
                            detected_probs = {}
                            detected_cs = None
                            for idx, col_name in enumerate(header_cols[2:], start=2):
                                lower = col_name.lower()
                                if "cs pos" in lower or "cleavage" in lower:
                                    detected_cs = idx
                                else:
                                    pred_label = _header_col_to_pred(col_name)
                                    if pred_label:
                                        detected_probs[pred_label] = idx
                            if detected_probs:
                                prob_cols = detected_probs
                                cs_col_idx = detected_cs
                                header_parsed = True
                    continue

                raw_line = line.rstrip("\r\n")
                if not raw_line.strip():
                    continue

                fields = raw_line.split("\t")
                if len(fields) < 4:
                    continue

                protein_id = _normalize_protein_id(fields[0])
                if not protein_id:
                    continue

                prediction = _normalize_signalp_prediction(fields[1])

                probabilities = {}
                for label, idx in prob_cols.items():
                    if idx < len(fields):
                        raw_val = fields[idx].strip()
                        if raw_val:
                            try:
                                probabilities[label] = float(raw_val)
                            except ValueError:
                                continue

                if not header_parsed and len(fields) >= 9:
                    # Handle headerless 9-column `--organism other` layout
                    fallback_map = {
                        "OTHER": 2,
                        "SP": 3,
                        "LIPO": 4,
                        "TAT": 5,
                        "TATLIPO": 6,
                        "PILIN": 7,
                    }
                    probabilities = {}
                    for label, idx in fallback_map.items():
                        raw_val = fields[idx].strip()
                        if raw_val:
                            try:
                                probabilities[label] = float(raw_val)
                            except ValueError:
                                continue
                    effective_cs_idx = 8
                else:
                    effective_cs_idx = cs_col_idx

                probability = probabilities.get(
                    prediction, max(probabilities.values(), default=0.0)
                )

                parsed = {
                    "prediction": prediction,
                    "probability": probability,
                    "has_signal_peptide": prediction != "OTHER",
                }
                if "OTHER" in probabilities:
                    parsed["other_prob"] = probabilities["OTHER"]
                if "SP" in probabilities:
                    parsed["sp_prob"] = probabilities["SP"]

                cs_info = ""
                if effective_cs_idx is not None and effective_cs_idx < len(fields):
                    cs_info = fields[effective_cs_idx].strip()
                elif not header_parsed and len(fields) > 4:
                    for field in reversed(fields[4:]):
                        if "CS pos:" in field:
                            cs_info = field.strip()
                            break

                if cs_info:
                    match = _CS_TABULAR_RE.search(cs_info)
                    if match:
                        parsed["cleavage_site"] = match.group(1)
                        if match.group(2):
                            try:
                                parsed["cleavage_prob"] = float(match.group(2))
                            except ValueError:
                                pass

                predictions[protein_id] = parsed

        if output_file:
            _write_signalp_annotations(output_file, predictions)

        return predictions

    except Exception as e:
        logger.error(f"Error parsing SignalP output: {e}")
        return None


def parse_signalp_json(input_file, output_file=None, gene_dict=None):
    """
    Parse SignalP 6.0 JSON output and convert to a standardized format.

    Args:
        input_file (str): Path to SignalP JSON output file
        output_file (str, optional): Path to output file
        gene_dict (dict, optional): Unused; kept for backwards API compatibility

    Returns:
        dict: Dictionary of signal peptide predictions keyed by normalized protein ID
    """
    if not os.path.isfile(input_file):
        logger.error(f"Input file not found: {input_file}")
        return None

    predictions = {}

    try:
        with open(input_file, "r") as f:
            data = json.load(f)

        if isinstance(data, list):
            entries = data
            real_signalp6_json = False
        elif isinstance(data, dict) and isinstance(data.get("SEQUENCES"), dict):
            entries = data["SEQUENCES"].values()
            real_signalp6_json = True
        else:
            raise ValueError("Unsupported SignalP JSON format")

        for entry in entries:
            if real_signalp6_json:
                protein_id, parsed = _parse_signalp6_sequence_json_entry(entry)
            else:
                protein_id = _normalize_protein_id(entry["ID"])
                prediction = _normalize_signalp_prediction(entry["PREDICTION"])
                parsed = {
                    "prediction": prediction,
                    "probability": float(entry["PROB"]),
                    "has_signal_peptide": prediction != "OTHER",
                }
                if "CS_POS" in entry and entry["CS_POS"] != "-":
                    parsed["cleavage_site"] = entry["CS_POS"]

            if protein_id:
                predictions[protein_id] = parsed

        if output_file:
            _write_signalp_annotations(output_file, predictions)

        return predictions

    except Exception as e:
        logger.error(f"Error parsing SignalP JSON output: {e}")
        return None


def signalp_to_json(input_file, output_file):
    """
    Convert SignalP predictions to JSON format.

    Args:
        input_file (str): Path to SignalP output file
        output_file (str): Path to output JSON file

    Returns:
        bool: True if successful, False otherwise
    """
    if input_file.lower().endswith(".json"):
        predictions = parse_signalp_json(input_file)
    else:
        predictions = parse_signalp(input_file)

    if predictions is not None:
        return _write_json(predictions, output_file)
    return False


def signalp_subparser(subparsers):
    """
    Add argparse subparser for SignalP 6.0 functionality.

    Args:
        subparsers: argparse subparsers object
    """
    parser = subparsers.add_parser(
        "signalp6",
        description="Run SignalP 6.0 and parse results",
        help="Run SignalP 6.0 and parse results",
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
        help="Path to pre-computed SignalP output file to parse (skips running SignalP)",
    )
    input_group.add_argument(
        "-o", "--output", help="Output directory (default: input_dir/annotate_misc)"
    )
    input_group.add_argument(
        "--signalp_path", default="signalp6", help="Path to signalp6 executable"
    )

    signalp_group = parser.add_argument_group("SignalP options")
    signalp_group.add_argument(
        "--format",
        default="none",
        choices=["txt", "png", "eps", "all", "none"],
        help="Type of single-sequence output files (none=summary only, txt=tabular, png/eps=plots)",
    )
    signalp_group.add_argument(
        "--organism",
        default="eukarya",
        choices=["eukarya", "other", "euk"],
        help="Organism group (eukarya/euk limits predictions to Sec/SPI)",
    )
    signalp_group.add_argument(
        "--mode",
        default="fast",
        choices=["fast", "slow", "slow-sequential"],
        help="Prediction mode (fast=smaller model, slow=full model)",
    )
    signalp_group.add_argument(
        "--bsize",
        type=int,
        default=10,
        help="Batch size for prediction (adjust for memory usage)",
    )
    signalp_group.add_argument(
        "--write_procs",
        type=int,
        default=8,
        help="Number of parallel processes for writing output files",
    )

    format_group = parser.add_argument_group("Output format")
    format_group.add_argument(
        "--json", action="store_true", help="Output predictions in JSON format"
    )

    parser.set_defaults(func=run_signalp_cli)


def run_signalp_cli(args):
    """
    Command-line interface for running SignalP.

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
        logger.info(f"Parsing pre-computed SignalP results: {args.parse}")

        annotations_file = os.path.join(output_dir, "signalp.annotations.txt")
        parser_fn = (
            parse_signalp_json
            if args.parse.lower().endswith(".json")
            else parse_signalp
        )
        predictions = parser_fn(args.parse, output_file=annotations_file)

        if predictions is None:
            logger.error(f"Failed to parse predictions from {args.parse}")
            return 1

        logger.info(f"Parsed {len(predictions)} predictions from {args.parse}")
        logger.info(f"Wrote annotations to {annotations_file}")

        if args.json:
            json_file = os.path.join(output_dir, "signalp.json")
            if _write_json(predictions, json_file):
                logger.info(f"Wrote JSON predictions to {json_file}")
            else:
                logger.error(f"Failed to write JSON predictions to {json_file}")
                return 1

        return 0

    if not args.input and not args.file:
        logger.error("Either --input, --file, or --parse must be specified")
        return 1

    input_file = get_input_file(args, "proteins")

    if not input_file:
        logger.error("No protein FASTA file found")
        return 1

    if not os.path.isfile(input_file):
        logger.error(f"Input file not found: {input_file}")
        return 1

    if args.output:
        output_dir = args.output
    elif args.input and not args.file:
        output_dir = get_default_output_dir(args.input)
    else:
        output_dir = os.path.dirname(args.file) or os.getcwd()

    os.makedirs(output_dir, exist_ok=True)

    output_prefix = os.path.join(output_dir, "signalp6")
    working_dir = os.path.join(output_dir, f"signalp6_{str(uuid.uuid4())[:8]}")
    os.makedirs(working_dir, exist_ok=True)

    output_file = run_signalp(
        input_file=input_file,
        output_dir=working_dir,
        signalp_path=args.signalp_path,
        organism=args.organism,
        format=args.format,
        mode=args.mode,
        bsize=args.bsize,
        write_procs=args.write_procs,
    )

    if not output_file:
        if os.path.isdir(working_dir) and not os.listdir(working_dir):
            shutil.rmtree(working_dir, ignore_errors=True)
        logger.error("Failed to run SignalP")
        return 1

    funannotate_file = f"{output_prefix}.annotations.txt"
    predictions = parse_signalp(output_file, output_file=funannotate_file)

    if predictions is None:
        logger.error(f"Failed to parse predictions from {output_file}")
        return 1

    signal_count = sum(
        1 for pred in predictions.values() if pred["has_signal_peptide"]
    )
    logger.info(f"Parsed {len(predictions)} predictions from {output_file}")
    logger.info(f"Found {signal_count} proteins with signal peptides")
    logger.info(f"Wrote annotations to {funannotate_file}")

    if args.json:
        json_file = os.path.join(output_dir, "signalp6.json")
        if _write_json(predictions, json_file):
            logger.info(f"Wrote JSON predictions to {json_file}")
        else:
            logger.error(f"Failed to write JSON predictions to {json_file}")
            return 1

    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run SignalP and parse results")
    subparsers = parser.add_subparsers(dest="command")
    signalp_subparser(subparsers)
    parsed_args = parser.parse_args()

    if parsed_args.command == "signalp6":
        startLogging()
        try:
            exit_code = run_signalp_cli(parsed_args)
        finally:
            _clear_handlers(logging.getLogger("funannotate2_addons"))
        raise SystemExit(exit_code)
    else:
        parser.print_help()
