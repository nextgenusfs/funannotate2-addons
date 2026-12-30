#!/usr/bin/env python3

import argparse
import logging
import os
import sys

from . import __version__
from .antismash import antismash_subparser, run_antismash_cli
from .emapper import emapper_subparser, run_emapper_cli
from .help_formatter import MyHelpFormatter, MyParser
from .iprscan import iprscan_subparser, run_iprscan_cli
from .log import LOGGER_NAME, _clear_handlers, startLogging
from .signalp6 import run_signalp_cli, signalp_subparser


def main():
    args = parse_args(sys.argv[1:])

    rc = 0
    startLogging()
    try:
        if args.subparser_name == "emapper":
            rc = run_emapper_cli(args)
        elif args.subparser_name == "iprscan":
            rc = run_iprscan_cli(args)
        elif args.subparser_name == "antismash":
            rc = run_antismash_cli(args)
        elif args.subparser_name == "signalp6":
            rc = run_signalp_cli(args)
    finally:
        _clear_handlers(logging.getLogger(LOGGER_NAME))

    if isinstance(rc, int) and rc != 0:
        raise SystemExit(rc)


def parse_args(args):
    description = "Funannotate2-addons: eukaryotic genome annotation scripts"
    parser = MyParser(
        description=description, formatter_class=MyHelpFormatter, add_help=False
    )
    subparsers = parser.add_subparsers(title="Commands", dest="subparser_name")
    emapper_subparser(subparsers)
    iprscan_subparser(subparsers)
    antismash_subparser(subparsers)
    signalp_subparser(subparsers)

    help_args = parser.add_argument_group("Help")
    help_args.add_argument(
        "-h",
        "--help",
        action="help",
        default=argparse.SUPPRESS,
        help="Show this help message and exit",
    )
    help_args.add_argument(
        "--version",
        action="version",
        version="{} v{}".format(
            os.path.basename(os.path.dirname(os.path.realpath(__file__))), __version__
        ),
        help="show program's version number and exit",
    )

    if len(args) == 0:
        parser.print_help(file=sys.stderr)
        raise SystemExit(0)

    return parser.parse_args(args)


if __name__ == "__main__":
    main()
