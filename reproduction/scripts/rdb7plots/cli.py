# -*- coding: utf-8 -*-
"""Common command-line front end for the figure scripts."""

import argparse

from .datasets import DATASETS, resolve


def parse(description, choices=None):
    """Parse ``--dataset`` / ``--outdir`` and return the resolved spec."""
    choices = choices or sorted(DATASETS)
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument(
        "--dataset",
        default="full",
        choices=choices,
        help="which benchmark to plot (default: full)",
    )
    parser.add_argument(
        "--outdir",
        default=None,
        help="override the output directory",
    )
    args = parser.parse_args()
    return resolve(args.dataset, args.outdir)
