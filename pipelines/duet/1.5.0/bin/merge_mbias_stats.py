#!/usr/bin/env python
#
# Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
#

import argparse
from pathlib import Path
from collections import defaultdict
from dataclasses import dataclass, field
from enum import IntEnum
import logging

import pandas as pd
import numpy as np
import pickle
import math
import os
import csv

LOGGER = logging.getLogger(__file__)


@dataclass
class MbiasHeaders:
    pos_header: str
    mod_header: str
    non_mod_header: str
    perc_mod_header: str
    cov_header: str
    perc_mod_norm_header: str

    def __init__(self, mod):
        self.pos_header = "pos"
        self.mod_header = f"{mod}"
        self.non_mod_header = f"non-{mod}"
        self.perc_mod_header = f"perc_{mod}"
        self.cov_header = "coverage"
        self.perc_mod_norm_header = f"{self.perc_mod_header}_norm"


def run():
    """
    main function
    parameters:
        modifications: list[str] - list of modifications we are analysing
        input-files: list[path] - list of temporary file paths(.pkl) generated in epiquant/mbias.py
        outdir : path - output directory
        output_prefix : string - prefix of bam
    """
    parser = argparse.ArgumentParser()
    parser.add_argument("-m", "--modifications", required=True, nargs="+")
    parser.add_argument("-i", "--input-files", required=True, nargs="+")
    parser.add_argument("-o", "--outdir", default=".", required=True)
    parser.add_argument("-p", "--output-prefix", default=".", required=True)

    # Parse args
    args = parser.parse_args()

    wrmsd_output_path = (
        Path(args.outdir) / f"{args.output_prefix}_mod_mbias_weighted_rmsd.tsv"
    )

    for mod in args.modifications:
        mbias_output_path = Path(args.outdir) / f"{args.output_prefix}.{mod}_mbias.tsv"
        mod_paths = [p for p in args.input_files if f"dedup.{mod}_mbias.pkl" in p]
        LOGGER.info(f"merging {mod} mbias files;\n{mod_paths}")

        mod_count, unmod_count, c_count = _merge_tmp_mbias(mod, mod_paths)
        mod_wrmsd = _mbias_output(
            mod_count, unmod_count, c_count, mod, mbias_output_path
        )
        # output new file if it doesn't already exist, append if file exists
        _wrmsd_output(mod, mod_wrmsd, wrmsd_output_path)


def _merge_tmp_mbias(mod, mod_paths):
    def increment_dict(dict, all_pos, all_values):
        for i, v in zip(all_pos, all_values):
            dict[i] += v

    h = MbiasHeaders(mod)
    comb_mod_count = defaultdict(int)
    comb_unmod_count = defaultdict(int)
    comb_c_count = defaultdict(int)

    for path in mod_paths:
        with open(path, "rb") as f:
            mbias_dict = pickle.load(f)
            mbias = pd.DataFrame(mbias_dict)
            if mod not in mbias.columns:
                raise ValueError(f"mod {mod} counts not in mbias file: {path}")
            if mbias.shape[0] < 1:
                LOGGER.warning(f"Skipping empty mbias file: {path}")
                continue
            increment_dict(
                comb_mod_count, mbias.loc[:, h.pos_header], mbias.loc[:, h.mod_header]
            )
            increment_dict(
                comb_unmod_count,
                mbias.loc[:, h.pos_header],
                mbias.loc[:, h.non_mod_header],
            )
            increment_dict(
                comb_c_count, mbias.loc[:, h.pos_header], mbias.loc[:, h.cov_header]
            )

    return comb_mod_count, comb_unmod_count, comb_c_count


def _mean_squared_error(data_series):
    mse = np.square(np.subtract(data_series, data_series.mean())).mean()
    return math.sqrt(mse)


def _mbias_output(mod_count, unmod_count, c_count, mod, mbias_output_path):
    """
    construct mbias stat output in .tsv format
    col 5bp: read positon , count of mod-C , count of unmod-C , % of mod-C , count of C--coverage, perc_mod_normalised
    col 6bp: read positon , count of mC/hmC , count of unmod-C + hmC/mC, % of mC/hmC , count of C--coverage, perc_mod_normalised
    row: per position per read
    return: int mod_wrmsd for rmsd report
    """
    # Store headers as object
    h = MbiasHeaders(mod)
    with open(mbias_output_path, "w") as fp:
        LOGGER.info(f"generating final mbias output at {mbias_output_path}")
        header = [
            h.pos_header,
            h.mod_header,
            h.non_mod_header,
            h.perc_mod_header,
            h.cov_header,
        ]
        output = csv.writer(fp, delimiter="\t", lineterminator="\n")
        output.writerow(header)
        for read_cycle in sorted(c_count.keys()):
            output_per_pos = [
                read_cycle,
                mod_count.get(read_cycle, 0),
                unmod_count.get(read_cycle, 0),
                round(mod_count.get(read_cycle, 0) / c_count.get(read_cycle, 0), 4),
                c_count.get(read_cycle, 0),
            ]
            output.writerow(output_per_pos)
    df = pd.read_csv(mbias_output_path, sep="\t")
    df[h.perc_mod_norm_header] = (
        df[h.perc_mod_header] * df[h.cov_header] / df[h.cov_header].sum()
    )
    # Overwrite tsv file with normalised mod column
    df.to_csv(mbias_output_path, sep="\t")
    LOGGER.info(f"outputted merged mbias file: {mbias_output_path}")
    return _mean_squared_error(df[h.perc_mod_norm_header])


def _wrmsd_output(mod, mod_wrmsd, wrmsd_output_path):
    line = f"{mod}_mbias_weighted_rmsd\t{mod_wrmsd}\n"
    if os.path.isfile(wrmsd_output_path):
        with open(wrmsd_output_path, "a") as OUT:
            OUT.write(line)
    else:
        with open(wrmsd_output_path, "w") as OUT:
            OUT.write(line)


if __name__ == "__main__":

    run()
