#!/usr/bin/env python
#
# Copyright (C) 2024-2025 biomodal Ltd. All rights reserved.
#

import argparse
import dask.array as da
import os
import pandas as pd

from modality.contig_dataset import ContigDataset


def calculate_cpg_n_coverage(cds, out_suffix):
    """
    Calculate CpG N coverage from ContigDataset
    """

    summary_cpg_n_coverage_df = pd.DataFrame(
        da.apply_along_axis(
            func1d=da.bincount,
            axis=0,
            arr=cds.ds["num_n"],
            minlength=cds.ds["num_n"].max().compute().values + 1,
        ),
        columns=cds.ds["sample_id"].values,
    )
    sample_ids = cds.ds["sample_id"].values
    for sample_id in sample_ids:
        sample_outfile = f"{sample_id}{out_suffix}"
        summary_cpg_n_coverage_df.reset_index().rename(
            columns={"index": "depth", sample_id: "count"}
        ).to_csv(sample_outfile, index=False)


def run():
    """
    Main function
    """
    parser = argparse.ArgumentParser()
    parser.add_argument("-z", "--zarrz", required=True)
    parser.add_argument(
        "-o", "--out_suffix", default="_modality_summary.coverage_n_stats.csv"
    )

    args = parser.parse_args()

    zarrz_path = args.zarrz
    out_suffix = args.out_suffix

    print(f"Calculating CpG N coverage from {zarrz_path}")
    cds = ContigDataset.from_zarrz(zarrz_path)
    calculate_cpg_n_coverage(cds, out_suffix)


if __name__ == "__main__":
    run()
