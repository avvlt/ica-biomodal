#!/usr/bin/env python
#
# Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
#
import os
import argparse
from collections import defaultdict

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def make_plot(df):
    fig, ax = plt.subplots()
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 2)

    df["WINDOWS_SCALED"] = df["WINDOWS"] * 0.5 / df["WINDOWS"].max()
    line_windows = ax.bar(
        x=df["GC"], height=df["WINDOWS_SCALED"], color="r", label="Windows at GC %"
    )
    line_coverage = ax.scatter(
        x=df["GC"],
        y=df["NORMALIZED_COVERAGE"],
        # yerr=df["ERROR_BAR_WIDTH"],
        label="Normalized Coverage",
        facecolor="none",
        color="b",
    )

    right_ax = ax.twinx()
    line_quality = right_ax.plot(
        df["GC"],
        df["MEAN_BASE_QUALITY"],
        color="g",
        label="Base Quality at GC%",
    )

    ax.set_xticks([0, 20, 40, 60, 100])

    ax.set_xlabel("GC% of 100 base windows")
    ax.set_ylabel("Fraction of normalized coverage")
    right_ax.set_ylim(0, 40)
    right_ax.set_ylabel("Mean base quality")

    lines, labels = ax.get_legend_handles_labels()
    right_lines, right_labels = right_ax.get_legend_handles_labels()
    lines = lines + right_lines
    labels = labels + right_labels
    ax.legend(lines, labels, loc="upper left", handlelength=0.75)
    fig.tight_layout()
    return fig


def get_gc_bias(normalised_coverage, read_starts):
    """
    Computing global gc bias error
    """

    # Compute deviation of normalised coverage from the mean (1)
    diff = 1 - normalised_coverage

    # Compute the number of reads starting in windows as a percentage
    total_reads = np.sum(read_starts)
    expected_reads = read_starts / normalised_coverage
    expected_reads_pct = expected_reads / total_reads * 100.0

    # Compute the weighted difference from 1
    weighted_diff = np.abs(diff) * expected_reads_pct

    # Compute the global error by summing all the weighted differences
    global_gc_bias_error = np.sum(weighted_diff)

    print("global_gc_bias_error:", global_gc_bias_error)

    return global_gc_bias_error


def write_output(output_file, global_gc_bias_error):
    """
    Writing output file with gc bias error
    """
    with open(output_file, "w") as outf:
        outf.write("global_gc_bias_error" + "\n")
        outf.write(str(global_gc_bias_error) + "\n")
    print("Written to : " + output_file)


def run():
    """
    Main function
    """
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-file", required=True, type=str)
    parser.add_argument("--output-prefix", required=True, type=str)
    args = parser.parse_args()

    if not os.path.exists(args.input_file):
        print("Input file not found: " + args.input_file)
        exit()

    data = pd.read_csv(args.input_file, sep="\t", comment="#", engine="python")

    read_starts = data["READ_STARTS"]
    normalised_coverage = data["NORMALIZED_COVERAGE"]
    global_gc_bias_error = get_gc_bias(normalised_coverage, read_starts)
    write_output(f"{args.output_prefix}.global_error.tsv", global_gc_bias_error)

    fig = make_plot(data)
    fig.savefig(f"{args.output_prefix}.plot.pdf")


if __name__ == "__main__":

    run()
