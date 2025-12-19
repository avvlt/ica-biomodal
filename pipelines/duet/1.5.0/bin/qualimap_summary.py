#!/usr/bin/env python
#
# Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
#
import argparse
import csv
import re
from pathlib import Path
import numpy as np
from scipy.stats import wasserstein_distance
from scipy.special import factorial
from scipy.interpolate import interp1d
from math import floor
import logging

LOGGER = logging.getLogger(__file__)


def _clean(text):
    """
    Helper function cleaning up text for processing
    """
    return (
        text.replace(" ", "_")
        .replace("number_of_", "num_")
        .replace("(", "")
        .replace(")", "")
        .replace("'", "")
        .replace("coverageData", "cov")
        .replace("As", "A")
        .replace("Cs", "C")
        .replace("Gs", "G")
        .replace("Ts", "T")
        .replace("Ns", "N")
        .lower()
    )


def _process_cov_stats(cov_record, mean_coverage):

    """
    Function outputting percentage coverage stats
    at (half) mean coverage

    Args:
        cov_record                  :   dictionary of coverage data for reference in format
                                        {1 : 86.9,..., 51 : 0.05}, where the latter
                                        demonstrates 0.05% of the genome had 51X coverage.
        mean_coverage               :   the mean coverage value to be processed.
    Returns:
        mean_coverage_corrected     :   the mean coverage value, adjusted as per
                                        _get_adjusted_fractional_mean() function (see doc
                                        for details).
        half_mean_coverage_corrected:   the half mean coverage value, adjusted as per
                                        _get_adjusted_fractional_mean() function (see doc
                                        for details).
    """

    # Calculate cdf from coverage dict

    try:
        sites_covered_at_hmc = _get_adjusted_fractional_mean(
            cov_record, mean_coverage, 2
        )
    except KeyError:
        sites_covered_at_hmc = np.nan
    try:
        sites_covered_at_meancov = _get_adjusted_fractional_mean(
            cov_record, mean_coverage, 1
        )
    except KeyError:
        sites_covered_at_meancov = np.nan

    return sites_covered_at_meancov, sites_covered_at_hmc


def _get_adjusted_fractional_mean(cov_record, mean_coverage, f=2):

    """
    Function which calculates the fraction of sites that have a coverage rate larger than
    the coverage of a user-specified fraction of the mean coverage.
    Because the mean coverage is not an integer, the half-mean isn't either. We therefore
    correct for this in the following way: if the mean coverage is 8.7, then the half-mean
    coverage is 4.35. Then the fraction of bases that are covered at more than half-mean
    can be thought as the fraction covered at more than 4x, plus 0.35 times the fraction
    covered at 4x.
    Args:
        cov_record      :   coverage record data as dict
        mean_coverage   :   the mean coverage value.
        f               :   the demoninator of the fractional mean at which we would like
                            to calculate this metric.
    Returns:
        adj_frac_mean   :   The corrected fractional-mean coverage (float).
    """

    # Calculate adjusted half mean and mean coverage
    mean_cov_frac = mean_coverage / f
    floored_mean_cov_frac = int(floor(mean_cov_frac))
    diff = mean_cov_frac - floored_mean_cov_frac
    naive_pct_covered = cov_record[floored_mean_cov_frac]
    adjustment = (
        cov_record[floored_mean_cov_frac] - cov_record[floored_mean_cov_frac + 1]
    ) * diff

    return naive_pct_covered - adjustment


def _process_qualimap_file(filepath):

    """
    Regex based function for pattern matching the qualimap output
    and writing into dict to be later turned into a csv

    Example of a line from qualimap txt matching the basic data_pattern:
        number of reads = 337,299
    pc_pattern example:
        number of A's = 14,341,054 bp (30.2%)
    pc_val_pattern example:
        homopolymer indels = 31.97%
    cov_pattern example:
         There is a 0% of reference with a coverageData >= 7X
    """

    # Patern definitions
    key_pattern = r"([\w\s\(\)']+)"
    val_pattern = r"([\d,]+(\.\d+)?)"
    pc_brackets_pattern = r"\((\d+(\.\d+)?)%\)"
    kv_pattern = rf"\s+{key_pattern}\s+=\s+{val_pattern}"
    data_pattern = re.compile(f"{kv_pattern}.*")
    pc_pattern = re.compile(rf"{kv_pattern}\s+(bp\s+)?{pc_brackets_pattern}.*")

    # NOTE: many values have a percentage in brackets after the value, and this is
    # matched by the above pattern. But some values are themselves percentages
    # and need to be identifiable by the following pattern
    pc_val_pattern = re.compile(f"{kv_pattern}%.*")
    cov_pattern = re.compile(r"\s+There\sis\sa\s+(\d+(\.\d+)?)%[\s\w]+>=\s(\d+)X.*")

    # initialise an output dict and cov_record dict for pos percentage at (half) mean calc
    record = {}
    cov_record = {}

    # Add coverage record for key of index 0 to avoid KeyError at low coverage
    cov_record[0] = 100.0

    with open(filepath, "r") as qf:

        # process each line of qualimap txt output, match pattern and write to dict
        for line in qf:

            if data_pattern.match(line):
                match = re.search(data_pattern, line)
                key = _clean(match.group(1))
                if pc_val_pattern.match(line) and not key.endswith("percentage"):
                    # The value is a % and fieldname should indicate this for consistency
                    key = f"{key}_pc"
                val = match.group(2).replace(",", "")
                record[key] = val
                if pc_pattern.match(line):
                    match = re.search(pc_pattern, line)
                    key = f"{_clean(match.group(1))}_pc"
                    record[key] = match.group(5)

            elif cov_pattern.match(line):
                match = re.search(cov_pattern, line)
                cov_suffix = f"00{match.group(3)}"
                if len(cov_suffix) == 3:
                    cov_suffix = f"0{cov_suffix}"
                key = f"perc_cov_{cov_suffix}"
                record[key] = match.group(1)

                # Calculate percentage of the genome which is not covered
                # via 100 - (percentage of genome with coverage >= 1)
                if cov_suffix == "0001":
                    record["perc_cov_0000"] = 100 - float(match.group(1))

                # add coverage value to cov_record dict
                cov_record[int(match.group(3))] = float(match.group(1))

    record = _add_mean_coverage(record)
    record = _add_processed_coverage_stats(record, cov_record)

    return record


def _add_mean_coverage(record):

    """
    Calculates and adds the mean coverage of the genome (excluding and including Ns)
    to the record.

    Args:
        record: A dictionary containing various metrics extracted from the Qualimap file.

    Returns:
        Updated record with two new fields:
        - 'mean_cov': Mean coverage excluding Ns.
        - 'mean_cov_incl_ns': Mean coverage including Ns.
    """

    mapped_bases = int(record.get("num_mapped_bases", 0))
    num_ns = int(record.get("num_n", 0))
    num_valid_bases = mapped_bases - num_ns
    reference_bases = int(record.get("num_bases", 0))

    mean_cov_excl_ns = (
        num_valid_bases / reference_bases if reference_bases > 0 else np.nan
    )
    mean_cov_incl_ns = mapped_bases / reference_bases if reference_bases > 0 else np.nan

    record["mean_cov_excl_ns"] = mean_cov_excl_ns
    record["mean_cov_incl_ns"] = mean_cov_incl_ns

    return record


def _add_processed_coverage_stats(record, cov_record):

    """
    Adds processed coverage statistics, such as genome coverage at mean and half-mean
    coverage, as well as Earth Mover's Distance (EMD), to the record.

    Args:
        record: A dictionary containing various metrics extracted from the Qualimap file.
        cov_record: A dictionary containing genome coverage data across different
                    coverage depths, in the format {coverage_depth: percentage_of_genome}.

    Returns:
        Updated record with added genome coverage statistics and EMD value.
    """

    # generate coverage stats and add them to the record
    pc_at_min_mean, pc_at_min_half_mean = _process_cov_stats(
        cov_record, float(record["mean_cov"])
    )

    record["genome_coverage_at_mean_cov"] = pc_at_min_mean
    record["genome_coverage_at_half_mean_cov"] = pc_at_min_half_mean

    # Generate Earth Movers Distance and add to record
    try:
        emd = emd_from_cov_record(cov_record, record["mean_cov"], record["std_cov"])
    except ValueError:
        emd = np.nan

    record["emd"] = emd

    return record


def _output_qualimap_csv(filepath):
    output_path = Path(f'{filepath.rsplit(".",1)[0]}_tabulated.csv')
    record = _process_qualimap_file(filepath)
    with open(output_path, "w") as csvfile:
        column_names = ["Metric", "Value"]
        writer = csv.DictWriter(csvfile, fieldnames=column_names)
        writer.writeheader()
        for key, value in record.items():
            writer.writerow({"Metric": key, "Value": value})


def emd_from_cov_record(cov_record, mean_cov, std_cov):

    """
    Calculate Earth Movers Distance between observed and ideal coverage
    distributions, with the latter modeled using a Poisson distro with
    mean == observed mean.

    Args:
        cov_record  :   dictionary of coverage data for reference in format
                        {1 : 86.9,..., 51 : 0.05}, where the latter
                        demonstrates 0.05% of the genome had 51X coverage.
        mean_cov    :   average coverage across genome
        std_cov     :   standard deviation of coverage across genome.

    Returns:
        emd         :   Earth Mover's Distance/Wassterstein Distance between
                        between the expected Poisson distribution.

    """

    # Convert mean and std inputs to floats (originate from text file)
    mean_cov = float(mean_cov)
    std_cov = float(std_cov)

    # Calculate cdf from coverage dict
    cdf = 1 - np.fromiter(cov_record.values(), dtype=float) / 100

    # Initialise pdf array & bins, and set prob of coverage of zero
    pdf = np.zeros(len(cdf))
    pdf_bins = np.arange(len(pdf))
    pdf[0] = cdf.min()

    # Loop over cdf array and calculate pdf
    for k in range(1, len(cdf)):
        pdf[k] = cdf[k] - cdf[k - 1]

    if not np.isclose(np.sum(pdf), 1.0, atol=2e-03):
        raise ValueError("PDF does not sum to 1.0")

    # Calculate poisson pdf with mean == observed
    poisson_pdf = np.exp(-mean_cov) * np.power(mean_cov, pdf_bins) / factorial(pdf_bins)

    # Poisson std == sqrt(mean)
    std_poisson = np.sqrt(mean_cov)

    # Calculate EMD
    emd = wasserstein_distance(pdf_bins, pdf_bins, pdf, poisson_pdf) / (
        std_cov * std_poisson
    )

    return emd


def main():
    parser = argparse.ArgumentParser(description="Produce Qualimap Summary Calculation")
    parser.add_argument(
        "--qualimap-summary-file",
        type=str,
        help="Qualimap_bamqc module output",
    )
    args = parser.parse_args()

    _output_qualimap_csv(args.qualimap_summary_file)


if __name__ == "__main__":
    main()
