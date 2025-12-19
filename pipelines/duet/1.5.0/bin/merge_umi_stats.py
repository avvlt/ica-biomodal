#!/usr/bin/env python
#
# Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
#
import os
import json
import logging
from dataclasses import dataclass, field
from typing import Dict, Set, Optional, Any
import numpy as np
import argparse


from dataclasses import dataclass


@dataclass
class UmiStats:
    """
    Class for processing and storing UMI (Unique Molecular Identifier) statistics.

    This class handles parsing UMI stats files, calculating derived statistics,
    and writing results to output files.
    """

    observed_reads: int = 0
    umi_bases: int = 0
    pre_dedup_dup_sets: int = 0
    post_dedup_dup_sets: int = 0
    max_inferred_umi_at_single_pos: int = 0
    umi_errors: int = 0
    pre_dedup_umis: Set[str] = field(default_factory=set)
    post_dedup_umis: Set[str] = field(default_factory=set)
    final_stats: Optional[Dict[str, Any]] = None

    def parse_umi_stats_file(self, umi_stats_file: str) -> bool:
        """
        Parse a UMI stats file and update the current object with its data.

        Args:
            umi_stats_file: Path to the UMI stats JSON file

        Returns:
            bool: True if parsing was successful, False otherwise
        """
        if not os.path.exists(umi_stats_file):
            logging.warning(f"File {umi_stats_file} does not exist")
            return False

        if not umi_stats_file.endswith(".json"):
            logging.warning(f"File {umi_stats_file} is not a JSON file")
            return False

        try:
            # Load JSON file
            with open(umi_stats_file) as json_file:
                data = json.load(json_file)

            # Parse JSON file
            self.observed_reads += data.get("observed_reads", 0)
            mean_umi_length = data.get("mean_umi_length", 0)
            self.umi_bases += data.get("observed_reads", 0) * mean_umi_length
            self.pre_dedup_dup_sets += data.get("pre_umi_duplicate_sets", 0)
            self.post_dedup_dup_sets += data.get("post_umi_duplicate_sets", 0)
            self.max_inferred_umi_at_single_pos = max(
                self.max_inferred_umi_at_single_pos,
                data.get("max_inferred_umis_at_single_pos", 0),
            )
            self.umi_errors += data.get("inferred_umi_errors", 0)

            # Update UMI sets
            pre_dedup_umis_all = data.get("pre_dedup_umis_all", [])
            post_dedup_umis_all = data.get("post_dedup_umis_all", [])

            if pre_dedup_umis_all:
                self.pre_dedup_umis.update(pre_dedup_umis_all)
            if post_dedup_umis_all:
                self.post_dedup_umis.update(post_dedup_umis_all)

            return True

        except json.JSONDecodeError:
            logging.error(f"Failed to parse {umi_stats_file} as JSON")
            return False
        except Exception as e:
            logging.error(f"Error processing {umi_stats_file}: {str(e)}")
            return False

    def _safe_divide(self, a: float, b: float) -> float:
        """Safely divide two numbers, returning 0 if the denominator is 0."""
        return 0 if b == 0 else a / b

    def _calc_base_qual(self) -> float:
        """Calculate base quality from error rate."""
        # Ensure at least 1 error to avoid log(0)
        n_errs = max(1, self.umi_errors)
        # Calculate error rate
        error_rate = n_errs / self.umi_bases
        # Calculate base quality
        return -10 * np.log10(error_rate)

    def calculate_final_stats(self) -> Dict[str, Any]:
        """
        Calculate final UMI statistics.

        Returns:
            Dict[str, Any]: Dictionary of calculated statistics or empty dict if no data
        """
        if self.observed_reads == 0 or self.umi_bases == 0:
            logging.warning("No observed reads found. Returning empty stats.")
            self.final_stats = {}
            return self.final_stats

        # Calculate final stats
        self.final_stats = {
            "pre_dedup_unique_umis": len(self.pre_dedup_umis),
            "post_dedup_unique_umis": len(self.post_dedup_umis),
            "pre_dedup_N_umis": sum(["N" in x for x in self.pre_dedup_umis]),
            "post_dedup_N_umis": sum(["N" in x for x in self.post_dedup_umis]),
            "pre_umi_duplicate_sets": self.pre_dedup_dup_sets,
            "post_umi_duplicate_sets": self.post_dedup_dup_sets,
            "mean_inferred_umis_per_pos": self._safe_divide(
                self.post_dedup_dup_sets, self.pre_dedup_dup_sets
            ),
            "mean_umi_length": self._safe_divide(self.umi_bases, self.observed_reads),
            "max_inferred_umis_at_single_pos": self.max_inferred_umi_at_single_pos,
            "inferred_umi_errors": self.umi_errors,
            "umi_base_quality": self._calc_base_qual(),
        }

        return self.final_stats

    def write(self, out_dir: str, sample_id: str) -> bool:
        """
        Write the calculated statistics to a JSON file.

        Args:
            out_dir: Directory where the output file should be written
            sample_id: Sample identifier used in the output filename

        Returns:
            bool: True if writing was successful, False otherwise
        """
        if self.final_stats is None:
            self.calculate_final_stats()

        if not self.final_stats:
            logging.warning("No final stats found. Cannot write output.")
            return False

        try:
            if not os.path.exists(out_dir):
                os.makedirs(out_dir)

            out_file = os.path.join(out_dir, f"{sample_id}_umi_stats.json")
            logging.info(f"Writing UMI stats to {out_file}")

            with open(out_file, "w") as f:
                json.dump(self.final_stats, f, indent=4)

            return True

        except Exception as e:
            logging.error(f"Error writing stats to {out_dir}: {str(e)}")
            return False


def main():
    """
    Main function
    """
    # Set up logging
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s",
    )
    # Set up argument parser
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input-files", required=True, nargs="+")
    parser.add_argument(
        "-s",
        "--sample-id",
        default=None,
    )
    parser.add_argument(
        "-o",
        "--outdir",
        default=".",
        required=True,
    )

    # Parse args
    args = parser.parse_args()

    if args.sample_id is None:
        sample_id = os.path.basename(args.input_files[0]).split(".")[0]
    else:
        sample_id = args.sample_id

    umi_stats = UmiStats()

    logging.info(f"Sample ID: {sample_id}")
    logging.info(f"Input files: {args.input_files}")
    logging.info(f"Output directory: {args.outdir}\n")

    for f in args.input_files:
        logging.info(f"Parsing umi stats file: {f}")
        umi_stats.parse_umi_stats_file(f)

    logging.info("Calculating final stats")
    umi_stats.write(args.outdir, sample_id)


if __name__ == "__main__":
    main()
