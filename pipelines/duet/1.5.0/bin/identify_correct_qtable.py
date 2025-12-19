#!/usr/bin/env python
import argparse
import dnaio
import numpy as np
import yaml
import re
import os
import sys
from prelude.handlers._bin_phred import get_binning_strategy

QUALOFFSET = np.array(33, dtype=np.int8)

def parse_override_string(override_string):
    """Parse instrument override string into a mapping dict.

    Args:
        override_string: Comma-separated list of pattern=replacement pairs
                        e.g., "MY_NOVASEQ_6K=A1,MY_NOVASEQ_X=L"

    Returns:
        Dict mapping local patterns to expected replacements
    """
    if not override_string:
        return {}

    overrides = {}
    for pair in override_string.split(','):
        if '=' in pair:
            local_pattern, replacement = pair.strip().split('=', 1)
            overrides[local_pattern.strip()] = replacement.strip()

    return overrides


def summarize_reads(fq1_path, fq2_path, n_reads=10000):
    with dnaio.open(fq1_path, fq2_path) as pairs:
        ids = []
        lengths = []
        qualities = set()
        C_content_read_1 = 0
        G_content_read_1 = 0
        for i, record_pair in enumerate(pairs):
            if i >= n_reads:
                break
            for rec in record_pair:
                ids.append(rec.name)
                lengths.append(len(rec.sequence))
                qualities.update(
                    np.frombuffer(rec.qualities_as_bytes(), dtype=np.int8) - QUALOFFSET
                )
            rec = record_pair[0]  # Use the first read for C and G content
            C_content_read_1 += rec.sequence.count("C")
            G_content_read_1 += rec.sequence.count("G")
    read_length = min(lengths)
    qualities = set([int(q) for q in qualities])
    return ids, read_length, qualities, C_content_read_1, G_content_read_1


def parse_instrument_prefix(read_id, instrument_overrides=None):
    """Parse instrument prefix from read ID with optional override mapping.

    Args:
        read_id: The FASTQ read ID
        instrument_overrides: Dict mapping actual instrument patterns to
        override patterns

    Returns:
        The instrument prefix, potentially overridden
    """
    prefix = read_id.split(":")[0]

    if instrument_overrides:
        # Check if any override pattern matches the actual prefix
        for actual_pattern, override_prefix in instrument_overrides.items():
            if re.match(actual_pattern, prefix):
                print(f"Instrument override: {prefix} -> {override_prefix}")
                return override_prefix

    return prefix


def select_qtable(ids, read_length, qualities, rules, binning, instrument_overrides=None):
    prefix = parse_instrument_prefix(ids[0], instrument_overrides)
    if binning != "none":
        strategy = get_binning_strategy(binning)
        if strategy is None:
            raise ValueError(f"Unknown binning strategy: {binning}")
        # This is okay because regardless of what qualities were originally in the reads,
        # they would be transformed to the binning strategy.
        qualities = set([x[2] for x in strategy])

    # Find all matching rules
    matching_rules = {
        k: rule
        for k, rule in rules.items()
        if (
            re.match(rule["instrument_pattern"], prefix)
            and read_length <= int(rule["read_length"].strip("PE"))
            and qualities.issubset(set(rule["valid_qualities"]))
        )
    }

    # If there are no matching rules, drop the read_length requirement
    if not matching_rules:
        lenient_rules = {
            k: rule
            for k, rule in rules.items()
            if (
                re.match(rule["instrument_pattern"], prefix)
                and qualities.issubset(set(rule["valid_qualities"]))
            )
        }

    if matching_rules:
        # Select the rule with the smallest read_length
        best_rule = min(matching_rules, key=lambda k: matching_rules[k]["read_length"])
        return best_rule

    if lenient_rules:
        # Select the rule with the largest read_length
        best_rule = max(lenient_rules, key=lambda k: lenient_rules[k]["read_length"])
        return best_rule

    # extra check to see if read is a miniseq instrument
    if re.match(r"^MN.*", prefix):
        return "miniseq"

    # extra check to catch aviti misconfigurations
    if re.match(r"^AV.*", prefix) and binning == "none":
        print("Error: Aviti instrument detected but binning not set.")
        print(
            "Please set params.prelude.phred_binning_strategy to 'element_aviti_4_bins' for Aviti instruments."
        )
        print("Error: Aviti instrument detected but binning not set.", file=sys.stderr)
        print(
            "Please set params.prelude.phred_binning_strategy to 'element_aviti_4_bins' for Aviti instruments.",
            file=sys.stderr,
        )

    return "Unknown"


def main():
    parser = argparse.ArgumentParser(
        description="Select Q table based on FASTQ content and YAML config."
    )
    parser.add_argument("--r1", required=True, help="Path to R1 fastq.gz file")
    parser.add_argument("--r2", required=True, help="Path to R2 fastq.gz file")
    parser.add_argument("--assay", required=True, help="Assay mode")
    parser.add_argument(
        "--binning",
        required=True,
        help="Phred binning strategy (e.g., 'none', 'element_aviti_4_bins')",
    )
    parser.add_argument(
        "--phred_mode", required=True, help="Phred mode (e.g., 'qtable', 'min')"
    )
    parser.add_argument("--yaml", required=True, help="Path to YAML config file")
    parser.add_argument(
        "--n_reads",
        type=int,
        default=10000,
        help="Number of reads to check (default: 10000)",
    )

    # Instrument override options
    parser.add_argument(
        "--instrument_override",
        help="Comma-separated list of pattern=replacement pairs (e.g., 'MY_NOVASEQ_6K=A1,MY_NOVASEQ_X=L')"
    )

    args = parser.parse_args()

    # Load instrument overrides
    instrument_overrides = {}

    if args.instrument_override:
        instrument_overrides = parse_override_string(args.instrument_override)
        print(f"Using command line instrument overrides: {instrument_overrides}")

    if os.path.exists(args.yaml) and args.phred_mode == "qtable":
        with open(args.yaml) as f:
            rules = yaml.safe_load(f)
        rules = {k: v for k, v in rules.items() if v["assay"] == args.assay}
    else:
        rules = {}

    ids, read_length, qualities, C_content_read_1, G_content_read_1 = summarize_reads(
        args.r1, args.r2, args.n_reads
    )
    if args.phred_mode == "qtable" and rules:
        qtable = select_qtable(ids, read_length, qualities, rules, args.binning, instrument_overrides)
    else:
        qtable = "Unknown"
    is_flipped = C_content_read_1 > G_content_read_1
    with open("switch.txt", "w") as f:
        if is_flipped:
            f.write("switch")
        else:
            f.write("noswitch")
    with open("qtable.txt", "w") as f:
        f.write(qtable)
    if qtable != "Unknown":
        print(f"Selected Q table: {qtable}")
    else:
        print("No matching Q table found.")
        print(f"Read ID: {ids[0]}")
        print(f"Read length: {read_length}")
        print(f"Qualities: {qualities}")
        print("No matching Q table found.", file=sys.stderr)
        print(f"Read ID: {ids[0]}", file=sys.stderr)
        print(f"Read length: {read_length}", file=sys.stderr)
        print(f"Qualities: {qualities}", file=sys.stderr)

if __name__ == "__main__":
    main()
