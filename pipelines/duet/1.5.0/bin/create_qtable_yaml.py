#!/usr/bin/env python
import pandas as pd
import os
import yaml
import argparse

def main():
    parser = argparse.ArgumentParser(description="Prepare Q-table yaml")
    parser.add_argument("--metadata", required=True, help="Path to metadata file")
    parser.add_argument("--output", required=True, help="Output YAML file")
    parser.add_argument("--qtable_prefixes", default="", help="Prefix for Q-table names")
    parser.add_argument("--trim_mode", default="prelude", help="Trim mode for Q-table")
    parser.add_argument("--qtable_type", default="non_positional", help="Type of Q-table")
    parser.add_argument("--mapping_quality", default="30", help="Mapping quality for Q-table")

    args = parser.parse_args()
    metadata = pd.read_csv(args.metadata)

    qtable_prefixes = args.qtable_prefixes
    trim_mode = args.trim_mode
    qtable_type = args.qtable_type
    mapping_quality = args.mapping_quality
    q_tables = {}

    for index, row in metadata.iterrows():
        qtable_name = (
            f"{qtable_prefixes}{trim_mode}_{qtable_type}_{row['instrument']}_{row['chemistry']}_"
            f"{row['software_version']}_{row['read_length']}_{row['assay']}_{mapping_quality}_combined_qtable.csv"
        )
        if not os.path.exists(qtable_name):
            continue
        qtable = pd.read_csv(qtable_name, comment="#")
        valid_qualities = [int(q) for q in set(qtable["first_phred"].unique()) | set(qtable["second_phred"].unique()) | {2}]

        q_tables[qtable_name] = {
            "instrument_pattern" : row['instrument_pattern'],
            "chemistry" : row['chemistry'],
            "software_version" : row['software_version'],
            "read_length" : row['read_length'],
            "assay" : row['assay'],
            "valid_qualities" : valid_qualities
        }
    with open(args.output, "w") as f:
        yaml.dump(q_tables, f, default_flow_style=True, sort_keys=False)


if __name__ == "__main__":
    main()