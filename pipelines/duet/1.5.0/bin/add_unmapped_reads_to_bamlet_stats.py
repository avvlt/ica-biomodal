#!/usr/bin/env python
#
# Copyright (C) 2025 biomodal Ltd. All rights reserved.
#
import json
import argparse
import logging

LOGGER = logging.getLogger(__file__)

def run():
    
    parser = argparse.ArgumentParser()
    parser.add_argument("-b", "--bam_stats_file", required=True)
    parser.add_argument("-u", "--unmapped_read_count_file", required=True)
    parser.add_argument("-o", "--output_stats_file", default="")

    # Parse args
    args = parser.parse_args()
    unmapped_file = args.unmapped_read_count_file
    bam_stats_file = args.bam_stats_file
    output_stats_file = args.output_stats_file if args.output_stats_file != "" else bam_stats_file
    
    try:
        bam_stats = json.load(open(bam_stats_file, "r"))
        LOGGER.info(f"Loaded BAM stats from {bam_stats_file}.")
    except Exception as e:
        LOGGER.error(f"Failed to parse {bam_stats}: {str(e)}.")
        return
        
    try:
        unmapped_read_count = int(open(unmapped_file).read())
        LOGGER.info(f"Loaded unmapped read count from {unmapped_file}.")
    except Exception as e:
        LOGGER.error(f"Failed to parse {unmapped_file}: {str(e)}. Will not be added to BAM stats.")
        return
    
    if unmapped_read_count == 0:
        LOGGER.info(f"No unmapped reads found in {unmapped_file}. Will not be added to BAM stats.")
        return
    
    if bam_stats.get("discarded") is not None:
        bam_stats["discarded"]["unmapped"] = {"reads": unmapped_read_count}
    else:
        bam_stats["discarded"] = {"unmapped": {"reads": unmapped_read_count}}
        
    json.dump(bam_stats, open(output_stats_file, "w"), indent=4)
    LOGGER.info(f"Added unmapped read count to BAM stats. Output written to {output_stats_file}.")
    
    return

if __name__ == "__main__":

    run()