#!/usr/bin/awk -f
#
# Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
#
BEGIN {
    # Assumes chromosome 1 is always the first after using samtools depth
    chromosome="not_set";

    # Record the chromosome and genome coverage stats
    chromosome_covered=0;
    chromosome_total=0;
    chromosome_ratio=0;
    genome_covered=0;
    genome_total=0;
    genome_ratio=0;

    # distance and samtools_stats_file are parameters for script
    print "# Coverage", distance, "TSS by chromosome" >> samtools_stats_file;
}
{
    # $1 = chromosome, ignore mitochondrial genome and allosomes
    if ( $1 !~ ("chrX|chrY|chrM|MT|Y|X") ) {

        # Initialise chromosome with the value in the first row of the file
        if (chromosome == "not_set") {chromosome = $1}

        if ( $1 == chromosome ) {

            # Add number of bases in TSS region ($6 = number of bases)
            chromosome_total = chromosome_total + $6;

            # Add number of covered bases ($5 = number of covered bases)
            if ( $5 > 0 ) {
                chromosome_covered = chromosome_covered + $5;
            }

        # If the new line is a different chromosome
        } else {

            # Compute and record chromsome coverage ratio
            chromosome_ratio = chromosome_covered / chromosome_total;
            print chromosome, "\t", chromosome_ratio >> samtools_stats_file;

            # Add metrics to genome-wide stats
            genome_covered += chromosome_covered;
            genome_total += chromosome_total;

            # Refresh values for new chromsome
            chromosome = $1;
            chromosome_covered = 0;
            chromosome_total = 0;
        }
    }
}
END {
    # Compute and record genome coverage ratio
    genome_ratio = genome_covered / genome_total;
    print "genome\t", genome_ratio >> samtools_stats_file;
}
