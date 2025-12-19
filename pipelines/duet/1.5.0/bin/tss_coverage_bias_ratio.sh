#!/usr/bin/env bash
#
# Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
#
samtools_stats_file=$1
# Divide the genome coverage near TSS sites by the genome coverage further from TSS sites
# Do this by filtering to lines that say "genome" in the first column
# and divide the first value by the second
var=`awk '$1 == "genome" { print $2 }' $samtools_stats_file | awk 'NR==1{a=$1}NR==2{print a/$0}'`
# Record this ratio and the metric's name in the samtools stats file
echo "# TSS coverage bias ratio:" >> $samtools_stats_file
echo -e "TSS_coverage_bias_ratio" $'\t' $var >> $samtools_stats_file
