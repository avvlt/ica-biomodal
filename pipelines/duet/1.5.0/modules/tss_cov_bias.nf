/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/


process TSS_BIAS {

    cpus 2
    memory '8GB'

    publishDir enabled: params.debug,
               path:"$params.publish_path/diagnostics/TSS_cov_bias/",
               pattern: '*.tss_bias.txt',
               mode: 'copy'

    container "$params.registry/samtools:$params.image_versions.samtools"
    
    tag "$sample_id"

    input:
      tuple val(sample_id), path(bam), path(bai), val(tag)
      path(tss_bed)
      path(non_tss_bed)

    when:
        params.run_by_default.tss_bias && !params.targeted

    output:
      path("*.tss_bias.txt")

    script:

    """
    genome_contigs_file="genome_contigs.txt"

    # Generate genome contigs file
    samtools view -@ ${task.cpus} -H ${bam}| grep "@SQ	SN:" | sed 's/@SQ	SN://'| sed 's/	LN:/	/' > \$genome_contigs_file
    # Convert BAM to BED
    bedtools bamtobed -i ${bam} > bam_converted.bed

    # Calculate total base pairs for TSS and non-TSS
    total_bp_tss=\$(awk '{sum += \$3 - \$2} END {print sum}' ${tss_bed})
    total_bp_non_tss=\$(awk '{sum += \$3 - \$2} END {print sum}' ${non_tss_bed})

    # Calculate base count in overlaps for TSS and non-TSS
    base_count_tss=\$(bedtools intersect -a bam_converted.bed -b ${tss_bed} -sorted -g \$genome_contigs_file | awk '{sum += \$3 - \$2} END {print sum}')
    base_count_non_tss=\$(bedtools intersect -a bam_converted.bed -b ${non_tss_bed} -sorted -g \$genome_contigs_file | awk '{sum += \$3 - \$2} END {print sum}')

    # Calculate coverage using awk
    coverage_tss=\$(awk -v count=\$base_count_tss -v total=\$total_bp_tss 'BEGIN {print count / total}')
    coverage_non_tss=\$(awk -v count=\$base_count_non_tss -v total=\$total_bp_non_tss 'BEGIN {print count / total}')

    # Calculate TSS coverage bias using awk
    tss_cov_bias=\$(awk -v cov_tss=\$coverage_tss -v cov_non_tss=\$coverage_non_tss 'BEGIN {print cov_tss / cov_non_tss}')


    # Output results to a file
    output_file="${sample_id}.tss_bias.txt"
    echo -e "TSS coverage\t\$coverage_tss" > \$output_file
    echo -e "Non-TSS coverage\t\$coverage_non_tss" >> \$output_file
    echo -e "TSS Coverage Bias Ratio\t\$tss_cov_bias" >> \$output_file
    """

}
