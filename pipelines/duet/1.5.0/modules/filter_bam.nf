/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process FILTER_BAM {

    cpus 8
    memory '16GB'

    publishDir enabled: params.debug,
               path:    "$params.publish_path/diagnostics/split_bam/",
               pattern: "*.bam",
               mode:    'copy'
    publishDir enabled: params.debug,
               path:    "$params.publish_path/diagnostics/split_bam/",
               pattern: "*.bai",
               mode:    'copy'

    container "$params.registry/samtools:$params.image_versions.samtools"
    
    tag "$sample_id, ${interval_bed.baseName}"

    input:
      tuple val(sample_id), path(bam), path(bai), path(interval_bed)

    output:
      tuple val(sample_id), path("*${interval_bed.baseName}.bam"), path("*${interval_bed.baseName}.bam.bai"), emit: filteredBam
      path("*unmapped_read_count.txt"), emit: unmapped_reads, optional: true

    script:

    outputUnmappedReads = false 
    // if the interval bed is the first interval bed, then output the number of unmapped reads
    if (interval_bed.toString().contains("0000-scattered.interval_list")) {
      outputUnmappedReads = true
    }

    """

    ## calculate the number of unmapped reads, only on first interval
    if (${outputUnmappedReads} );
    then
      samtools view -c -f 4 ${bam} > ${bam.baseName}.unmapped_read_count.txt
    fi

    # Filter bam based on contig intervals
    samtools view -@ ${task.cpus} -b -h -L ${interval_bed} ${bam} > "${bam.baseName}.${interval_bed.baseName}.bam"

    samtools index -@ ${task.cpus} "${bam.baseName}.${interval_bed.baseName}.bam"

    echo 'tag ${sample_id}, ${interval_bed.baseName}'

    """
}
