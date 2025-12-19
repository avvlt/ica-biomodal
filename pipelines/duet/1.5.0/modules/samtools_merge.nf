/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process SAMTOOLS_MERGE_LANES {

    cpus 8
    memory '8GB'

    publishDir enabled: params.debug || params.publish_by_default.samtools_merge_lanes,
               path:    "$params.publish_path/diagnostics/samtools_merge_lanes/",
               pattern: "*.bam",
               mode: 'copy'

    publishDir enabled: params.debug || params.publish_by_default.samtools_merge_lanes,
               path:    "$params.publish_path/diagnostics/samtools_merge_lanes/",
               pattern: "*.bai",
               mode: 'copy'

    container "$params.registry/samtools:$params.image_versions.samtools"

    tag "$sample_id"

    input:
      tuple val(sample_id), path(bam), path(bai)

    output:
      tuple val(sample_id), path("*.bam"), path("*.bai")
      path("*markdup_stats.txt") optional true

    when:
      params.debug || params.run_by_default.samtools_merge_lanes

    script:

      def bams_str = bam.collect{"${it}"}.sort().join(' ')
      def perform_dedup = params.dedup_genome || params.dedup_long_ctrls
      threads = task.cpus.toInteger()-1
      

      if ((params.umi )|| params.fragment_length_dedup || !perform_dedup){
        output_bam = "${sample_id}.bam"
        cmd = "samtools merge -@ ${threads} ${output_bam} ${bams_str}"
      }else{
        output_bam = "${sample_id}.dedup.bam"
        stats_file = "${sample_id}.samtools_markdup_stats.txt"

        cmd = "samtools merge -@ ${threads} -u - ${bams_str} | samtools markdup -@ ${threads} -f ${stats_file} - ${output_bam}"
      }
        
      """
      # We want to ensure that any failures when piping to samtools sort are caught
      set -o pipefail
      
      ${cmd}
      samtools index -@ ${threads} ${output_bam}

      #remove input BAMs
      rm ${bams_str}

      echo 'tag ${sample_id}'

      """
      

}

process SAMTOOLS_MERGE_INTERVALS {

    cpus 16
    memory '16GB'

    publishDir enabled: params.debug || params.publish_by_default.samtools_merge_intervals,
               path:    "$params.publish_path/diagnostics/samtools_merge_intervals/",
               pattern: "${bam_tag}.dedup.bam",
               mode: 'copy'

    publishDir enabled: params.debug || params.publish_by_default.samtools_merge_intervals,
               path:    "$params.publish_path/diagnostics/samtools_merge_intervals/",
               pattern: "${bam_tag}.dedup*bai",
               mode: 'copy'
    container "$params.registry/samtools:$params.image_versions.samtools"
    tag "$sample_id"


    input:
      tuple val(sample_id), path(bam)

    output:
      tuple val(sample_id), path("${bam_tag}.dedup.bam"), path("${bam_tag}.dedup*bai")

    when:
      params.debug || params.run_by_default.samtools_merge_lanes

    script:

      def bams_str = bam.collect{"${it}"}.sort().join(' ')
      threads = task.cpus.toInteger()-1
      bam_tag = "${bam[0].getBaseName(4)}"

      """
      samtools merge -@ ${threads} - $bams_str | \
        samtools sort -@ ${threads} -o ${bam_tag}.dedup.bam
      samtools index ${bam_tag}.dedup.bam

      echo 'tag ${sample_id}'

      """

}
