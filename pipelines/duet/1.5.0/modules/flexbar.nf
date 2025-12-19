/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process FLEXBAR_PRE_RESOLUTION {

    cpus 2
    memory '2GB'

    publishDir enabled: params.debug || params.publish_by_default.flexbar,
               path:    "$params.publish_path/diagnostics/flexbar/pretrim",
               pattern: "*.trim*.fastq.gz",
               mode:    'copy'

    container "$params.registry/flexbar:$params.image_versions.flexbar"

    tag "$sample_id, $lane"

    input:
      tuple val(sample_pattern), val(sample_id), val(lane),
            path(reads)
      val(pre_trim_front)
      val(pre_trim_length)

    output:
      tuple val(sample_pattern), val(sample_id), val(lane),
            path("*.trim*.fastq.gz")

    script:

      // Can't set 'max uncalled' to 'pre_trim_length' if pre_trim_length can be 0.
      // So just set to something big so that nothing gets filtered.
      max_uncalled = 111

      // Need to take into account that only one of the two parameters
      // may have been specified (and both default to 0).
      pre_trim_front_cmd = "-x ${pre_trim_front}"
      pre_trim_length_cmd = "-k ${pre_trim_length}"

      if ( pre_trim_length == 0 ) {
          pre_trim_length_cmd = ""
      }
      if ( pre_trim_front == 0 ) {
          pre_trim_front_cmd = ""
      }
      """
      flexbar --threads ${task.cpus} \
              -r ${reads[0]} \
              -p ${reads[1]} \
              -z GZ \
              ${pre_trim_front_cmd} \
              ${pre_trim_length_cmd} \
              -u ${max_uncalled} \
              -m 1 \
            --output-reads ${sample_pattern}_R1_001.trim${pre_trim_front}-${pre_trim_length}.fastq \
            --output-reads2 ${sample_pattern}_R2_001.trim${pre_trim_front}-${pre_trim_length}.fastq
      """
}
