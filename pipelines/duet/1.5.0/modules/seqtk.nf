/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process SEQTK_SAMPLE {

    cpus 8
    memory '8GB'

    publishDir enabled: params.debug || params.verbose || params.publish_by_default.seqtk,
               path:    "$params.publish_path/diagnostics/seqtk/",
               pattern: "*.seqtk.fastq.gz",
               mode: 'copy'

    container "$params.registry/seqtk:$params.image_versions.seqtk"

    tag "$sample_id, $lane"

    input:
      tuple val(sample_pattern), val(sample_id), val(lane),
            path(reads)
      val(subsample)

    output:
      tuple val(sample_pattern), val(sample_id), val(lane),
            path("*.seqtk.fastq.gz")

    script:

      seed = "-s100"
      r1 = reads[0]
      r2 = reads[1]

      """

      seqtk sample -2 $seed $r1 $subsample | gzip > ${sample_pattern}_R1_001.seqtk.fastq.gz
      seqtk sample -2 $seed $r2 $subsample | gzip > ${sample_pattern}_R2_001.seqtk.fastq.gz


      """
}
