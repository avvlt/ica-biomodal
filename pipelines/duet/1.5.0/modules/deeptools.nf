/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process DEEPTOOLS_PLOTFINGERPRINT {

    cpus 4
    memory '16GB'

    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/sample_outputs/deeptools/",
               pattern: '*.fngr.pdf',
               mode:    'copy'
    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/diagnostics/deeptools/",
               pattern: '*.fngr.metrics.txt',
               mode:    'copy'

    container "$params.registry/deeptools:$params.image_versions.deeptools"

    tag "$sample_id"

    input:
      tuple val(sample_id), path(bam), path(bai), val(tag)

    when:
      params.run_by_default.deeptools_plotfingerprint

    output:
      tuple path("*.fngr.pdf"), path("*.fngr.metrics.txt")

    script:

      """

      plotFingerprint --numberOfProcessors ${task.cpus} \
                      --labels ${sample_id}.genome.dedup \
                      -b ${bam}  \
                      --outQualityMetrics ./${sample_id}.genome.dedup.fngr.metrics.txt \
                      --plotFileFormat pdf \
                      --ignoreDuplicates \
                      -plot ./${sample_id}.genome.dedup.fngr.pdf

      echo 'tag ${sample_id}'

      """
}

process DEEPTOOLS_TARGETED_FRIP {

    cpus 4
    memory '16GB'

    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/sample_outputs/deeptools/",
               pattern: '*.png',
               mode:    'copy'
    publishDir enabled: params.debug,
               path:    "$params.publish_path/diagnostics/deeptools/",
               pattern: '*.txt',
               mode:    'copy'

    container "$params.registry/deeptools:$params.image_versions.deeptools"

    tag "$sample_id"

    input:
      tuple val(sample_id), path(bam), path(bai), val(mode)
      path(probe_bed)

    when:
      params.run_by_default.deeptools_enrichment

    output:
      tuple path("*.png"), path("*.txt")

    script:

      """
      plotEnrichment \
            -b ${bam} \
            --BED ${probe_bed} \
            -o ${sample_id}_FRiP_probes.png \
            --outRawCounts ${sample_id}_FRiP_probes.txt \
            --regionLabels "Target_Probes" \
            --numberOfProcessors $task.cpus
      """

}
