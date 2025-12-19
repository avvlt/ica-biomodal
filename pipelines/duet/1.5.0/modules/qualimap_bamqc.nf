/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process QUALIMAP_BAMQC {

    cpus 4
    memory '16GB'

    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/sample_outputs/qualimap_bamqc/",
               pattern: "${bam.simpleName}/report.pdf",
               mode:    'copy',
               saveAs:  { file -> { "${params.run_name}_qualimap_report.pdf" }}
    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/diagnostics/qualimap_bamqc/",
               pattern: "${bam.simpleName}",
               mode:    'copy'
    publishDir enabled:  params.debug || params.verbose,
               path:    "$params.publish_path/diagnostics/qualimap_bamqc/",
               pattern: "*tabulated.csv",
               mode:    'copy'

    container "$params.registry/qualimap_bamqc:$params.image_versions.qualimap_bamqc"

    tag "$sample_id"

    input:
      tuple val(sample_id), path(bam), path(bai), val(tag)

    when:
      params.debug || params.run_by_default.qualimap_bamqc

    output:
      tuple val(sample_id), path("*genome_results.txt"),
      path("${bam.simpleName}"), path("*tabulated.csv")

    script:

      max_heap_size = task.memory.mega.intdiv(4) * 3

      refresh_bam_index = ""
      if (task.executor in params.cloud_executors) {
        refresh_bam_index = "touch " + bai
      }

      """
      #!/usr/bin/env bash

      ${refresh_bam_index}

      qualimap bamqc -c --java-mem-size=${max_heap_size}M -outformat PDF:HTML  -sd  -nt ${task.cpus} -bam ${bam} -outdir ${bam.simpleName}
      cp ${bam.simpleName}/genome_results.txt ${sample_id}_qlmap_genome_results.txt
      qualimap_summary.py --qualimap-summary-file ${sample_id}_qlmap_genome_results.txt

      echo 'tag ${sample_id}'

      """
}
