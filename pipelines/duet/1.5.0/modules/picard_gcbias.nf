/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process PICARD_GCBIAS {

    cpus 2
    memory '8GB'

    publishDir enabled: params.debug || params.verbose, 
               path:    "$params.publish_path/diagnostics/picard_gcbias/",
               pattern: '*.picard_gcbias.metrics.txt',
               mode:    'copy'
    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/diagnostics/picard_gcbias/",
               pattern: '*.picard_gcbias.summary_metrics.txt',
               mode:    'copy'
    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/sample_outputs/picard_gcbias/",
               pattern: '*.picard_gcbias.plot.pdf',
               mode:    'copy'
    publishDir enabled: params.debug,
               path:    "$params.publish_path/diagnostics/picard_gcbias/",
               pattern: '*.picard_gcbias.global_error.tsv',
               mode:    'copy'

    container "$params.registry/picard_gcbias:$params.image_versions.picard_gcbias"

    tag "$sample_id"

    input:
      tuple val(sample_id), path(bam), path(bai), val(tag)
      path ref_genome_gz
      path primary_assembly_bed

    when:
      params.debug || params.run_by_default.picard_gcbias

    output:
      tuple path("*.picard_gcbias.metrics.txt"),
            path("*.picard_gcbias.summary_metrics.txt"),
            path("*.picard_gcbias.plot.pdf"),
            path("*.picard_gcbias.global_error.tsv")

    script:

      ref_genome = ref_genome_gz.baseName
      base = bam.baseName + ".picard_gcbias"

      primary_assembly_filter_command = ""
      if (primary_assembly_bed){
        primary_assembly_filter_command = "bedtools getfasta -fi ${ref_genome} -bed ${primary_assembly_bed} -fo primary_assembly_${ref_genome}"
      }



      """
      #! /usr/bin/env bash

      gzip -f -d $ref_genome_gz

      # If a primary assembly bed is supplied, filter to the primary assembly only
      $primary_assembly_filter_command
      [ -f primary_assembly_${ref_genome} ] && mv primary_assembly_${ref_genome} ${ref_genome}

      java -jar /venv/bin/picard_no_R.jar CollectGcBiasMetrics \
           I=${bam} \
           R=${ref_genome} \
           O=${base}.metrics.txt S=${base}.summary_metrics.txt \
           CHART=${base}.plot.pdf

      postprocess_picard_gcbias.py --input-file ${base}.metrics.txt --output-prefix ${base}

      echo 'tag ${sample_id}'
      """

}
