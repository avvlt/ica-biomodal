/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process LONG_CTRL_GENETIC_ACCURACY {

    cpus 1
    memory '1GB'

    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/controls/genetic_accuracy-longctrl/",
               pattern: '*ref_base*{accuracy, error}_stats.tsv'
    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/controls/genetic_accuracy-longctrl/",
               pattern: '*genetic_accuracy*_stats.tsv'
    publishDir enabled: params.debug,
               path: "$params.publish_path/controls/genetic_accuracy-longctrl/",
               pattern: '*genetic_accuracy.log'

    container "$params.registry/genetic_accuracy:$params.image_versions.genetic_accuracy"

    tag "$sample_id"

    input:
      tuple val(sample_id), path(bam), path(bai), val(tag)
      path(fasta_ref)
      val(contig_name)
      val(min_map_qual)
      val(min_base_qual)
      val(ref_base_metrics)
      val(base_call_metrics)

    when:
      params.debug || params.run_by_default.genetic_accuracy_ctrls

    output:
      tuple path('*ref_base*{accuracy, error}_stats.tsv'), path('*genetic_accuracy*_stats.tsv'), path("*genetic_accuracy.log")

    script:

      refresh_bam_index = ""
      if (task.executor in params.cloud_executors) {
        refresh_bam_index = "touch " + bai
      }

    """

    # Give index files a newer modified date
    ${refresh_bam_index}

    # Gunzip reference file
    gunzip -c ${fasta_ref} > ref.fasta

    #Compute genetic accuracy
    genetic_accuracy \
          --bam ${bam} \
          --fa ref.fasta \
          --min-map-qual ${min_map_qual} \
          --min-base-qual ${min_base_qual} \
          --tag ${sample_id}_ctrls-long \
          --chrom ${contig_name} \
          --ref-base-metrics ${ref_base_metrics} \
          --base-call-metrics ${base_call_metrics}

    echo 'tag ${sample_id}'

    """
}
