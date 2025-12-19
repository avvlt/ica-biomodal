/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process GENETIC_ACCURACY {

    cpus 8
    memory '16GB'

    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/diagnostics/genetic_accuracy/genome${resolution_tag}/",
               pattern: '*ref_base*{accuracy,error}_stats.tsv'
    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/diagnostics/genetic_accuracy/genome${resolution_tag}/",
               pattern: '*genetic_accuracy*_stats.tsv'
    publishDir enabled: params.debug,
               path: "$params.publish_path/diagnostics/genetic_accuracy/genome${resolution_tag}/",
               pattern: '*genetic_accuracy.log'

    container "$params.registry/genetic_accuracy:$params.image_versions.genetic_accuracy"

    tag "$sample_id, ${resolution_status}"

    input:
      tuple val(sample_id), path(bam), path(bai), val(tag), path(reference_genome), path(reference_high_conf_bed)
      val(q)
      val(Q)
      val(chrom)
      val(ref_base_metrics)
      val(base_call_metrics)
      val(resolution_status)

    when:
      params.debug || params.run_by_default.genetic_accuracy[resolution_status]

    output:
      tuple path('*ref_base*{accuracy,error}_stats.tsv'), path('*genetic_accuracy*_stats.tsv'), path("*genetic_accuracy.log")

    script:

      high_conf_bed = ""
      if (reference_high_conf_bed != "") {
        high_conf_bed = "--high-conf ${reference_high_conf_bed}"
      }

      resolution_flag = ""
      resolution_tag = ""
      if (resolution_status != "all") {
        resolution_flag = "--resolution-status ${resolution_status}"
        resolution_tag = "_${resolution_status}"
      }

      refresh_bam_index = ""
      if (task.executor in params.cloud_executors) {
        refresh_bam_index = "touch " + bai
      }


    """
    # Give index files a newer modified date
    ${refresh_bam_index}

    echo "Using reference ${reference_genome}."
    # Gunzip reference file
    gunzip -c ${reference_genome} > ref.fasta

    #Compute genetic accuracy
    genetic_accuracy \
        --bam ${bam} \
        --fa ref.fasta \
        --chrom ${chrom} \
        --min-map-qual ${q} \
        --min-base-qual ${Q} \
        --tag ${sample_id}_${chrom}${resolution_tag} ${high_conf_bed} \
        --ref-base-metrics ${ref_base_metrics} \
        --base-call-metrics ${base_call_metrics} ${resolution_flag}

    echo 'tag ${sample_id}'
    """
}
