/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/
process MAKE_POSITIONAL_COUNTS_ARRAY {

    cpus 8
    memory '32GB'

    publishDir enabled: params.publish_by_default.qtable_files,
               path:    "$params.publish_path/make_positional_counts_array",
               mode:    'copy'

    container "$params.registry/duet_qtables:$params.image_versions.duet_qtables"

    tag "$sample_id"

    input:
      tuple val(sample_id), path(bam), path(bai), val(assay_mode), val(instrument)
      path(ref_masked_NA12878)
      path(NA12878_high_conf_bed)

    output:
      tuple val(sample_id), path("*.npy"), path("*.txt"), path("*.csv"), path("*.log")

    script:

      if (params.qtable_max_reads_per_sample == 0 || params.qtable_max_reads_per_sample == "") {
        max_reads_per_sample = ""
      } else {
        max_reads_per_sample = "--max-reads-per-sample ${params.qtable_max_reads_per_sample}"
      }

      refresh_bam_index = ""
      if (task.executor in params.cloud_executors) {
        refresh_bam_index = "touch " + bai
      }

      """
      # Update timestamp on index file
      ${refresh_bam_index}

      # Gunzip reference file
      gunzip -c ${ref_masked_NA12878} > ref.fasta

      make_positional_counts_array \
        --bam-path ${bam} \
        --ref-path ref.fasta \
        --pipeline-version ${params.pipeline_version} \
        --output-dir . \
        --regions-file ${NA12878_high_conf_bed} \
        --rule ${assay_mode} \
        --sample-id ${sample_id}-${instrument} \
        --mapping-quality ${params.qtable_mapping_quality} \
        ${max_reads_per_sample} \
        --aggregate-mod-counts-bool ${params.aggregate_mod_counts} \
        --output-counts-table ${params.output_counts_tables}
      echo 'sample-id ${sample_id}-${instrument}'
      """
}

process MAKE_POSITIONAL_QTABLE {

    cpus 8
    memory '32GB'

    publishDir enabled: params.publish_by_default.qtable_files,
               path:    "$params.publish_path/make_positional_qtable",
               pattern: '*_qtable.{csv,yaml}',
               mode:    'copy'
    container "$params.registry/duet_qtables:$params.image_versions.duet_qtables"
    tag "${instrument}_${read_cycles}_${assay_mode}"

    input:
      tuple val(sample_ids), path(counts_arrays), path(num_reads), val(instrument),val(chemistry), val(software_version),
        val(read_cycles), val(assay_mode), val(model_type)
      val(regions_file_path)

    output:
      path('*_qtable.{csv,yaml}')
      path('*.log')

    script:

      counts_array_paths = counts_arrays.join(" ")
      num_reads_paths = num_reads.join(" ")

      qtable_name = params.qtable_name
      if ( params.qtable_name != "") {
        qtable_name = params.qtable_name + "_"
      }
      prefix = qtable_name + params.trim_mode + "_" + params.qtable_type +
        "_" + instrument + "_" + chemistry + "_" + software_version + "_" + 
        read_cycles + "_" + assay_mode + "_" + params.qtable_mapping_quality

      """
      make_positional_qtable \
        --counts-array-paths ${counts_array_paths} \
        --num-reads-paths ${num_reads_paths} \
        --pipeline-version ${params.pipeline_version} \
        --output-dir . \
        --regions-file ${regions_file_path} \
        --rule ${assay_mode} \
        --mapping-quality ${params.qtable_mapping_quality} \
        --aggregate-mod-counts-bool ${params.aggregate_mod_counts} \
        --model-type ${model_type} \
        --tag ${prefix}
      echo 'tag ${prefix}'
      """
}

process MAKE_POSITIONAL_QTABLE_TAR {

    cpus 1
    memory '2GB'

    publishDir enabled: params.publish_by_default.qtable_files,
               path:    "$params.publish_path/make_positional_qtable_tar",
               pattern: "*.tar.gz",
               mode:    'copy'
    publishDir enabled: params.publish_by_default.qtables,
               path:    "$params.qtable_publish_path",
               pattern: "*.tar.gz",
               mode:    'copy'
    container "$params.registry/duet_qtables:$params.image_versions.duet_qtables"

    input:
      path(q_tables)

    output:
      path("prelude_positional_qtables_*.tar.gz")

    script:
      archive_name = "preude_positional_qtables_${params.pipeline_version}.tar.gz"

      """
      # Create tar archive with all Q-tables
      bash file_path.sh qtable_metadata.csv
      
      create_qtable_yaml.py \
      --metadata qtable_metadata.csv \
      --output qtable_metadata.yaml \
      --qtable_prefixes "${params.qtable_name}" \
      --trim_mode "${params.trim_mode}" \
      --qtable_type "${params.qtable_type}" \
      --mapping_quality "${params.qtable_mapping_quality}"

      tar -cvzf $archive_name --dereference *_qtable.csv *.yaml
      """
}
