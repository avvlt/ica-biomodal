/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/
process MAKE_NON_POSITIONAL_QTABLE {

    cpus 1
    memory '1GB'

    publishDir "$params.publish_path/make_non_positional_qtable",
               pattern: "*.log",
               mode: 'copy'
    publishDir enabled: params.publish_by_default.qtable_files,
               path:    "$params.publish_path/make_non_positional_qtable",
               pattern: "*qtable.csv",
               mode:    'copy'

    container "$params.registry/duet_qtables:$params.image_versions.duet_qtables"

    tag "$sample_id"

    input:
      tuple val(sample_id), path(bam), path(bai), val(assay_mode), val(instrument)
      path(ref_masked_NA12878)
      path(NA12878_high_conf_bed)

    output:
      tuple val(sample_id), path("*qtable.csv")
      path("*.log"), optional: true

    script:

      additional_args = ''

      if (params.qtable_max_reads_per_sample != 0 || params.qtable_max_reads_per_sample != "") {
        additional_args += " --max-reads ${params.qtable_max_reads_per_sample}"
      }
      if (instrument == "aviti") {
        additional_args += " --phred-binning-strategy ${params.qtables_binning_strategy}"
      }

    """
    # Gunzip reference file
    gunzip -c ${ref_masked_NA12878} > ref.fasta

    touch ${bam}.bai

    make_non_positional_qtable \
    	--bam-path ${bam} \
	    --ref-path ref.fasta \
	    --regions-file ${NA12878_high_conf_bed} \
	    --rule ${assay_mode} \
	    --pipeline-version ${params.pipeline_version} \
      --mapping-quality ${params.qtable_mapping_quality} \
	    --output-dir . \
	    --tag ${sample_id}-${instrument} \
      ${additional_args}

    echo 'tag ${sample_id}-${instrument}'
    """
}

process AGGREGATE_NON_POSITIONAL_QTABLES {

    publishDir enabled: params.publish_by_default.qtable_files,
               path:    "$params.publish_path/aggregate_non_positional_qtables",
               pattern: '*combined_qtable.csv',
               mode:    'copy'
    container "$params.registry/duet_qtables:$params.image_versions.duet_qtables"
    tag "${instrument}_${read_cycles}_${assay_mode}"

    input:
      tuple val(sample_ids), path(qtables), val(instrument), val(chemistry), val(software_version),
        val(read_cycles), val(assay_mode)

    output:
      path("*_combined_qtable.csv")

    script:

      qtable_name = params.qtable_name
      if ( params.qtable_name != "") {
        qtable_name = params.qtable_name + "_"
      }
      prefix = qtable_name + params.trim_mode + "_" + params.qtable_type +
        "_" + instrument + "_" + chemistry + "_" + software_version + "_" + 
        read_cycles + "_" + assay_mode + "_" + params.qtable_mapping_quality

      """
      aggregate_non_positional_qtables --qtables $qtables --tag $prefix --output-dir .
      echo 'tag ${prefix}'

      """
}

process MAKE_NON_POSITIONAL_QTABLE_TAR {

    cpus 1
    memory '2GB'

    publishDir enabled: params.publish_by_default.qtable_files,
               path:    "$params.publish_path/make_non_positional_qtable_tar",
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
      path("prelude_non_positional_qtables_*.tar.gz")

    script:
      archive_name = "prelude_non_positional_qtables_${params.pipeline_version}.tar.gz"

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
