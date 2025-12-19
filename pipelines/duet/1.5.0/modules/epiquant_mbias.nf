/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/


def get_mod_list(pipeline_mode, context) {
    if (pipeline_mode == "5bp" || context != "CG" ){
      return "C"
    } else if (pipeline_mode == "6bp"  ){
      return "C m h"
    } else {
      return ""
    }
}


process EPIQUANT_MBIAS {

  cpus 4
  memory '4GB'

  publishDir enabled: params.debug || params.verbose,
              path:    "$params.publish_path/diagnostics/epiquant_mbias/$mbias_mode",
              pattern: '*.tsv',
              mode:    'copy'
  container "$params.registry/epiquant_legacy:$params.image_versions.epiquant_legacy"

  tag "${sample_id}-${context}-${read_end}"
  input:
    tuple val(sample_id), path(bam), path(bam_index), val(mbias_mode), path(genome_bed), val(context), val(read_end)
    val(contig)

  output:
    path("*.tsv")
    val(context)

  when:
    params.debug || params.run_by_default.epiquant_mbias

  script:

    bam_basename = bam.baseName

    // set mod_list based on methyltag and mode
    mod_list = get_mod_list(params.mode, context)

    //Extract mode i.e., if run is 5bp or 6bp
    pipeline_mode = "${params.mode}"
    additional_args =""
    if (contig == "lambda"){
      // filter bed, so it just contains Enterobacteriophage_lambda_NCBI_1993-04-28.genome
      bed_file = "lambda.bed"
      filter_bed_cmd = "awk 'BEGIN {OFS=\"\\t\"} {if (\$1 == \"Enterobacteriophage_lambda_NCBI_1993-04-28.genome\") print \$0}' ${genome_bed.name} > lambda.bed"
      prefix = "${sample_id}.lambda"
    }else if (contig == "puc19"){
      // filter bed, so it just contains pUC19.genome
      bed_file = "puc19.bed"
      filter_bed_cmd = "awk 'BEGIN {OFS=\"\\t\"} {if (\$1 == \"pUC19\") print \$0}' ${genome_bed.name} > puc19.bed"
      prefix = "${sample_id}.puc19"
    }else{
      filter_bed_cmd = ""
      bed_file = "${genome_bed.name}"
      prefix = "${bam_basename}"
    }


    if (read_end == "3-prime") {
      additional_args += "  --from-read-3-prime-end"
      prefix += ".read-3-end"
    }
    if (params.mbias_cigar_string_aware) {
      additional_args += "  --cigar-aware-mode"
    }




    refresh_bam_index = ''
    if (task.executor in params.cloud_executors) {
        refresh_bam_index = "touch " + bam_index
    }

  """
    ${refresh_bam_index}
    ${filter_bed_cmd}

    echo "Running EPIQUANT_MBIAS ${mbias_mode}, context: ${context}, read-end: ${read_end}"

    epiquant --output-dir . --modifications ${mod_list} --prefix $prefix \
    mbias \
    --input-bam $bam \
    --context $context \
    --genome-bed $bed_file \
    --mode $pipeline_mode \
    --cpu-count ${task.cpus} \
    --chunk-size 10000000 \
    $additional_args

  echo 'tag ${sample_id} ${read_end} ${context}'

  """
}
