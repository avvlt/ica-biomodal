/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/


process MERGE_UMI_STATS {

  cpus 2
  memory '2GB'

  publishDir "${params.publish_path}/diagnostics/umi_tools_${mode}/", pattern: '*umi_stats.json', mode: 'copy'

  container "${params.registry}/python3:${params.image_versions.python3}"

  tag "${sample_id}"

  input:
  tuple val(sample_id), path(umi_stat_summaries)
  val mode

  output:
  path "${sample_id}_umi_stats.json"

  script:

  def summaries_str = umi_stat_summaries.collect { "${it}" }.join(' ')

  """
  #!/usr/bin/env bash
      
      merge_umi_stats.py -i ${summaries_str} -s ${sample_id} -o .
  """
}

process MERGE_MBIAS_STATS {

  cpus 4
  memory '4GB'

  publishDir "${params.publish_path}/diagnostics/epiquant_mbias/", pattern: '*.tsv', mode: 'copy'

  container "${params.registry}/python3:${params.image_versions.python3}"

  tag "${sample_id}"

  input:
  tuple val(sample_id), path(tmp_mbias_pkls)

  output:
  path "*.tsv"

  script:
  //bam name extracted from interval files
  bam_basename = tmp_mbias_pkls[0].baseName

  mod_list = "modC"
  if (params.mode == "6bp") {
    mod_list += " mC hmC"
  }

  """
  #!/usr/bin/env bash
        echo 'merging the following files: ${tmp_mbias_pkls}'

        prefix=`echo ${bam_basename} | sed -r 's/\\.[0-9]+-scattered.interval_list//g' | sed -r 's/\\.(modC|mC|hmC)_mbias//g'`
        merge_mbias_stats.py -i ${tmp_mbias_pkls} -o . \
        --modifications ${mod_list}  --output-prefix \$prefix

      echo 'tag ${sample_id}'

      """
}
