/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process DQSPY {

  cpus 8
  memory '32GB'

  publishDir enabled: params.debug || params.verbose,
             path:    "$params.publish_path/diagnostics/dqspy",
             pattern: '*.csv',
             mode:    'copy'

  container "$params.registry/dqspy:$params.image_versions.dqspy"

  tag "$params.run_name"

  input:
    path(ssquant_ctrls)
    path(short_ctrls_truth_set)
    path(long_ctrls_truth_set)

  output:
  // Workflow extracts DQSPY.out[0] -> (all .csv) for downstream processes
    path("*.csv") //crucial order
    path("*.png") optional true
    path("*.html") optional true

  when:
    params.debug || params.run_by_default.dqspy

  script:

  def ctrls = ssquant_ctrls.collect{"${it}"}.join(' ')

  """

    mkdir tmp
    export PYTHON_EGG_CACHE=./tmp

    echo "Running DQSPY in ${params.mode} mode with methyltag ${params.methyltag}"

    dqs --outputdir ./ --control-truth-short $short_ctrls_truth_set \
    --control-truth-long $long_ctrls_truth_set \
    --ssquant-files $ctrls \
    --rule $params.mode \
    --methyltag $params.methyltag \

    if [[ $params.mode == "5bp" ]]; then
      ls *.html | while read file ; do mv \$file ${params.run_name}_\${file} ; done
    fi

  """
}
