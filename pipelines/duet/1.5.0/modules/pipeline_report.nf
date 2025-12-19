/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process PIPELINE_REPORT {
   cpus 1
   memory '1GB'

   publishDir "$params.publish_path/diagnostics/",
              pattern: '*all_metrics.csv',
              mode: 'copy'
   publishDir "$params.publish_path/reports/",
              pattern: '*Summary.csv',
              mode: 'copy'
   publishDir "$params.publish_path/reports/",
              pattern: '*Summary.xlsx',
              mode: 'copy'
   publishDir "$params.publish_path/reports/",
              pattern: '*Metrics_Definitions.csv',
              mode: 'copy'
   publishDir "$params.publish_path/reports/",
              pattern: '*Summary.html',
              mode: 'copy'

   container "$params.registry/pipeline_report:$params.image_versions.pipeline_report"

   tag "$params.run_name"

   input:
     path(summary_files)

   output:
     tuple path("*all_metrics.csv"), path("*Summary.csv"), path("*Summary.xlsx"), path("*Metrics_Definitions.csv"), path("*Summary.html")

   when:
     params.debug || params.run_by_default.pipeline_report

   script:

     report_spec = ""
     if (params.debug || params.run_internal_analysis){
        report_spec = "-j internal"
     }
     else {
        report_spec = "-j report_spec.json"
     }

     mode_spec = "modC"

     if(params.mode == "6bp"){
        mode_spec = "evoC"
      }

     run_name = params.run_name + "_duet-" + mode_spec
     run_rule = mode_spec



     meta_file_parameter = !(file(params.meta_file).exists()) ? "" : "-m " + file(params.meta_file).name

     """
        echo "Executing pipeline_report..."

        bash file_path.sh report_spec.json report_config.yaml

        echo "params.pipeline_version: $params.pipeline_version"
        echo "params.run_name: $params.run_name"
        echo "params.mode: $params.mode"
        echo "params.meta_file: $params.meta_file"

        python -m pipeline_report.main $report_spec \
                                    $meta_file_parameter \
                                    -c report_config.yaml \
                                    -v $params.pipeline_version \
                                    -r $run_name \
                                    --rule $run_rule
     """
}
