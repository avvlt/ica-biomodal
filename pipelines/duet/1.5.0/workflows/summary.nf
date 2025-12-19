/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

nextflow.enable.dsl=2

include {PIPELINE_REPORT} from '../modules/pipeline_report'
include {DQSPY} from '../modules/dqspy'
include {MULTIQC} from '../modules/multiqc'

workflow summary{

take:
  summary_files
  ssquant_ctrls
  mbias_tsvs
  multiqc_files

main:

  ground_truth_ctrls_long = params.methylated_lambda ? 
    params.ctrls_long_dqs : params.ctrls_long_reversed_dqs

  DQSPY(ssquant_ctrls, params.ctrls_short_dqs, ground_truth_ctrls_long)

 // Extract just the first output - paths to all generated .csv data
  DQSPY.out[0]
  .set{dqspy_stats}

  summary_files
  .mix(
    dqspy_stats
    .flatten()
    .filter{ !(it.name.contains("all_positional_abundance")) },
    mbias_tsvs
    .flatten()
    .filter{ it.name.contains("mbias_weighted_rmsd") }
   )
  .collect()
  .set { pipeline_report_input }


  if (file(params.meta_file).exists()){
    pipeline_report_input
    .mix(Channel.fromPath(params.meta_file))
    .collect()
    .set { pipeline_report_input }
  }

  if (file(params.demuxqc_file).exists()){
    pipeline_report_input
    .mix(Channel.fromPath(params.demuxqc_file))
    .collect()
    .set { pipeline_report_input }
  }
  
  PIPELINE_REPORT(pipeline_report_input)
  PIPELINE_REPORT.out
  .map { pipeline_report ->
         def (all_metrics_csv, summary_csv, xlsx, metrics_def) = pipeline_report
         return all_metrics_csv }
  .set { pipeline_report_csv }

  multiqc_files
  .mix(
    dqspy_stats
    .flatten()
    .filter{ it.toString() =~ /merged_abundance.csv/ }
    )
  .mix(pipeline_report_csv)
  .collect()
  .set { multiqc_files }

  if (params.debug || params.run_by_default.multiqc_positional_abundance) {
  multiqc_files
  .mix(
    dqspy_stats
    .flatten()
    .filter{ it.toString() =~ /all_positional_abundance.csv/ }
    )
  .collect()
  .set { multiqc_files }
  }

  MULTIQC(multiqc_files)

}
