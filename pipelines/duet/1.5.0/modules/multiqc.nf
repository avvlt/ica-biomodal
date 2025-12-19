/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process MULTIQC {

    cpus 2
    memory '8GB'

    publishDir path:    "$params.publish_path/reports/",
               pattern: '*.html',
               mode:    'copy',
               saveAs:   { file -> { "${params.run_name}_multiqc_report.html" }}
    publishDir enabled: params.debug,
               path:    "$params.publish_path/diagnostics/multiqc/",
               pattern: '*.txt',
               mode:    'copy'

    container "$params.registry/multiqc:$params.image_versions.multiqc"

    tag "$params.run_name"

    input:
      path(summary_files)

    output:
      file "multiqc_report.html"
      file "multiqc_data"
    when:
      params.debug || params.run_by_default.multiqc

    script:
      sample_name_remove = [".genome.$params.ref_genome"]
      """
      ls -lh 
      
      multiqc . --cl-config "{extra_fn_clean_exts: $sample_name_remove}" -c /app/multiqc_config.yml --template biomodal
      """
}
