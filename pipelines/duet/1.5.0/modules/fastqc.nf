/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process FASTQC {

    cpus 2
    memory '4GB'

    publishDir "$params.publish_path/diagnostics/fastqc_reports",
               pattern: "*fastqc.html",
               mode: 'copy'
    publishDir "$params.publish_path/diagnostics/fastqc_reports/logs",
               pattern: "*fastqc_data.txt",
               mode: 'copy'
    publishDir "$params.publish_path/diagnostics/fastqc_reports/logs",
               pattern: "*summary.txt",
               mode: 'copy'

    container "$params.registry/fastqc:$params.image_versions.fastqc"

    tag "$sample_id, $lane"

    input:
      tuple val(sample_pattern), val(sample_id), val(lane), path(reads), val(mode)

    when:
      ( params.debug \
      || ( mode == "raw"      && params.run_by_default.fastqc.raw      ) \
      || ( mode == "trimmed"  && params.run_by_default.fastqc.trimmed  ) \
      || ( mode == "resolved" && params.run_by_default.fastqc.resolved ) ) \
      && params.ultima_cram_input == false

    output:
      tuple path("*fastqc.html"), path("*fastqc_data.txt"), path("*summary.txt")

    script:

      // Create a string of form "sample1_R1.fastq.gz sample1_R2.fastq.gz"
      reads_string = reads.toString()

      """

        fastqc ${reads_string} -t ${task.cpus}

        for read in $reads_string; do

          # Define basename, e.g. sample1_R1.fastq.gz --> sample1_R1
          # Assumes that file ends on either .fastq.gz or .fq.gz
          basename=\${read%.*.*}

          # FastQC generates a .html file and a .zip file. The .zip has additional outputs
          unzip \${basename}_fastqc.zip

          # Copy files from zip directory and add ${mode} tag to output names
          cp \${basename}_fastqc/fastqc_data.txt \${basename}_${mode}.fastqc_data.txt
          cp \${basename}_fastqc/summary.txt \${basename}_${mode}.fastqc_summary.txt
          mv \${basename}_fastqc.html \${basename}_${mode}.fastqc.html

        done

        echo 'tag ${sample_id} ${lane}'

      """

}
