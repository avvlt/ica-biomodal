/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/
process INLINE_UMIS {

    cpus 16
    memory '32GB'
    disk '500 GB'

    publishDir enabled: params.debug || params.verbose || params.publish_by_default.inline_umis,
               path:    "$params.publish_path/diagnostics/inline_umis/",
               pattern: "*.fastq.gz",
               mode: 'copy'
    publishDir enabled: params.debug || params.verbose || params.publish_by_default.inline_umis,
               path:    "$params.publish_path/diagnostics/inline_umis/",
               pattern: "*.txt",
               mode: 'copy'
    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/diagnostics/inline_umis/",
               pattern: "*.yaml",
               mode: 'copy'
    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/diagnostics/inline_umis/",
               pattern: "*.csv",
               mode: 'copy'

    container "$params.registry/inline_umis:$params.image_versions.inline_umis"

    tag "$sample_id, $lane"

    input:
      tuple val(sample_pattern), val(sample_id), val(lane),
            path(reads)
      path(inline_umi_list)

    output:
      tuple val(sample_pattern), val(sample_id), val(lane),
            path("*.inline-umis.fastq.gz")
      path("*.discarded.fastq.gz"), optional: true
      path("*umi_counts.txt")
      path("*.yaml")
      path("*.csv")

    script:

      """
      zgrep -A1 @ ${reads[0]} | grep -Ev '@|-' | \
        cut -c1-${params.inline_umi_length} | sort | \
        uniq -c | sort -h -r > ${sample_pattern}_R1_raw_inline_umi_counts.txt
      zgrep -A1 @ ${reads[0]} | grep -Ev '@|-' | \
        cut -c\$((${params.inline_umi_length}+1)) | sort | \
        uniq -c | sort -h -r > ${sample_pattern}_R1_raw_base_after_umi_counts.txt

      zgrep -A1 @ ${reads[1]} | grep -Ev '@|-' | \
        cut -c1-${params.inline_umi_length} | \
        sort | uniq -c | sort -h -r > ${sample_pattern}_R2_raw_inline_umi_counts.txt
      zgrep -A1 @ ${reads[1]} | grep -Ev '@|-' | \
        cut -c\$((${params.inline_umi_length}+1)) | \
        sort | uniq -c | sort -h -r > ${sample_pattern}_R2_raw_base_after_umi_counts.txt

      run_inline_umis \
            --r1 ${reads[0]} \
            --r2 ${reads[1]} \
            --umi_list_filepath ${inline_umi_list} \
            --output_prefix ${sample_pattern} \
            --umi_length ${params.inline_umi_length} \
            --cpu-count ${task.cpus} \
            --read_2_umi_methylation ${params.read_2_umi_methylation} \
            ${params.umis_to_discard ? "--umis_to_discard " + params.umis_to_discard : ''}

      zgrep @ ${sample_pattern}_R1.inline-umis.fastq.gz | cut -f1 -d' ' | rev | \
        cut -c -${params.inline_umi_length} | \
        rev | sort | uniq -c | sort -h -r > ${sample_pattern}_resolved_inline_umi_counts.txt

      """
}



process MERGE_INLINEUMI_STATS {

    cpus 1
    disk '100 GB'

    publishDir enabled: params.debug || params.publish_by_default.inline_umis,
               path:    "$params.publish_path/inline_umis/",
               pattern: "*merged.csv",
               mode: 'copy'
    container "$params.registry/python3:$params.image_versions.python3"

    input:
      path(stats)

    output:
      path("*merged.csv")

    script:

      """
      merge_inlineumis_stats.py

      """
}
