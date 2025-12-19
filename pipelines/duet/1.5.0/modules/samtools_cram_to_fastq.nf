/*
* Copyright (C) 2025 biomodal Ltd. All rights reserved.
*/

process SAMTOOLS_CRAM_TO_FASTQ_PAIRED {

    cpus 16
    memory '16GB'
    disk '1000GB'

    publishDir enabled: params.debug || params.publish_by_default.cram_to_fastq,
               path:    "$params.publish_path/diagnostics/cram_to_fastq/",
               pattern: '*.fastq.gz',
               mode:    'copy'

    container "$params.registry/samtools:$params.image_versions.samtools"
    tag "$sample_id"

    input:
      tuple val(sample_pattern), val(sample_id), val(lane), path(read_pairs)

    output:
      tuple val(sample_pattern), val(sample_id), val(lane), path("*.fastq.gz")


    script:

      r1_file = read_pairs[0]
      r2_file = read_pairs[1]

      """
        samtools fastq -@ ${task.cpus.toInteger()/2} -T t0,tp -0 ${r1_file.baseName}.fastq.gz $r1_file &
        samtools fastq -@ ${task.cpus.toInteger()/2} -T t0,tp -0 ${r2_file.baseName}.fastq.gz $r2_file &
        wait
        echo "finished converting crams to fastq"
      """

}

process SAMTOOLS_CRAM_TO_FASTQ_SINGLE {

    cpus 8
    memory '16GB'
    disk '1000GB'

    publishDir enabled: params.debug || params.publish_by_default.cram_to_fastq,
               path:    "$params.publish_path/diagnostics/cram_to_fastq/",
               pattern: '*.fastq.gz',
               mode:    'copy'
               
    container "$params.registry/samtools:$params.image_versions.samtools"
    tag "$sample_id"

    input:
      tuple val(sample_pattern), val(sample_id), val(lane), path(input_file)

    output:
      tuple val(sample_pattern), val(sample_id), val(lane), path("*.fastq.gz")


    script:

      """
        samtools fastq -@ {task.cpus} -T t0,tp -0 ${input_file.baseName}.fastq.gz $input_file &
        wait
        echo "finished converting crams to fastq"
      """

}