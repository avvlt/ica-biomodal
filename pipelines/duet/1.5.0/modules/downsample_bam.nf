/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process DOWNSAMPLE_BAM {

    cpus 2
    memory '2GB'

    publishDir enabled: params.debug,
               path:    "$params.publish_path/diagnostics/downsampled_${mode}/",
               pattern: "*.bam",
               mode:    'copy'
    publishDir enabled: params.debug,
               path:    "$params.publish_path/diagnostics/downsampled_${mode}/",
               pattern: "*.bai",
               mode:    'copy'

    container "$params.registry/samtools:$params.image_versions.samtools"
    
    tag "$sample_id"

    input:
      tuple val(sample_id), path(bam), path(bai)
      val(downsampling_depth)
      val(mode)

    output:
      tuple val(sample_id), path("*X.bam"), path("*X.bam.bai")

    when:
        params.debug || params.run_by_default.downsample[mode]

    shell:
      '''

      samtools coverage !{bam} > !{bam.baseName}.cov

      cat !{bam.baseName}.cov
      awk '(NR>1) {print \$1, !{downsampling_depth} / \$7 }' !{bam.baseName}.cov | while read -r line; do
        contig=$(echo \$line | cut -d' ' -f1)
        scaler=$(echo \$line | cut -d' ' -f2)
        if [[ $scaler < 1 ]]; then
          samtools view -@ !{task.cpus} -h -b --subsample $scaler !{bam} $contig > ${contig}.!{downsampling_depth}x.bam
        else
          samtools view -@ !{task.cpus} -h -b !{bam} $contig > ${contig}.!{downsampling_depth}x.bam
        fi
      done

      samtools merge -@ !{task.cpus} -f -o !{bam.baseName}.!{downsampling_depth}X.bam *.!{downsampling_depth}x.bam
      samtools index -@ !{task.cpus} !{bam.baseName}.!{downsampling_depth}X.bam

      echo 'tag !{sample_id}'

      '''
}
