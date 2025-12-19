/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/


process PRESEQ {

    cpus 4
    memory '8GB'

    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/diagnostics/preseq_bound_pop/",
               pattern: '*.preseq.bound_pop.txt',
               mode:    'copy'
    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/diagnostics/preseq_bound_pop/",
               pattern: '*.preseq.txt',
               mode:    'copy'

    container "$params.registry/preseq_bound_pop:$params.image_versions.preseq_bound_pop"
    
    tag "$sample_id"

    input:
      tuple val(sample_id), path(bam), path(bai)
      path(genome_bed)
      val(tag)

    when:
      params.use_preseq || params.run_by_default.preseq_bound_pop

    output:
      path("*.preseq.bound_pop.txt")
      path("*.preseq.txt")

    script:

      if( bam.size() > 30.GB ){
        lc_extrap_command = "preseq lc_extrap -v -D -B"
      }else{
        lc_extrap_command = "preseq lc_extrap -v -B"
      }
      """
      samtools quickcheck -v ${bam} && echo "samtools quickcheck ${bam} = ok" || exit 1

      ## filter for genome mapped reads
      samtools view -@ ${task.cpus} \
        -@ ${task.cpus} \
        -F ${params.bamlet.discard_flags} \
        -q ${params.bamlet.min_map_qual} \
        -L ${genome_bed} \
        --remove-flags 1024 \
        -b -o ${bam.baseName}.genome.bam ${bam}
        
      samtools index -@ ${task.cpus} ${bam.baseName}.genome.bam

      preseq bound_pop -Q -v -B -o ${bam.baseName}.genome.preseq.bound_pop.txt ${bam.baseName}.genome.bam
      ${lc_extrap_command} ${bam.baseName}.genome.bam -r 42 -o ${bam.baseName}.genome.preseq.txt

      """

}
