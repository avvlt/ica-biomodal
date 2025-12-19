/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process SPLIT_INTERVALS {

    cpus 1
    memory '4GB'

    container "$params.registry/gatk:$params.image_versions.gatk"
    
    tag "${ref_genome_dict.baseName}"

    input:
      path(ref_genome_dict)
      val(region)
      val(scatter_count)

    when:
      params.dedup_by_contigs || params.use_gvcf

    output:
      path("*-scattered.interval_list")
      path("*-scattered.interval_list.bed")

    script:

      // We don't use more that 75% of total memory for the Java heap
      // in order to avoid memory exhaustion
      max_heap_size = task.memory.mega.intdiv(4) * 3

      regions_flag = ""
      if (region != ""){
        regions_flag = "-L ${region}"
      }

      """
          # Downstream processes run faster if the order of contigs is shuffled
          grep "^@SQ" ${ref_genome_dict} | sort -R >  randomised_sequences.txt
          grep -v "^@SQ" ${ref_genome_dict} > headers.txt
          cat headers.txt randomised_sequences.txt > randomised.dict

          gatk --java-options -Xmx${max_heap_size}m SplitIntervals \
                   --sequence-dictionary randomised.dict $regions_flag \
                   --scatter-count ${scatter_count} \
                   --subdivision-mode BALANCING_WITHOUT_INTERVAL_SUBDIVISION_WITH_OVERFLOW \
                   -O .

          # Convert interval lists to bed for subsetting of bams
          interval_lists=(\$(ls *.interval_list))
          for intervals in \${interval_lists[@]}; do
            gatk --java-options -Xmx${max_heap_size}m IntervalListToBed \
              -I \$intervals \
              -O \${intervals}.bed
          done
      """
}
