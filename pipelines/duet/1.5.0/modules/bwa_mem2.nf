/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process BWA_MEM2 {

    // Mouse reference genomes require elevated resources
    cpus params.ref_genome == "GRCm38" ? 32 : 16
    memory params.ref_genome == "GRCm38" ? '128GB' : '64GB'

    publishDir enabled: params.debug || params.publish_by_default.bwa_mem,
               path:    "$params.publish_path/diagnostics/bwa_mem",
               pattern: '*.bam',
               mode: 'copy'
    publishDir enabled: params.debug || params.publish_by_default.bwa_mem,
               path:    "$params.publish_path/diagnostics/bwa_mem",
               pattern: '*.bai',
               mode: 'copy'

    container "$params.registry/bwa_mem2:$params.image_versions.bwa_mem2"

    tag "$sample_id, $lane"

    input:
      tuple val(sample_id), val(num_lanes), val(lane), path(fastq)
      path(bwa_ref)

    output:
      tuple val(sample_id), path('*.bam'), path('*.bai')
      path("*markdup_stats.txt") optional true

    when:
      params.debug || params.run_by_default.bwa_mem2

    shell:

      ref_id = bwa_ref.getBaseName(3)
      def perform_dedup = params.dedup_genome || params.dedup_long_ctrls

      
      // markdup_cmd is used to determine whether to run samtools markdup or not
      // markdup should be run in single lane non-umi samples
      if (num_lanes == 1 && (params.umi || params.fragment_length_dedup || params.prelude.override_sequencer == "ultima" || params.dedup_by_contigs || !perform_dedup)) {
        bam_file_tag = "${sample_id}"
        markdup_cmd = "-o ${bam_file_tag}.bam"
      } else if (num_lanes == 1) {
        bam_file_tag = "${sample_id}.dedup"
        stats_file = "${sample_id}.samtools_markdup_stats.txt"

        markdup_cmd = "-u | samtools markdup -@ ${task.cpus} -f ${stats_file} - ${bam_file_tag}.bam"

      } else {
        bam_file_tag = "${sample_id}_${lane}"
        markdup_cmd = "-o ${bam_file_tag}.bam"
      }

      """
      gunzip -f !{bwa_ref}
      tar -xf !{bwa_ref.getBaseName()}
      ls -lhtr

      id_lane=\$(zcat !{fastq} | head -1 | cut -d: -f3-4 | sed 's/:/./')
      if [[ -z "\${id_lane// }" || "\$id_lane" == *" "*  || "\$id_lane" == *\$'\\t'* ]]; then
        echo "Error: id_lane contains tabs, spaces or is empty"
        id_lane=1
      fi
      read_group="@RG\\\\tID:\${id_lane}\\\\tPL:ILLUMINA\\\\tPU:\${id_lane}.${sample_id}\\\\tLB:${sample_id}\\\\tSM:${sample_id}"
      echo \$read_group

      # We want to ensure that any failures when piping to samtools sort are caught
      set -o pipefail

      bwa-mem2 mem -t !{task.cpus} \
              -K 100000000 -Y \
              -R \${read_group} \
              -C \
              ${ref_id}.fa \
              !{fastq} | \
              samtools sort -@ !{task.cpus} ${markdup_cmd}

      #Add RX tag to alignments if reads have UMIs
      if [[ !{params.umi} == "true" ]]
      then
      	samtools view -@ !{task.cpus} -h ${bam_file_tag}.bam | awk '/^@/ {print;next} {N=split(\$1,n,":");print \$0 "\tRX:Z:" n[N]}' | samtools view -@ !{task.cpus} -Sb > umi_${bam_file_tag}.bam
      	mv umi_${bam_file_tag}.bam ${bam_file_tag}.bam
      fi

      samtools index -@ !{task.cpus} ${bam_file_tag}.bam

      echo 'tag ${bam_file_tag}'

      """

}
