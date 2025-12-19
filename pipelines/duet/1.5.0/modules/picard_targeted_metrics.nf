/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process PICARD_TARGETED_METRICS {

    cpus params.target_panel == "twist_methylome" ? 8 : 2
    memory params.target_panel == "twist_methylome" ? '32GB' : '8GB'

    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/diagnostics/picard_targeted_metrics/",
               pattern: '*.txt',
               mode:    'copy'

    container "$params.registry/gatk:$params.image_versions.gatk"

    tag "$sample_id"

    input:
      tuple val(sample_id), path(bam), path(bai), val(tag)
      path ref_genome_gz
      path ref_genome_fai
      path bait_intervals
      path target_intervals

    when:
      params.targeted

    output:
      path("*.txt")
      path("*.coverage_metrics")

    script:

      base = bam.baseName
      bai = bai ? bai : "${bam}.bai"
      ref_genome = ref_genome_gz.baseName

      header_filter = "-E '^@HD|^@SQ'"

	    genomes_per_ng = params.genomes[ params.ref_genome ].mean_genomes_per_ng ? params.genomes[ params.ref_genome ].mean_genomes_per_ng : ""

      """
      touch $bai
      gzip -f -d $ref_genome_gz

      samtools view -H ${bam} | grep ${header_filter} > bam_sq.dict


      for interval in ${bait_intervals} ${target_intervals}; do
          
          # Remove any existing header lines from the interval file and save to a temporary file.
          grep -v ${header_filter} "\$interval" > no_sq_intervals.list
          
          # Combine the BAM header (stored in bam_sq.dict) with the cleaned interval file.
          cat bam_sq.dict no_sq_intervals.list > "\${interval}.new"
          
          # Replace the original interval file with the new file.
          mv "\${interval}.new" "\$interval"
      done

      gatk CollectHsMetrics \
           I=${bam} \
           R=${ref_genome} \
           O=${base}.targeted_metrics.txt \
           BAIT_INTERVALS=${bait_intervals} \
           TARGET_INTERVALS=${target_intervals} \
           MINIMUM_MAPPING_QUALITY=20 \
           COVERAGE_CAP=1000 \
           PER_TARGET_COVERAGE=${base}.targeted_coverage.txt \
           NEAR_DISTANCE=500

      cp ${base}.targeted_metrics.txt ${base}.CollectHsMetrics.coverage_metrics
      echo 'tag ${sample_id}'

      echo 'genomes_per_ng ${genomes_per_ng}'
      if [ ! -z ${genomes_per_ng} ]; then echo ${genomes_per_ng} > ${base}.genomes_per_ng.txt; fi

      """

}
