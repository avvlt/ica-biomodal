/*
* Copyright (C) 2024-2025 biomodal Ltd. All rights reserved.
*/

process UMI_TOOLS_DEDUP {

    cpus 8
    memory '8GB'

    publishDir enabled: params.debug,
           path:    "$params.publish_path/diagnostics/umi_tools_${mode}/",
           pattern: '*dedup.bam*',
           mode:    'copy'
    

    container "$params.registry/biomodal_umitools:$params.image_versions.biomodal_umitools"

    tag "$sample_id ${interval_bed ? interval_bed.baseName : ''}"

    input:
      tuple val(sample_id), path(bam), path(bai), path(interval_bed)
      val(mode)

    output:
      tuple val(sample_id), path("*dedup.bam"), path("*dedup.bam.bai"), emit: markdup_bam
      path("*json") , emit: umi_stats, optional: true
      path("*log") , emit: dedup_log, optional: true
      path("*unmapped_read_count.txt") , emit: unmapped_reads, optional: true

    when:
      params.debug || params.run_by_default.dedup[mode]

    script:
        // do we need to merge bams before dedup? are we filtering based on a interval_bed file?
        merge_bams = bam instanceof List && bam.size() > 1
        // is interval_bed a path that exists?
        filter_bed = interval_bed ? true : false
        outputUnmappedReadCount = false

        out_bam = "${sample_id}.dedup.bam"

        additional_args = ""
        scoring_method = "sum-qual"
        if (params.prelude.override_sequencer == "ultima"){
          // ultima dedup settings
          additional_args = "--dedup-mode pos-3p --threshold-5p ${params.ultima_dedup_5p_edit_dist} --edit-distance-threshold ${params.ultima_dedup_3p_edit_dist} --shift-5-tag YS --shift-3-tag ZS "
          scoring_method = "sum-aligned-qual"
        }else if ( params.fragment_length_dedup){
          // fragment length dedup settings
          additional_args = "--dedup-mode integer-umi --umi-tag XL --threshold-5p 0 --edit-distance ${params.fragment_length_edit_dist}"
        }else if (params.umi){
          // umi dedup settings
          umi_output = filter_bed ? "${sample_id}.${interval_bed.baseName}" : "${sample_id}"
          additional_args = "--dedup-mode umi --umi-tag RX --output-stats ${umi_output} --method ${params.umi_tools_method} --edit-distance ${params.umi_edit_dist}"
        }else{
          exit 1, "Deduplication using biomodal_umitools requires either fragment_length_dedup or umi to be set to true"
        }



        // limit samtools sort to 33% of memory
        totalMemoryBytes = task.memory.toBytes() as BigDecimal
        numThreads = task.cpus as BigDecimal
        memoryPerThreadBytes = (totalMemoryBytes * 0.33) / numThreads
        memoryPerThreadMB = (memoryPerThreadBytes / (1024 * 1024)).setScale(0, BigDecimal.ROUND_DOWN).longValue()
                
        samtools_cpu = task.cpus > 1 ? (task.cpus *0.75).toInteger() : 1
        threads_arg = "-@ ${samtools_cpu}"
        file_size_limit_for_piped_sort = 100L * 1024L * 1024L * 1024L // 100GB

        // these options are mutually exclusive, exit if both are set
        if (merge_bams && filter_bed) {
            exit 1, "Cannot merge bams and filter based on a interval_bed file in a single process"
        }
        
        // is bam a single path or multiple paths?
        if (merge_bams) {
            // merge, then dedup
            bam_file_size = bam.sum { it.size() } as long
            in_bams = bam.collect{"${it}"}.sort().join(' ')
            cmd_prefix = "samtools merge ${threads_arg} -u - ${in_bams} | biomodal_umitools dedup --stdin -  "
            
        }else if(filter_bed){
          bam_file_size = bam.size() as long
          in_bams = bam
          out_bam = "${sample_id}.${interval_bed.baseName}.dedup.bam"
          cmd_prefix = "samtools view ${threads_arg} -h -L ${interval_bed} ${in_bams} | biomodal_umitools dedup --stdin -  "
          // if the interval interval_bed is the first interval interval_bed, then output the number of unmapped reads
          if (interval_bed.toString().contains("0000-scattered.interval_list")) {
            outputUnmappedReadCount = true
          }
        }
        else{
            // dedup
            bam_file_size = bam.size() as long
            in_bams = bam
            cmd_prefix = "biomodal_umitools dedup --stdin ${in_bams}  "
        }



        if (bam_file_size < file_size_limit_for_piped_sort) {
            cmd_suffix = "| samtools sort ${threads_arg} -m ${memoryPerThreadMB}M -o ${out_bam} -"
            sort_cmd = ""
            
        }else{
          // dont pipe into sort if the input bam is too large
            cmd_suffix = "--stdout ${sample_id}.umitools.tmp.bam"
            sort_cmd ="""
            samtools sort ${threads_arg} -o ${out_bam} ${sample_id}.umitools.tmp.bam
            """.stripIndent()
        }

        
        """

        # Catch any pipe failures
        set -o pipefail

        ls -lh

        #conditionally count unmapped reads
        if (${outputUnmappedReadCount} );
        then
          samtools view ${threads_arg} -c -f 4 ${in_bams} > ${sample_id}.unmapped_read_count.txt
        fi

        # run dedup
        ${cmd_prefix} \
            --log ${sample_id}_dedup.log \
            --no-sort-output \
            --output-duplicates \
            --unmapped-reads use \
            --scoring-method ${scoring_method} \
            ${additional_args} \
            ${cmd_suffix}

        #remove input BAMs
        rm ${in_bams}

        ${sort_cmd}

        samtools index ${threads_arg} ${out_bam}

        echo 'tag ${sample_id}'
        """
}
