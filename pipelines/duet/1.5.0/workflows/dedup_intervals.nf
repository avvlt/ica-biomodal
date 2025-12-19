/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

nextflow.enable.dsl=2

include {SPLIT_INTERVALS} from '../modules/split_intervals'
include {UMI_TOOLS_DEDUP as UMI_TOOLS_DEDUP_INTERVAL } from '../modules/umi_tools_dedup'
include {SAMTOOLS_MERGE_INTERVALS} from '../modules/samtools_merge'
include {MERGE_UMI_STATS} from '../modules/stats_merge'

workflow dedup_intervals {

  take:

     bam
     mode

  main:

    // define empty channels
    umi_stats = Channel.empty()
    unmapped_reads = Channel.empty()
    unmapped_reads = Channel.empty()

    region = ""

    // genome dict to use for SplitIntervals
    genome_dict = params.genome_ctrls_dict

    SPLIT_INTERVALS(genome_dict, region, params.gvcf_scatter_count)
    bed_intervals = SPLIT_INTERVALS.out[1].flatten()

    bam
    .combine(bed_intervals)
    .set{ bam_intervals }


    // Dedup subsetted bams
    UMI_TOOLS_DEDUP_INTERVAL(bam_intervals, mode)

    // Merge deduped interval bams
    UMI_TOOLS_DEDUP_INTERVAL.out[0]
    .map { deduped_interval ->
      def (sample_id, bam, bai, dedup_summary) = deduped_interval
        return tuple(sample_id, bam)
    }
    .groupTuple(size: params.gvcf_scatter_count, remainder : true)
    .set { bams_to_merge }

    // get unmapped read count from first interval
    UMI_TOOLS_DEDUP_INTERVAL.out.unmapped_reads
    .filter { file -> file.exists() }
    .set { unmapped_reads }


    SAMTOOLS_MERGE_INTERVALS(bams_to_merge)
    SAMTOOLS_MERGE_INTERVALS.out
    .set{ deduped_genome_bam }

    if(params.umi) {
      UMI_TOOLS_DEDUP_INTERVAL.out.umi_stats
      .map { umi_dedup ->
        def umi_stats = umi_dedup
        def sample_id = umi_stats.getSimpleName()
        return tuple(sample_id, umi_stats)
      }
      .groupTuple(size: params.gvcf_scatter_count, remainder : true)
      .set { umi_stats_to_merge }

      MERGE_UMI_STATS(umi_stats_to_merge, mode)
      MERGE_UMI_STATS.out
      .set{ umi_stats }

    } 

    // prinln channel contents
    deduped_genome_bam
    .map { it -> println("dedup_intervals.nf: dedup_genome_bam = ${it}") }

    umi_stats
    .map { it -> println("dedup_intervals.nf: umi_stats = ${it}") }

    unmapped_reads
    .map { it -> println("dedup_intervals.nf: unmapped_reads = ${it}") }

    emit:

       deduped_genome_bam
       umi_stats
       unmapped_reads

}
