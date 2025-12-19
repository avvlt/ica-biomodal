/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

nextflow.enable.dsl=2

include {FASTQC as FASTQC_RAW; FASTQC as FASTQC_TRIMMED;
         FASTQC as FASTQC_RESOLVED} from '../modules/fastqc'

if ( params.prelude.override_sequencer == "ultima" ) {
     include {PRELUDE_ULTIMA as PRELUDE} from '../modules/prelude'
} else {
     include {PRELUDE} from '../modules/prelude'
}

include {BIOMODAL_COLLAPSE} from '../modules/biomodal_collapse'
include {SEQTK_SAMPLE} from '../modules/seqtk'
include {BWA_MEM2} from '../modules/bwa_mem2'
include {SAMTOOLS_MERGE_LANES} from '../modules/samtools_merge'
include {FLEXBAR_PRE_RESOLUTION} from '../modules/flexbar'
include {INLINE_UMIS; MERGE_INLINEUMI_STATS} from '../modules/inline_umis'
include {PRESEQ} from '../modules/preseq'
include {UMI_TOOLS_DEDUP as MERGE_LANES_UMI_DEDUP; UMI_TOOLS_DEDUP as ULTIMA_DEDUP ; UMI_TOOLS_DEDUP as MERGE_LANES_ULTIMA_DEDUP ;UMI_TOOLS_DEDUP} from '../modules/umi_tools_dedup'


workflow resolve_align {

take:
     raw_input_reads
     resolved_input_reads

main:

     reads = Channel.empty()

     // ****************************************************************************************

     if ( params.make_qtable ) {

          // Qtable orchestration involves samples of both 5bp and 6bp
          raw_input_reads
          .map { sample_pattern, sample_id, lane, read_pair, assay_mode ->
              return tuple(sample_pattern, sample_id, lane, read_pair) }
          .set { reads }

          raw_input_reads
          .map { sample_pattern, sample_id, lane, read_pair, assay_mode ->
            return tuple(sample_pattern, sample_id, assay_mode) }
          .unique()
          .set { sample_pattern_id_mode }
     }
     else if ( params.subsample.toInteger() > 0) {

          // Prior subsampling with SEQTK
          // TODO: Migrate subsampling capability to prelude 
          SEQTK_SAMPLE(raw_input_reads,params.subsample)
          reads = SEQTK_SAMPLE.out
     }
     else {

          reads = raw_input_reads
     }

     // ****************************************************************************************
     
     // This section enables the grouping of raw input samples by the number of lanes 
     // even if different samples have different numbers of lanes

     // This creates a tuple of (sample_id, group key for sample ID (including number of lanes))
     lane_counts = reads
          .map { sample_pattern, sample_id, lane, read_pair ->
               return tuple( sample_id, lane ) }
          .unique()
          .groupTuple()
          .map { sample_id, lane ->
               def gkey = groupKey(sample_id, lane.size())
          return tuple ( sample_id, gkey ) }

     // This replaces the sample_id with the group key, but calls it sample_id so that none
     // of the downstream functions have to change. This should mean that when the .groupTuple()
     // command is called during BWA_MEM, the size of each group is known.
     reads = lane_counts
          .map { tuple( it[0], *it) }                // Copies sample_id to both indices, 0 and 1
          .combine(reads, by: 1)
          .map { sample_id_old0, sample_id_old1, sample_id, sample_pattern, lane, read_pair ->
               return tuple( sample_pattern, sample_id, lane, read_pair ) }

     // ****************************************************************************************

     // Optional PRE-RESOLUTION hard trimming
     // TODO: Migrate this capability into prelude
     if ( params.flexbar_pre_trim_front > 0 || params.flexbar_pre_trim_length > 0 ) {
          FLEXBAR_PRE_RESOLUTION(reads, params.flexbar_pre_trim_front, params.flexbar_pre_trim_length)
          reads = FLEXBAR_PRE_RESOLUTION.out
     }

     // ****************************************************************************************

     // FASTQC_RAW is run on the raw input reads only

     reads
     .map { reads ->
          def mode = "raw"
          def (sample_pattern, sample_id, lane, read_pair) = reads
               return tuple(sample_pattern, sample_id, lane, read_pair, mode)
          }
     .set { raw_reads }

     FASTQC_RAW(raw_reads)
     fastqc_raw_summary = FASTQC_RAW.out.flatten()

     // ****************************************************************************************

     // Inline UMI processing will extract UMIs from the read sequence

     if ( params.inline_umi_length > 0 ) {
          INLINE_UMIS(reads, params.inline_umis)
          reads = INLINE_UMIS.out[0]
          stats_inline = INLINE_UMIS.out[4].collect()
          MERGE_INLINEUMI_STATS(stats_inline)
     }

     // ****************************************************************************************

     // Resolution using prelude converts raw read pairs into single-end resolved reads

     prelude_summary = Channel.empty()
     if (params.trim_mode == "prelude") {

           if ( params.make_qtable ) {
                reads
                .join(sample_pattern_id_mode, by: [0,1])
                .set { reads }
           } else {
                assay_mode = Channel.of(params.mode)
                reads
                .combine(assay_mode)
                .set { reads }
           }

          qtable_tar = Channel.of(params.qtables[params.qtable_type][params.trim_mode].qtable_file)

          reads
          .combine(qtable_tar)
          .set { reads }

          PRELUDE(reads)

          PRELUDE.out.resolved_reads
          .map { prelude ->
               def mode = "resolved"
               def (sample_pattern, sample_id, lane, resolved_reads) = prelude
               return tuple(sample_pattern, sample_id, lane, resolved_reads, mode)
          }
          .set { resolved_reads }

          PRELUDE.out.resolved_reads
          .map { prelude ->
               def (sample_pattern, sample_id, lane, resolved_reads) = prelude
               return tuple(sample_id, lane, resolved_reads)
          }
          .set { resolved_reads_to_align }
          prelude_summary = PRELUDE.out.stats

          if (params.compare_resolution_strategies){

               // Optional comparison of resolution strategies

               // Join reads with resolved_reads
               reads
               .map { in_reads ->
                    def (sample_pattern, sample_id, lane, read_pair, qtables) = in_reads
                    return tuple(sample_id, lane, read_pair)
               }
               .join(resolved_reads_to_align, by: [0, 1]) // Join on sample_id and lane
               .set { comparison_reads }

               BIOMODAL_COLLAPSE(comparison_reads)
          }

     // ****************************************************************************************

     } else if (params.trim_mode == "hartwig"){

          // Resolution using Hartwig

          reads
          .map { in_reads ->
               def tmp = []
               def (sample_pattern, sample_id, lane, read_pair, qtables) = in_reads
               return tuple(sample_id, lane, read_pair, tmp)
          }
          .set { reads_to_collapse }

          BIOMODAL_COLLAPSE(reads_to_collapse)

          resolved_reads = Channel.empty()

          BIOMODAL_COLLAPSE.out.resolved_reads
          .map { collapse_out ->
               def (sample_id, lane, resolved_reads) = collapse_out
               return tuple(sample_id, lane, resolved_reads)
          }
          .set { resolved_reads_to_align }

     } else {

          System.out.println("Unexpected value for trim_mode parameter: $params.trim_mode")
          System.out.println("Allowed options: prelude hartwig")
          System.out.println("fastp and cutadapt options have been deprecated")
          System.exit(0)

     }

     // ****************************************************************************************

     // Determine the lane count for each sample_id from the raw input reads

     resolved_reads_to_align
     .map { sample_id, lane, resolved_reads ->
            return tuple ( sample_id, sample_id.getGroupSize(), lane, resolved_reads ) }
     .set { resolved_reads_to_align }

     // ****************************************************************************************   

     // This section enables the grouping of PRE-RESOLVED input samples by the number of lanes 
     // even if different samples have different numbers of lanes

     // This creates a tuple of (sample_id, group key for sample ID (including number of lanes))
     pre_resolved_lane_counts = resolved_input_reads
          .map { sample_pattern, sample_id, lane, reads ->
               return tuple( sample_id, lane ) }
          .unique()
          .groupTuple()
          .map { sample_id, lane ->
               def gkey = groupKey(sample_id, lane.size())
          return tuple ( sample_id, gkey ) }
     pre_resolved_lane_counts.view()
     
     // This replaces the sample_id with the group key, but calls it sample_id so that none
     // of the functions below have to change. This should mean that when the .groupTuple()
     // command is called during BWA_MEM, the size of each group is known.
     resolved_input_reads_to_align = pre_resolved_lane_counts
          .map { tuple( it[0], *it) }                 // Copies sample_id to both indices, 0 and 1
          .combine(resolved_input_reads, by: 1)
          .map { sample_id_old0, sample_id_old1, sample_id, sample_pattern, lane, reads ->
               return tuple( sample_pattern, sample_id, lane, reads ) }
     resolved_input_reads_to_align.view()

     resolved_input_reads_to_align
     .map { sample_pattern, sample_id, lane, resolved_reads ->
            return tuple ( sample_id, sample_id.getGroupSize(), lane, resolved_reads ) }
     .set { resolved_input_reads_to_align }
     resolved_input_reads_to_align.view()

     // ****************************************************************************************

     // Raw input reads that have been resolved are combined with 
     // pre-resolved reads provided as an input

     resolved_reads_to_align
     .mix(resolved_input_reads_to_align)
     .set { reads_to_align }

     // ****************************************************************************************

     // FASTQC_RESOLVED is run on the resolved raw input reads, and on the pre-resolved input reads

     resolved_input_reads
     .map { resolved_input_reads ->
          def mode = "resolved"
          def (sample_pattern, sample_id, lane, resolved_reads) = resolved_input_reads
          return tuple(sample_pattern, sample_id, lane, resolved_reads, mode)
     }
     .set { pre_resolved_reads_for_fastqc }

     pre_resolved_reads_for_fastqc
     .mix(resolved_reads)
     .set { resolved_reads_for_fastqc }

     FASTQC_RESOLVED(resolved_reads_for_fastqc)
     fastqc_resolved_summary = FASTQC_RESOLVED.out.flatten()

     // ****************************************************************************************

     // Alignment and lane-merging

     // BWAMEM2 now extracts the number of lanes from the sample_id groupKey
     // - if there's only one lane, the output BAM does not include the lane ID.

     BWA_MEM2(reads_to_align, params.bwa_mem2_ref)

     BWA_MEM2.out[0]
     .map { bwa_mem ->
          def (sample_id, bam, bai) = bwa_mem
          return tuple(sample_id, bam, bai)
          }
     .groupTuple()
     .set{ bams_by_lane }

     
     bams_by_lane
     .filter { it[0].getGroupSize() > 1 }
     .map { bams_by_lane ->
               def (sample_id, bam, bai) = bams_by_lane
               return tuple(sample_id, bam, bai, [])
          }
     .set { bams_to_merge }

     // Channel of BAMS from single-lane samples
     single_lane_bams = bams_by_lane
          .filter { it[0].getGroupSize() == 1 }
          // access bam and bai from groupTuple structure
          .map { bams_by_lane ->
               def sample_id = bams_by_lane[0]
               def bam = bams_by_lane[1][0]
               def bai = bams_by_lane[2][0]
               return tuple(sample_id, bam, bai, [])
          }


         // Channel of BAMS from multi-lane samples
     umi_stats = Channel.empty()
     if (!params.dedup_by_contigs && 
          (params.umi || params.fragment_length_dedup) && 
          params.umi_tools_dedup){

          MERGE_LANES_UMI_DEDUP(bams_to_merge, "merged")
          merge_lanes_out = MERGE_LANES_UMI_DEDUP.out.markdup_bam

          UMI_TOOLS_DEDUP(single_lane_bams, "merged")
          single_lane_bams = UMI_TOOLS_DEDUP.out.markdup_bam

          MERGE_LANES_UMI_DEDUP.out.umi_stats
          .mix(UMI_TOOLS_DEDUP.out.umi_stats)
          .collect()
          .set { umi_stats }

     }else if ((
          !params.dedup_by_contigs && 
          params.prelude.override_sequencer =="ultima" && 
          params.umi_tools_dedup
     )){
          
          ULTIMA_DEDUP(single_lane_bams, "merged")
          single_lane_bams = ULTIMA_DEDUP.out.markdup_bam

          MERGE_LANES_ULTIMA_DEDUP(bams_to_merge, "merged")
          merge_lanes_out = MERGE_LANES_ULTIMA_DEDUP.out.markdup_bam

     }else{

          // SAMTOOLS_MERGE_LANES run on multi-lane samples only
          // If bams_to_merge is empty, this produces no output...

          
          // remove unnecessary fields from single_lane_bams/bams_to_merge
          single_lane_bams
          .map { bams_by_lane ->
               def (sample_id, bam, bai, _) = bams_by_lane
               return tuple(sample_id, bam, bai)
          }.set { single_lane_bams }
          
          bams_to_merge
          .map { bams_by_lane ->
               def (sample_id, bam, bai, _) = bams_by_lane
               return tuple(sample_id, bam, bai)
          }.set { bams_to_merge }

          SAMTOOLS_MERGE_LANES(bams_to_merge)
          merge_lanes_out = SAMTOOLS_MERGE_LANES.out[0]
     }

     

     // ...therefore it is mixed into the single_lane_bams channel
     // (rather than the other way around), because the single_lane_bams
     // channel will always exist, even if empty.
     single_lane_bams
     .mix(merge_lanes_out)
     .set { bam_for_downstream_analysis }

     // ****************************************************************************************

     // PRESEQ estimates library complexity from the pre-dedup BAM

     PRESEQ(bam_for_downstream_analysis, params.genome_bed, "aligned")

     // ****************************************************************************************

     // Stats/metrics files from each module are collected to be passed to downstream summary reports

     samtools_aligned_stats = Channel.empty()

     // Gather summary files for emission
     fastqc_raw_summary
     .mix(prelude_summary)
     .mix(fastqc_resolved_summary)
     .mix(samtools_aligned_stats)
     .mix(PRESEQ.out[0])
     .mix(umi_stats)
     .collect()
     .set { summary_files }

     PRESEQ.out[1]
     .set { multiqc_files }

     // If params.debug then summary_files is added to multiqc_files in main.nf
     if (!params.debug) {
          multiqc_files
          .mix(prelude_summary)
          .collect()
          .set { multiqc_files }
     }    

     // ****************************************************************************************

    emit:
      bam_for_downstream_analysis
      summary_files
      multiqc_files

}
