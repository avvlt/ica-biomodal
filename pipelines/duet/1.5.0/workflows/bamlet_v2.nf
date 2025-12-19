/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

nextflow.enable.dsl=2

include {BAMLET} from '../modules/bamlet'
include {BAM_TO_CRAM as PUBLISH_CRAMS} from '../modules/bam_to_cram'
include {dedup_intervals} from './dedup_intervals'
include {PICARD_TARGETED_METRICS} from '../modules/picard_targeted_metrics'
include {QUALIMAP_BAMQC} from '../modules/qualimap_bamqc'
include {DEEPTOOLS_TARGETED_FRIP} from '../modules/deeptools'
include {UMI_TOOLS_DEDUP as ULTIMA_DEDUP_LONG_CTRL} from '../modules/umi_tools_dedup'

workflow bamlet {

  take:

     bam

  main:

    //make empty channels
    umi_stats = Channel.empty()
    umi_metrics = Channel.empty()
    unmapped_read_count = []

    if (!params.dedup_genome && !params.dedup_long_ctrls){
      // no deduplication requested
      dups_marked_bam = bam

    }else if (params.dedup_by_contigs){

      // perform deduplication by contigs
      dedup_intervals(bam, "merged")

      dedup_intervals.out.deduped_genome_bam
          .map { dedup_genome ->
          def (sample_id, dedup_bam, dedup_bai) = dedup_genome
            return tuple(sample_id, dedup_bam, dedup_bai, "genome")
        }
        .set{ dups_marked_bam }

      dedup_intervals.out.umi_stats
      .set{ umi_stats }

      dedup_intervals.out.unmapped_reads
      .filter { file -> file.exists() }
      .set{ unmapped_read_count }

    }  else{
      // if non-UMI duplicates are marked in resolve_align.nf
      dups_marked_bam = bam
    }


   // Initialize primary_assembly_bed as empty array
   def primary_assembly_bed = []
   def targeted_bait_bed = []
   def blacklist_bed = []
   def tss_bed = []

   // If primary_assembly_bed is specified in the parameters, create a channel with the path
   if (params.ref_genome && params.genomes[ params.ref_genome ]?.primary_assembly_bed) {
      primary_assembly_bed = params.genomes[ params.ref_genome ].primary_assembly_bed
  }
   // set params for targeted mode
   if( params.targeted ) {

    if( params.target_panel ) {
      println "Running in targeted mode with panel ${params.target_panel}"

      // Check if panel exists in the config file
        if (params.target_panel && params.target_panels &&
            !params.target_panels.containsKey(params.target_panel)) {exit 1,
            "The provided panel '${params.target_panel}' is not in config." +
            "Panels are ${params.target_panels.keySet().join(', ')}"
      } else {
        println "Using target panel ${params.target_panel}"
      }

        targeted_bait      = params.target_panel ?
                            params.target_panels[ params.target_panel ].targeted_bait ?: [] : []
        targeted_target    = params.target_panel ?
                            params.target_panels[ params.target_panel ].targeted_target ?: [] : []
        targeted_bait_bed  = params.target_panel ?
                            params.target_panels[ params.target_panel ].targeted_bait_bed ?: [] : []

      } else {
        targeted_bait = params.targeted_bait
        targeted_target = params.targeted_target
        targeted_bait_bed = params.targeted_bait_bed
      }

  }

  // Set blacklist_bed if it is specified in the parameters
      if(params.blacklist && params.blacklist_bed) {
       blacklist_bed = params.blacklist_bed
    } else if (params.blacklist){
       blacklist_bed = params.ref_genome ? params.genomes[ params.ref_genome ].blacklist_bed ?: [] : []
    }


    // run BAMLET to generate filtered bamlets
    bamlet_stats = Channel.empty()
    non_primary_assembly_bam = Channel.empty()
    targeted_bam = Channel.empty()

    BAMLET(dups_marked_bam,params.genome_bed,params.ctrls_short_bed,params.ctrls_long_bed, primary_assembly_bed, targeted_bait_bed, blacklist_bed, unmapped_read_count)
    if (params.bamlet.verbosity >0 ){
      bamlet_stats = BAMLET.out[0]
    }


    // set outputs

    bamlet_genome_output = BAMLET.out[1] // will be primary assembly if present

    bamlet_genome_output
    .map { bamlet_genome_output ->
            def (sample_id, dedup_bam, dedup_bai) = bamlet_genome_output
            return tuple(sample_id, dedup_bam, dedup_bai, "genome")
    }
    .set { bamlet_genome_output_w_tag }

    bamlet_short_ctrl_output = BAMLET.out[2]

    BAMLET.out[3].set{bamlet_long_ctrl_output}
    
    if (params.long_control_depth) {
      // a full depth AND downsampled long control bamlet is written
      // filter just the downsampled one

      bamlet_long_ctrl_output
        .transpose() // flattens any nested lists
        .filter { it[1].toString().contains(".${params.long_control_depth}X")}
        .set{bamlet_long_ctrl_output}

      if (params.prelude.override_sequencer == "ultima"){
        bamlet_long_ctrl_output = bamlet_long_ctrl_output.map { X ->
              def (sample_id, bam_ctrl, bai_ctrl) = X
              return tuple(sample_id, bam_ctrl, bai_ctrl, [])
        }
        ULTIMA_DEDUP_LONG_CTRL(bamlet_long_ctrl_output, "long_ctrl_utlima")
        bamlet_long_ctrl_output = ULTIMA_DEDUP_LONG_CTRL.out.markdup_bam
      }
    } 


    // run qualimap on genome bamlets

    QUALIMAP_BAMQC(bamlet_genome_output_w_tag)
    QUALIMAP_BAMQC.out
    .map { qualimap ->
           def (sample_id, genome_results, report_txt, tabulated_csv) = qualimap
           return tuple(genome_results, tabulated_csv)
         }
    .set { qualimap_summary }

    QUALIMAP_BAMQC.out
    .map { qualimap ->
           def (sample_id, genome_results, report_txt, tabulated_csv) = qualimap
           return tuple(report_txt)
         }
    .set { qualimap_reports }


    if (params.targeted){

        // run picard targeted metrics
        PICARD_TARGETED_METRICS(bamlet_genome_output, params.genome_fasta,params.genome_fasta_fai, targeted_bait, targeted_target)
        PICARD_TARGETED_METRICS.out[0].set{picard_targeted}
        PICARD_TARGETED_METRICS.out[1].set{targeted_multiqc}


        DEEPTOOLS_TARGETED_FRIP(bamlet_genome_output_w_tag, targeted_bait_bed)
        DEEPTOOLS_TARGETED_FRIP.out.set{frip_metrics}



        targetedBAM = BAMLET.out[4]
        // publish targeted bamlets to CRAM
        if (params.publish_crams || params.run_internal_analysis){
          PUBLISH_CRAMS(targetedBAM, params.genome_fasta, params.genome_fasta_fai)
        }
        targetedBAM
        .map { targetedBAM ->
              def (sample_id, dedup_bam, dedup_bai) = targetedBAM
              return tuple(sample_id, dedup_bam, dedup_bai, "targeted")
      }
      .set { genome_bam_for_downstream_analysis }

    } else {

    // not in targeted mode
    picard_targeted = Channel.empty()
    targeted_multiqc = Channel.empty()
    frip_metrics = Channel.empty()

    // publish genome bamlets to CRAM
    if (params.publish_crams || params.run_internal_analysis){
      PUBLISH_CRAMS(bamlet_genome_output, params.genome_fasta, params.genome_fasta_fai)
    }

    bamlet_genome_output
    .map { bamlet_genome_output ->
            def (sample_id, dedup_bam, dedup_bai) = bamlet_genome_output
            return tuple(sample_id, dedup_bam, dedup_bai, "genome")
    }
    .set { genome_bam_for_downstream_analysis }
  }

    bamlet_long_ctrl_output
    .map { bamlet_long_ctrl ->
            def (sample_id, dedup_bam, dedup_bai) = bamlet_long_ctrl
            return tuple(sample_id, dedup_bam, dedup_bai, "ctrls_long")
    }
    .set { long_ctrl_bam_for_downstream_analysis }

    // mix together output stats files
    bamlet_stats
    .mix(qualimap_summary)
    .mix(frip_metrics)
    .mix(umi_stats)
    .set { summary_files }

    bamlet_stats
    .mix(frip_metrics)
    .mix(qualimap_reports)
    .set { multiqc_files }

 emit:

    genome_bam = genome_bam_for_downstream_analysis
    short_ctrl_bam = bamlet_short_ctrl_output
    long_ctrl_bam = long_ctrl_bam_for_downstream_analysis
    summary_files
    multiqc_files
    picard_targeted
    umi_metrics
}
