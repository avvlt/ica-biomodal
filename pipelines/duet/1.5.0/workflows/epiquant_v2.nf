/*
* Copyright (C) 2024-2025 biomodal Ltd. All rights reserved.
*/

nextflow.enable.dsl=2
include { EPIQUANT_BAM2ZARR } from '../modules/epiquant_bam2zarr'
include { MODALITY_EXPORT } from '../modules/modality_export'
include { JOIN_ZARR_STORES } from '../modules/join_zarr_stores'

// workflow for running epiquant on long and short controls
workflow epiquant_ctrls {

  take:
    epiquant_input

  main:


    // Controls are only analysed in CG context
    contexts = Channel.of("CG")

    epiquant_combined_input = contexts.combine(epiquant_input)
    epiquant_combined_input.flatten()

    EPIQUANT_BAM2ZARR(epiquant_combined_input)

    MODALITY_EXPORT(EPIQUANT_BAM2ZARR.out)

    // Join the sample stores    
    EPIQUANT_BAM2ZARR.out.store
      .map{sample_stores ->
      def (context, sample_id, mode, sample_zarrz) = sample_stores
      return tuple(context, mode, sample_zarrz) 
      }
    .groupTuple()
    .map { grouped ->
          def (context, mode_list, sample_zarrz) = grouped
          return tuple(context, mode_list[0], sample_zarrz)  
      }
    .set { epiquant_concat_zarr_input }

    JOIN_ZARR_STORES(epiquant_concat_zarr_input)

  emit:
    quant = MODALITY_EXPORT.out.quant
    epiquant_zarr_store = EPIQUANT_BAM2ZARR.out.store
}


// workflow for running epiquant on genome
workflow epiquant_genome {
  take:
    epiquant_input

  main:
    if (!params.targeted){
      quant_bed = params.genome_bed
    } else {
       if( params.target_panel ) {

          // Check if panel exists in the config file
          if (params.target_panel && params.target_panels &&
             !params.target_panels.containsKey(params.target_panel)) {exit 1,
              "The provided panel '${params.target_panel}' is not in config." +
              "Panels are ${params.target_panels.keySet().join(', ')}"
          } else {
            println "Using target panel ${params.target_panel}"
          }

       quant_bed     = params.target_panel ?
                            params.target_panels[ params.target_panel ].targeted_bait_bed ?: false : false

       } else {
          quant_bed = params.targeted_bait_bed
       }
    }

    // establish the list of contexts to work with
    if (params.chg_chh_contexts){
      contexts = Channel.of("CG", "CHG", "CHH")
    } else {
      contexts = Channel.of("CG")
    }

    // Check if the requested genome is not in the config file
    if (!params.genomes.containsKey(params.ref_genome)) {
        exit 1, "The requested genome '${params.ref_genome}' is not in config. \
        Available genomes are ${params.genomes.keySet().join(', ')}"
    }

    epiquant_combined_input = contexts.combine(epiquant_input)

    EPIQUANT_BAM2ZARR(epiquant_combined_input)

    MODALITY_EXPORT(EPIQUANT_BAM2ZARR.out)

    // Join the sample stores
    EPIQUANT_BAM2ZARR.out.store
      .map{sample_stores ->
      def (context, sample_id, mode, sample_zarrz) = sample_stores
      return tuple(context, mode, sample_zarrz)
      }
    .groupTuple()
    .map { grouped ->
          def (context, mode_list, sample_zarrz) = grouped
          return tuple(context, mode_list[0], sample_zarrz)  
      }
    .set { epiquant_concat_zarr_input }

    JOIN_ZARR_STORES(epiquant_concat_zarr_input)
    

emit:
    epiquant_zarr_store = EPIQUANT_BAM2ZARR.out.store
    joined_zarr_store = JOIN_ZARR_STORES.out.store
    quant = MODALITY_EXPORT.out.quant
    summarize_coverage = MODALITY_EXPORT.out.cpg_cov
    summarize_summary = MODALITY_EXPORT.out.summarize


}
