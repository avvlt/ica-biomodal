/*
* Copyright (C) 2024-2025 biomodal Ltd. All rights reserved.
*/

nextflow.enable.dsl=2

include {GENETIC_ACCURACY as GENETIC_ACCURACY_ALL;
         GENETIC_ACCURACY as GENETIC_ACCURACY_ACCEPTABLE;
         GENETIC_ACCURACY as GENETIC_ACCURACY_RESCUED
        } from '../modules/genetic_accuracy'

workflow internal_analysis {

  take:
    bam

  main:

    species = params.ref_genome ? params.genomes[ params.ref_genome ].species ?: false : false

    // Check all genetic accuracy parameters have been found before running module
    if (species) {

      // Identify from metadata which samples are from a GIAB truth set and return the reference file paths
      if (file(params.meta_file).exists()){        
          genetic_accuracy_samples = Channel.fromPath(params.meta_file)
                                  .splitCsv()
                                  .filter{ it[0] == "sample_id" ||
                                            it[0] == "Input DNA" ||
                                            it[0] == "DNA Type" ||
                                            it[0] == "Modification" }
                                  .toList()
                                  .transpose()
                                  .unique()
                                  .filter{ it[0] && it[0] != "sample_id" }
                                  .map {
                                    sample_id = it[0].replace("_","-")
                                    input_dna = it[1] ? it[1] : ""
                                    dna_type = it[2] ? it[2] : ""
                                    modification = it[3] ? it[3] : ""
                                    giab_type = input_dna + dna_type + modification
                                    matcher = giab_type =~ /NA\d{5}/
                                    genetic_accuracy_truth_set = matcher ? matcher[0] : "default"

                                    reference_genome = params.genomes[ params.ref_genome ][ genetic_accuracy_truth_set ] ?
                                        params.genomes[ params.ref_genome ][ genetic_accuracy_truth_set ].genome_fasta_masked ?: [] : []
                                    reference_high_conf_bed = params.genomes[ params.ref_genome ][ genetic_accuracy_truth_set ] ?
                                        params.genomes[ params.ref_genome ][ genetic_accuracy_truth_set ].high_conf_bed ?: [] : []

                                    return tuple(sample_id, reference_genome, reference_high_conf_bed)
                                  }
                                  .filter{ reference_genome && reference_high_conf_bed }
                                  .unique()

          // Create channel with bams only for these files
          bam
            .join(genetic_accuracy_samples)
            .set { bam_genetic_accuracy_samples }

      }
      else {

        // If there is no metafile, use the default
        reference_genome = params.genomes[ params.ref_genome ][ "default" ] ?
                           params.genomes[ params.ref_genome ][ "default" ].genome_fasta_masked ?: [] : []
        reference_high_conf_bed = params.genomes[ params.ref_genome ][ "default" ] ?
                                  params.genomes[ params.ref_genome ][ "default" ].high_conf_bed ?: [] : []

        default_truth_set = Channel.of(tuple (reference_genome, reference_high_conf_bed))

        bam.combine(default_truth_set)
           .set { bam_genetic_accuracy_samples }

      }


      genetic_accuracy_chrom = params.ref_genome ? params.genomes[ params.ref_genome ].genetic_accuracy_chrom ? params.genomes[ params.ref_genome ].genetic_accuracy_chrom : false : false

      if (genetic_accuracy_chrom && !params.targeted) {

        GENETIC_ACCURACY_ALL(bam_genetic_accuracy_samples,
          params.genetic_accuracy_map_quality, params.genetic_accuracy_base_quality, genetic_accuracy_chrom,
          params.genetic_accuracy_ref_bases, params.genetic_accuracy_base_calls, "all")

        if ( params.genetic_accuracy_stratify ) {

          GENETIC_ACCURACY_ACCEPTABLE(bam_genetic_accuracy_samples,
            params.genetic_accuracy_map_quality, params.genetic_accuracy_base_quality, genetic_accuracy_chrom,
            params.genetic_accuracy_ref_bases, params.genetic_accuracy_base_calls, "acceptable")

          GENETIC_ACCURACY_RESCUED(bam_genetic_accuracy_samples,
            params.genetic_accuracy_map_quality, params.genetic_accuracy_base_quality, genetic_accuracy_chrom,
            params.genetic_accuracy_ref_bases, params.genetic_accuracy_base_calls, "rescued")
        }

        GENETIC_ACCURACY_ALL.out
        .map { genetic_accuracy ->
               def (stats, positional_stats, log) = genetic_accuracy
               return stats
        }
        .set { genetic_accuracy_summary }

      } else {
        genetic_accuracy_summary = Channel.empty()
      }
    } else {
      genetic_accuracy_summary = Channel.empty()
    }

    // Note that any other internal analysis modules added here in future that DO NOT require NA12878
    // (or alternative) need to use the "bam" channel, not the "bam_genetic_accuracy_samples" channel.

    // Gather summary files from all modules
    // Not entirely necessary at the moment but good to future-proof?
    genetic_accuracy_summary
    .collect()
    .set { summary }

  emit:
    summary

}
