/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

nextflow.enable.dsl=2

include {QUALIMAP_BAMQC as QUALIMAP} from '../modules/qualimap_bamqc'
include {DEEPTOOLS_PLOTFINGERPRINT} from '../modules/deeptools'
include {PICARD_GCBIAS} from '../modules/picard_gcbias'
include {LONG_CTRL_GENETIC_ACCURACY} from '../modules/long_ctrl_genetic_accuracy'
include {TSS_BIAS} from '../modules/tss_cov_bias'

workflow long_ctrl_stats {
  take:
    bam

  main:

    // This call can be removed once summary/pipeline report has been updated to parse
    // separate pUC19 and lambda files.
    long_ctrl_combined_samtools = Channel.empty()
    long_ctrl_seperate_samtools = Channel.empty()

    LONG_CTRL_GENETIC_ACCURACY(bam, params.ctrls_long_fasta, "Enterobacteriophage_lambda_NCBI_1993-04-28.genome",
      params.genetic_accuracy_map_quality, params.genetic_accuracy_base_quality, params.genetic_accuracy_ref_bases,
      params.genetic_accuracy_base_calls)

    LONG_CTRL_GENETIC_ACCURACY.out
    .map { long_ctrl_genetic_accuracy ->
           def (stats, positional_stats, log) = long_ctrl_genetic_accuracy
           return stats
         }
    .set { long_control_genetic_accuracy_summary }

    long_ctrl_combined_samtools
    .mix(long_control_genetic_accuracy_summary)
    .mix(long_ctrl_seperate_samtools)
    .collect()
    .set { summary }

  emit:
    summary
}

workflow genome_stats {

  take:
    bam

  main:

    genome_samtools = Channel.empty()

    tss_bed = Channel.empty()
    non_tss_bed = Channel.empty()
    if (params.ref_genome && params.genomes[ params.ref_genome ].tss_bed_500){
      tss_bed = params.genomes[ params.ref_genome ].tss_bed_500
    }
    if (params.ref_genome && params.genomes[ params.ref_genome ].tss_bed_5000_4000){
      non_tss_bed = params.genomes[ params.ref_genome ].tss_bed_5000_4000
    }

    TSS_BIAS(bam, tss_bed, non_tss_bed)

    qualimap_summary = Channel.empty()
    qualimap_reports = Channel.empty()

    DEEPTOOLS_PLOTFINGERPRINT(bam)
    DEEPTOOLS_PLOTFINGERPRINT.out
    .map { deeptools ->
           def (plot, metrics) = deeptools
           return metrics
         }
    .set { deeptools_plotfingerprint_summary }

    primary_assembly_bed = params.ref_genome ?
                           params.genomes[ params.ref_genome ].primary_assembly_bed ?: [] : []

    PICARD_GCBIAS(bam, params.genome_fasta, primary_assembly_bed)

    PICARD_GCBIAS.out
    .map { gcbias ->
           def (metrics, summary_metrics, plot, global_error) = gcbias
           return tuple(summary_metrics, global_error)
         }
    .collect()
    .set { picard_gcbias_summary }

    PICARD_GCBIAS.out
    .map { gcbias ->
           def (metrics, summary_metrics, plot, global_error) = gcbias
           return tuple(metrics)
         }
    .collect()
    .set { picard_gcbias_metrics }


    // Gather summary files from all modules
    genome_samtools
    .mix(qualimap_summary)
    .mix(TSS_BIAS.out)
    .mix(deeptools_plotfingerprint_summary)
    .mix(picard_gcbias_summary)
    .collect()
    .set { summary }

    qualimap_reports
    .mix(picard_gcbias_metrics)
    .collect()
    .set{ multiqc_metrics }


  emit:
    summary
    multiqc_metrics

}
