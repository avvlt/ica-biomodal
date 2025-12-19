#!/usr/bin/env nextflow
/*
* Copyright (C) 2024-2025 biomodal Ltd. All rights reserved.
*/

nextflow.enable.dsl=2

include {validation_checks} from './workflows/validation_checks'
include {resolve_align} from './workflows/resolve_align'
include {bamlet} from './workflows/bamlet_v2'
include {long_ctrl_stats as bam_stats_long_ctrl;
         genome_stats as bam_stats_genome } from './workflows/bam_analysis'
include {internal_analysis} from './workflows/internal_analysis'
include {variant_calling} from './workflows/variant_calling'
include {summary} from './workflows/summary'
include {mbias} from './workflows/mbias'
include {epiquant_ctrls as epiquant_short_ctrl; epiquant_ctrls as epiquant_long_ctrl} from './workflows/epiquant_v2'
include {epiquant_genome} from './workflows/epiquant_v2'
include {REFERENCE_EDITOR} from './modules/reference_editor'

workflow {
  validation_checks()

  resolve_align(validation_checks.out.raw_input_reads, validation_checks.out.resolved_input_reads)

  resolve_align.out[0]
  .set { bams }

  resolve_align.out[1]
  .set { resolve_align_summary }

  bamlet_output = Channel.empty()
  primary_assembly_bam = Channel.empty()

  primary_assembly_bed = params.ref_genome ?
                         params.genomes[ params.ref_genome ].primary_assembly_bed ?: [] : []

  // perform BAMLET workflow and set primary_assembly_bam
  // if no primary_assembly_bed is provided, use the genome_bam
  // this is done inside the bamlet workflow (bamlet.out.genome_bam is primary_assembly_bam if available)
  // bamlet() outputs two bams, genome_bam and genome_primary_assembly_bam


  bamlet(bams)
  // this will be the primary_assembly_bam (if present)
  primary_assembly_bam = bamlet.out.genome_bam
  bamlet_output = bamlet.out

  bam_stats_genome(primary_assembly_bam)
  bam_stats_long_ctrl(bamlet_output.long_ctrl_bam)

  if(params.run_internal_analysis) {
    internal_analysis(primary_assembly_bam)
    internal_analysis.out
    .set { internal_analysis_summary }
  }
  else {
    internal_analysis_summary = Channel.empty()
  }

  variant_calling(primary_assembly_bam)
  
  // if variant aware quantification is active, run REFERENCE EDITOR and join the input tuples
  if (params.variant_aware_quantification && params.call_germline_variants) {
    primary_assembly_bam
    .map { primary_assembly_bam ->
      def (sample_id, dedup_bam, dedup_bai, mode) = primary_assembly_bam
      return tuple(sample_id,
                    dedup_bam, dedup_bai,
                    params.genome_chroms, params.genome_chrom_sizes, "genome")
    }
    .set { epiquant_genome_input}

    primary_assembly_bam
    .map { primary_assembly_bam ->
      def (sample_id, dedup_bam, dedup_bai, mode) = primary_assembly_bam
      return tuple(sample_id,
                    dedup_bam, dedup_bai, "genome")
    }
    .set { epiquant_genome_input}

    REFERENCE_EDITOR(variant_calling.out, params.genome_fasta, params.genome_fasta_fai,
                                          params.genome_dict, params.genome_bed)
    epiquant_genome_input.join(REFERENCE_EDITOR.out[0])
    .set { epiquant_genome_input}
     epiquant_genome_input.join(REFERENCE_EDITOR.out[0])
    .set { epiquant_genome_input}
  }

  // otherwise, use standard reference for quantification
  else {
    primary_assembly_bam
    .map { primary_assembly_bam ->
      def (sample_id, dedup_bam, dedup_bai, mode) = primary_assembly_bam
      return tuple(sample_id,
                    dedup_bam, dedup_bai,
                    params.genome_chroms, params.genome_chrom_sizes, "genome",
                    params.genome_fasta, params.genome_fasta_fai)
    }
    .set { epiquant_genome_input}

    primary_assembly_bam
    .map { primary_assembly_bam ->
      def (sample_id, dedup_bam, dedup_bai, mode) = primary_assembly_bam
      return tuple(sample_id, dedup_bam, dedup_bai, "genome",
                    params.genome_fasta, params.genome_fasta_fai)
       }
       .set{ epiquant_genome_input }

  }

  // These empty channel declarations are currently necessary in case epiquant.v1 = false
  // but can be removed once the summary module from modality is introduced
  epiquant_summary_all_csvs = Channel.empty()
  summary_coverage_cg_csvs = Channel.empty()

  mbias(primary_assembly_bam, bamlet_output.long_ctrl_bam)
  mbias.out[0] //[0] is mbias genome fwd
  .mix(mbias.out[2]) // [2] is mbias lambda fwd
  .mix(mbias.out[4]) // [4] is mbias pUC19 fwd
  .flatten()
  .collect()
  .set {mbias_tsvs}

  epiquant_genome(epiquant_genome_input)

  epiquant_genome.out.summarize_coverage
  .set {summary_coverage_cg_csvs}

  epiquant_genome.out.summarize_summary
  .set {epiquant_summary_all_csvs}

  stats_short_ctrls = Channel.empty()

  if( params.analyse_short_ctrls ){

    bamlet_output.short_ctrl_bam
    .map { bamlet_short_ctrl ->
         def (sample_id, bam, bai) = bamlet_short_ctrl
         return tuple(sample_id, bam, bai, "ctrls")
       }
    .set { short_ctrl_bam }

    bamlet_output.short_ctrl_bam
    .map { bamlet_short_ctrl ->
         def (sample_id, bam, bai) = bamlet_short_ctrl
         return tuple(sample_id, bam, bai,"short_ctrl",
                      params.ctrls_short_fasta, params.ctrls_short_fai)
    }
    .set { epiquant_short_ctrl_input }

    epiquant_short_ctrl(epiquant_short_ctrl_input)

    epiquant_short_ctrl.out.quant
    .map { it[0] } // mapping to use the tsv file only
    .set { epiquant_short_ctrl_tsv }
  
}

bamlet_output.long_ctrl_bam
.map { long_ctrl_bam ->
         def (sample_id, bam, bai, mode) = long_ctrl_bam
         return tuple(sample_id, bam, bai,"long_ctrl", 
                      params.ctrls_long_fasta, params.ctrls_long_fai)
      }
.set { epiquant_long_ctrl_input }

epiquant_long_ctrl(epiquant_long_ctrl_input)

epiquant_long_ctrl.out.quant
.map { it[0] } // mapping to use the tsv file only
.set { epiquant_long_ctrl_tsv }
  
// Gather epiquant quantification tsv for ctrls
  epiquant_short_ctrl_tsv
  .mix(epiquant_long_ctrl_tsv)
  .collect()
  .set { epiquant_ctrls }

  // Gather summary files from all workflows
  resolve_align_summary
  .mix(bamlet_output.summary_files)
  .mix(bam_stats_genome.out[0])
  .mix(internal_analysis_summary)
  .mix(epiquant_summary_all_csvs)
  .mix(summary_coverage_cg_csvs)
  .mix(stats_short_ctrls)
  .mix(bam_stats_long_ctrl.out)
  .mix(bamlet_output.picard_targeted)
  .mix(bamlet_output.umi_metrics)
  .mix(variant_calling.out[1])
  .collect()
  .set { summary_files }

  // Gather reports files from all picard and qualimap
  resolve_align.out[2]
  .mix(bamlet_output.multiqc_files)
  .mix(bam_stats_genome.out[1])
  .mix(epiquant_summary_all_csvs)
  .mix(mbias_tsvs)
  .mix(bamlet_output.picard_targeted)
  .collect()
  .set{multiqc_files}

  if (params.debug) {
      multiqc_files
      .mix(resolve_align_summary)
      .collect()
      .set{multiqc_files}
  }

   summary(summary_files, epiquant_ctrls, mbias_tsvs, multiqc_files)

}
