/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

nextflow.enable.dsl=2

include {PICARD_TARGETED_METRICS} from '../modules/picard_targeted_metrics'
include {DEEPTOOLS_TARGETED_FRIP} from '../modules/deeptools'
include {BAMLET as TARGETED_BAM} from '../modules/bamlet'

workflow targeted_analysis {

take:
	bamlet_genome
	baits
	targets
	targeted_bait_bed

main:

	PICARD_TARGETED_METRICS(bamlet_genome, params.genome_fasta,
		params.genome_fasta_fai, baits, targets)

	DEEPTOOLS_TARGETED_FRIP(bamlet_genome, targeted_bait_bed)
	DEEPTOOLS_TARGETED_FRIP.out
		.map { frip_results ->
			def (png_file, txt_file) = frip_results
			return txt_file
			}
		.set { frip_metrics }

	bamlet_genome
		.map { genome_bam ->
			def (sample_id, dedup_bam, dedup_bai, tag) = genome_bam
			return tuple(sample_id, dedup_bam, dedup_bai)
			}
		.set { genome_bam }

	PICARD_TARGETED_METRICS.out[0]
		.set { picard_targeted }
	PICARD_TARGETED_METRICS.out[1]
		.set { targeted_multiqc }

	TARGETED_BAM(genome_bam, targeted_bait_bed, "targeted", [])
	TARGETED_BAM.out
	.map { bamlet_targets ->
				 def (sample_id, bam, bai) = bamlet_targets
				 return tuple(sample_id, bam, bai, "genome")
	}
	.set { genome_bam_for_downstream_analysis }

emit:
	picard_targeted
	targeted_multiqc
	genome_bam_for_downstream_analysis
	frip_metrics
}
