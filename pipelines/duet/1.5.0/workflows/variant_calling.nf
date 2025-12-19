/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

nextflow.enable.dsl=2

include {SPLIT_INTERVALS} from '../modules/split_intervals'
include {HAPLOTYPE_CALLER} from '../modules/haplotype_caller'
include {MUTECT2} from '../modules/mutect2'
include {ASM} from '../modules/asm'
include {MERGE_ASM_OUTPUTS} from '../modules/asm'
include {GENOMICS_DB_IMPORT} from '../modules/genomics_db_import'
include {GENOTYPE_GVCFS} from '../modules/genotype_gvcfs'
include {MERGE_JOINT_VCFS} from '../modules/merge_joint_vcfs'
include {SOMATIC_VARIANT_METRICS} from '../modules/somatic_variant_metrics'
include {GERMLINE_VARIANT_METRICS} from '../modules/germline_variant_metrics'


workflow variant_calling {

  take:
    bam

  main:

    variant_calling_metrics = Channel.empty()

    if (!params.variant_aware_quantification) {

      output_ref_files = null
    }

    if (!params.targeted){
      variant_calling_region = params.variant_calling_region
      variant_calling_regions = []
    } else {
      variant_calling_region = ""

      if( params.target_panel ) {

        // Check if panel exists in the config file
        if (params.target_panel && params.target_panels &&
           !params.target_panels.containsKey(params.target_panel)) {exit 1,
            "The provided panel '${params.target_panel}' is not in config." +
            "Panels are ${params.target_panels.keySet().join(', ')}"
        } else {
          println "Using target panel ${params.target_panel}"
        }
        variant_calling_regions     = params.target_panel ?
                          params.target_panels[ params.target_panel ].targeted_bait_bed ?: false : false
      } else {
        variant_calling_regions = params.targeted_bait_bed
      }
    }

    germline_vcfs = Channel.empty()
    genome_bed = params.genome_bed

    if (params.genomes[ params.ref_genome ].primary_assembly_bed){
      genome_bed = params.genomes[ params.ref_genome ].primary_assembly_bed
    } 

    if (params.call_germline_variants) {

      if (params.use_gvcf) {

        HAPLOTYPE_CALLER(bam, params.genome_fasta, params.genome_fasta_fai,
                        params.genome_dict, genome_bed, variant_calling_region, variant_calling_regions)

        germline_vcfs = germline_vcfs.mix(HAPLOTYPE_CALLER.out[0])

        HAPLOTYPE_CALLER.out[0].flatten().filter( ~/.*vcf.*/ ).collect().set { gvcfs }
        HAPLOTYPE_CALLER.out[2].first().set { filtered_genome_dict }

        SPLIT_INTERVALS(filtered_genome_dict, variant_calling_region, params.gvcf_scatter_count)
        intervals = SPLIT_INTERVALS.out[0].flatten()

        GENOMICS_DB_IMPORT(gvcfs, intervals, params.variant_calling_region)

        GENOTYPE_GVCFS(GENOMICS_DB_IMPORT.out, params.genome_fasta, params.genome_fasta_fai,
                       params.genome_dict, filtered_genome_dict)

        MERGE_JOINT_VCFS(GENOTYPE_GVCFS.out.collect(), filtered_genome_dict)

        bam
        .map { bam_out ->
        def (sample_id, dedup_bam, dedup_bai, tag) = bam_out
        return tuple(sample_id, dedup_bam, dedup_bai)
        }
        .set { bam_asm }

        germline_vcf = MERGE_JOINT_VCFS.out[1].combine(Channel.from("joint_genotyping_vcf"))
        bam_vcf_asm = bam_asm.combine(germline_vcf)

        ASM(bam_vcf_asm, params.mode)
        variant_calling_metrics
          .mix(ASM.out[2])
          .set { variant_calling_metrics }

        MERGE_ASM_OUTPUTS(ASM.out[0].collect(), params.mode)
      }
      else {

        HAPLOTYPE_CALLER(bam, params.genome_fasta, params.genome_fasta_fai,
                      params.genome_dict, genome_bed, variant_calling_region, variant_calling_regions)

        bam
        .map { bam_out ->
        def (sample_id, dedup_bam, dedup_bai, tag) = bam_out
        return tuple(sample_id, dedup_bam, dedup_bai)
        }
        .set { bam_asm }

        germline_vcf = HAPLOTYPE_CALLER.out[1]
          .combine(Channel.from("single_sample_vcf"))


        bam_vcf_asm = bam_asm.join(germline_vcf)

        ASM(bam_vcf_asm, params.mode)
        variant_calling_metrics
          .mix(ASM.out[2])
          .set { variant_calling_metrics }

        }



      if (
        params.run_internal_analysis &&
        file(params.meta_file).exists() && 
        params.ref_genome == "GRCh38Decoy"
          ) {        
           Channel.fromPath(params.meta_file)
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
              giab_id = matcher ? matcher[0] : "default"

              truth_vcf = []
              if (params.genomes[ params.ref_genome ][ giab_id ]) {
                if (params.genomes[params.ref_genome][giab_id].containsKey("truth_vcf")) {
                  truth_vcf = params.genomes[ params.ref_genome ][ giab_id ].truth_vcf
                }
              }

              return tuple(sample_id, truth_vcf)
            }
            .filter{ it[1] != [] }
            .unique()
            .set { germline_truth_sets }

          // Create HAPLOTYPE VCF and truth_vcf
          germline_vcf
              .join(germline_truth_sets)
              .join(bam)
              .set { germline_vcf_truth }

          GERMLINE_VARIANT_METRICS(germline_vcf_truth)
          variant_calling_metrics
            .mix(GERMLINE_VARIANT_METRICS.out[0])
            .set { variant_calling_metrics }

      }

    }

    somatic_vcf = Channel.empty()
    if (params.call_somatic_variants) {

      println "Running somatic variant calling with Mutect2"

      MUTECT2(bam, params.genome_fasta, params.genome_fasta_fai, params.genome_dict,
              genome_bed, variant_calling_region, variant_calling_regions)


      somatic_vcf = MUTECT2.out[0].map { vcf_tuple ->
          def (sample_id, vcf_gz, vcf_gz_tbi, stats) = vcf_tuple
          tuple(sample_id, vcf_gz, vcf_gz_tbi)
      }

      
      if (
        params.run_internal_analysis &&
        params.targeted && 
        params.target_panels?.containsKey(params.target_panel) && 
        params.target_panels[params.target_panel]?.containsKey("variant_truth_set")
        ) {
              
        truth_set_vcf = params.target_panels[ params.target_panel ].variant_truth_set
        bait_bed = params.target_panels[ params.target_panel ].targeted_bait_bed

        // join with BAM
        bam.map { bam_out ->
          def (sample_id, dedup_bam, dedup_bai, tag) = bam_out
          return tuple(sample_id, dedup_bam, dedup_bai)
        }.set{bam_variant_metrics}

        bam_somatic_vcf = bam_variant_metrics.join(somatic_vcf)


        genome_fasta = params.genome_fasta
        genome_fai = params.genome_fasta_fai
        
        if (params.genomes[params.ref_genome]?.containsKey("default") && 
            params.genomes[params.ref_genome]["default"]?.containsKey("genome_fasta_masked")){
          
          genome_fasta = params.genomes[params.ref_genome]["default"].genome_fasta_masked
          genome_fai =  genome_fasta.replace(".gz",".fai")
        }

        SOMATIC_VARIANT_METRICS(bam_somatic_vcf, truth_set_vcf, bait_bed, genome_fasta, genome_fai)

        variant_calling_metrics
          .mix(SOMATIC_VARIANT_METRICS.out[0])
          .set { variant_calling_metrics }

      }
    }

  emit:
    germline_vcfs
    variant_calling_metrics

}
