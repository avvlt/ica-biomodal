
/*
* Copyright (C) 2024-2025 biomodal Ltd. All rights reserved.
*/

nextflow.enable.dsl=2

include { EPIQUANT_MBIAS as GENOME_MBIAS; EPIQUANT_MBIAS as LAMBDA_MBIAS; EPIQUANT_MBIAS as pUC19_MBIAS } from '../modules/epiquant_mbias'

def get_contexts(params){
  if (params.chg_chh_contexts){
    return Channel.of("CG", "CHG", "CHH")
  } else {
    return Channel.of("CG")
  }
}

workflow mbias {
  take:
    genome_bam
    long_ctrl_bam

  main:
    // Establish the list of contexts to work with
    contexts = get_contexts(params)

    // Determine mbias_from_read_3_prime_end channel
    if (params.mbias_from_read_3_prime_end ) {
      mbias_read_end = Channel.of('5-prime', '3-prime')
    } else {
      mbias_read_end = Channel.of('5-prime')
    }

    // Combine input channels
    genome_input = contexts
      .combine(mbias_read_end)
      .combine(Channel.of(params.genome_bed))
      .combine(genome_bam)

    // Map the combined input to match the expected input structure
    genome_input
      .map { genome_input_tuple ->
        def (context, from_read_3_prime_end, mbias_bed, sample_id, bam, bam_index, mode) = genome_input_tuple
        return tuple(sample_id, bam, bam_index, mode, mbias_bed, context, from_read_3_prime_end)
      }
      .set { genome_mbias_input }

    // Run EPIQUANT_MBIAS process
    GENOME_MBIAS(genome_mbias_input, [])
    GENOME_MBIAS.out[0]
      .set { genome_mbias_tsvs }

    // get rev mbias tsvs
    genome_mbias_tsvs
      .transpose() // flattens any nested lists
      .filter { it.toString().contains(".read-3-end")}
      .filter { it.toString().contains(".CG")}
      .set{reverse_genome_mbias_tsvs}
    
    // get forward mbias tsvs
    genome_mbias_tsvs
      .transpose() // flattens any nested lists
      .filter { !it.toString().contains(".read-3-end")}
      .set{forward_genome_mbias_tsvs}


    if (params.lambda_mbias){
        lambda_input = contexts
        .combine(mbias_read_end)
        .combine(Channel.of(params.ctrls_long_bed))
        .combine(long_ctrl_bam)

        lambda_input
            .map { lambda_input_tuple ->
                def (context, from_read_3_prime_end, mbias_bed, sample_id, bam, bam_index, mode) = lambda_input_tuple
                return tuple(sample_id, bam, bam_index, mode, mbias_bed, context, from_read_3_prime_end)
            }
            .set { lambda_mbias_input }

        LAMBDA_MBIAS(lambda_mbias_input, "lambda")
        LAMBDA_MBIAS.out[0]
        .set { lambda_mbias_tsvs }

        lambda_mbias_tsvs
        .transpose()
        .filter { it.toString().contains(".read-3-end")}
        .set{reverse_lambda_mbias_tsvs}

        lambda_mbias_tsvs
        .transpose()
        .filter { !it.toString().contains(".read-3-end")}
        .set{forward_lambda_mbias_tsvs}

    }else{
        forward_lambda_mbias_tsvs = Channel.empty()
        reverse_lambda_mbias_tsvs = Channel.empty()
    }

    if (params.puc19_mbias){
        puc19_input = contexts
        .combine(mbias_read_end)
        .combine(Channel.of(params.ctrls_long_bed))
        .combine(long_ctrl_bam)

        puc19_input
            .map { puc19_input_tuple ->
                def (context, from_read_3_prime_end, mbias_bed, sample_id, bam, bam_index, mode) = puc19_input_tuple
                return tuple(sample_id, bam, bam_index, mode, mbias_bed, context, from_read_3_prime_end)
            }
            .set { puc19_mbias_input }

        pUC19_MBIAS(puc19_mbias_input, "puc19")
        pUC19_MBIAS.out[0]
        .set { puc19_mbias_tsvs }

        puc19_mbias_tsvs
        .transpose()
        .filter { it.toString().contains(".read-3-end")}
        .set{reverse_puc19_mbias_tsvs}

        puc19_mbias_tsvs
        .transpose()
        .filter { !it.toString().contains(".read-3-end")}
        .set{forward_puc19_mbias_tsvs}
    }else{
        forward_puc19_mbias_tsvs = Channel.empty()
        reverse_puc19_mbias_tsvs = Channel.empty()
    }



     
  emit:
    forward_genome_mbias_tsvs
    reverse_genome_mbias_tsvs
    forward_lambda_mbias_tsvs
    reverse_lambda_mbias_tsvs
    forward_puc19_mbias_tsvs
    reverse_puc19_mbias_tsvs

}
