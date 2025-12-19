/*
* Copyright (C) 2024-2025 biomodal Ltd. All rights reserved.
*/

process EPIQUANT_BAM2ZARR {

    cpus {context != "CG" ? 16 : 8}
    memory {context != "CG" ? '32GB' : '8GB'}

    // Genome Quantification Files
    publishDir enabled: params.debug || params.verbose || params.publish_by_default.epiquant_zarr.genome,
               path:    "$params.publish_path/diagnostics/per_sample_zarr_stores/",
               pattern: '*{genome,targeted}*zarrz',
               mode:    'copy'

    // Long Control Quantification Files
    publishDir enabled: params.debug || params.verbose || params.publish_by_default.epiquant_zarr.long_ctrls,
               path:    "$params.publish_path/controls/per_sample_zarr_stores/",
               pattern: '*ctrls-long*zarrz',
               mode:    'copy'

    // Short Control Quantification Files
    publishDir enabled: params.debug || params.verbose || params.publish_by_default.epiquant_zarr.short_ctrls,
               path:    "$params.publish_path/controls/per_sample_zarr_stores/",
               pattern: '*ctrls-short*zarrz',
               mode:    'copy'

    container "$params.registry/epiquant:$params.image_versions.epiquant"

    tag "${sample_id}-${context}"

    input:
      tuple val(context), val(sample_id), path(bam), path(bam_index), val(mode), path(ref), path(ref_index)

    output:
      tuple val(context), val(sample_id), val(mode), path("*zarrz"), emit:store

    when:
      params.debug || params.run_by_default.epiquant_zarr

    script:

    workers = task.cpus / 2
    writers = task.cpus / 2
    chunk_size = params.epiquant.chunk_size
    zarr_chunk_size = params.epiquant.zarr_chunk_size

    bam_basename = bam.baseName
    ref_basename = ref.baseName

    refresh_ref_index = ''
    refresh_bam_index = ''
    if (task.executor in params.cloud_executors) {
        refresh_ref_index = "touch " + ref_index
        refresh_bam_index = "touch " + bam_index
    }

    duet_mode = "undefined"
    if (params.mode == "5bp"){
       duet_mode = "modC"
    }
    else if (params.mode == "6bp"){
       duet_mode = "evoC"
    }

    additional_args = ""

    if (params.epiquant.exclude_sec_sup){
      additional_args = additional_args + " --exclude-sec-and-supp"
    }

    if (params.epiquant.exclude_softmasked){
      additional_args = additional_args + " --exclude-softmasked"
    }

    if (params.epiquant.min_map_qual > 0){
      additional_args = additional_args + " --mapq-threshold ${params.epiquant.min_map_qual}"
    }

    
    if ((params.epiquant.primary_chromosomes_only) && (params.genomes[params.ref_genome].contigs) && (mode == "genome")){
      primary_chromosomes = params.genomes[params.ref_genome].contigs.split(" ")
      
      if (params.genomes[params.ref_genome].unplaced_contigs){
        unplaced_contigs = params.genomes[params.ref_genome].unplaced_contigs.split(" ")
        primary_chromosomes = primary_chromosomes - unplaced_contigs
      }

      // split by space, and rejoin with commas
      primary_chromosomes = primary_chromosomes.join(",")
      additional_args = additional_args + " --selected-contigs ${primary_chromosomes}"
    }

    """

    gunzip -f ${ref}

    ${refresh_ref_index}
    ${refresh_bam_index}

    epiquant \
       --input-bam ${bam} \
       --mode ${duet_mode} \
       --fasta ${ref_basename} \
       --context ${context} \
       --include-ns \
       --worker-count ${workers} \
       --writer-count ${writers} \
       --chunk-size ${chunk_size} \
       --zarr-chunk-size ${zarr_chunk_size} \
       --prefix ${bam_basename} \
       --sample-id ${sample_id} \
       --log-level ${params.epiquant.log_level} \
       ${additional_args} 

    echo 'tag ${sample_id}-${context}'

    """
}
