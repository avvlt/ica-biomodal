/*
* Copyright (C) 2024-2025 biomodal Ltd. All rights reserved.
*/

process MODALITY_EXPORT {

    cpus 8
    memory {context != "CG" ? '32GB' : '16GB'}

    // Genome Standard Outputs - published in all modes
    publishDir path:    "$params.publish_path/sample_outputs/modc_quantification/",
               pattern: '*{genome,targeted}*{bismark,cxreport,bedgraph,bedmethyl}*.gz*',
               mode:    'copy'

    // Long Control Standard Outputs - published in all modes
    publishDir path:    "$params.publish_path/controls/modc_quantification/",
               pattern: '*ctrls-long*{bismark,cxreport,bedgraph,bedmethyl}*.gz*',
               mode:    'copy'

    // Short Control Standard Outputs - only published in debug/verbose modes
    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/controls/modc_quantification/",
               pattern: '*ctrls-short*{bismark,cxreport,bedgraph,bedmethyl}*.gz*',
               mode:    'copy'

    // Genome Quant TSV - only generated and published if requested via params.modality.export.quant
    publishDir enabled: params.modality.export.quant,
               path:    "$params.publish_path/sample_outputs/modc_quantification/",
               pattern: '*{genome,targeted}*quant.tsv.gz*',
               mode:    'copy'

    // Long Control Quant TSV - always generated as an input for downstream modules
    // Only published:
    //   with debug/verbose modes, or
    //   if quant outputs are requested via params.modality.export.quant (applies to genome and controls), or
    //   if publishing rules for quant files are overridden with params.publish_by_default.quant_tsv (applies to controls without the genome)
    publishDir enabled: params.debug || params.verbose ||
                        params.modality.export.quant || params.publish_by_default.quant_tsv,
               path:    "$params.publish_path/controls/modc_quantification/",
               pattern: '*ctrls-long*quant.tsv.gz*',
               mode:    'copy'

    // Short Control Quant TSV - always generated as an input for downstream modules
    // Only published in debug and verbose modes
    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/controls/modality_export/",
               pattern: '*ctrls-short*quant.tsv.gz*',
               mode:    'copy'

    // Genome Summary CSV - always generated as an input for downstream modules
    // Only published in debug or verbose mode, or
    // if publishing rules for quant files are overridden with params.publish_by_default.modality_summarize
    publishDir enabled: params.debug || params.verbose || params.publish_by_default.modality_summarize,
               path:    "$params.publish_path/diagnostics/modality_summary/",
               pattern: '*{genome,targeted}*.summary.csv',
               mode:    'copy'

    // Genome Summary CSV - always generated as an input for downstream modules
    // Only published in debug or verbose mode, or
    // if publishing rules for quant files are overridden with params.publish_by_default.modality_summarize
    publishDir enabled: params.debug || params.verbose || params.publish_by_default.modality_summarize,
               path:    "$params.publish_path/diagnostics/modality_summary/",
               pattern: '*modality_summary.coverage*stats.csv',
               mode:    'copy'

    container "$params.registry/modality:$params.image_versions.modality"

    tag "${sample_id}_${context}"

    input:
      tuple val(context), val(sample_id), val(mode), path(zarrz)

    output:
      tuple path("*_bismark.bed.gz"), path("*_bismark.bed.gz.tbi")     , emit: bismark   optional true
      tuple path("*_cxreport.txt.gz"), path("*_cxreport.txt.gz.tbi")   , emit: cxreport  optional true
      tuple path("*_bedgraph.bdg.gz"), path("*_bedgraph.bdg.gz.tbi")   , emit: bdg       optional true
      tuple path("*_bedmethyl.bed.gz"), path("*_bedmethyl.bed.gz.tbi") , emit: bed       optional true
      tuple path("*_quant.tsv.gz"), path("*_quant.tsv.gz.tbi")         , emit: quant     optional true
      path("*.modality_summary.csv")                                   , emit: summarize optional true
      path("*modality_summary.coverage*stats.csv")                     , emit: cpg_cov   optional true
    
    script:
    
    filename_tag = zarrz.baseName.replace("_zarr_store","").replace("${sample_id}","").replaceFirst("^\\.", "")

    modification_count_columns = "num_modc"
    if (params.mode == "6bp" && context == "CG"){
      modification_count_columns += " num_mc num_hmc"
    }

    denominator_column = "num_total_c"
    if (!params.modality.export.only_c_in_coverage){
      denominator_column = "num_total"
    }

    writers = ""
    if (params.modality.export.bismark){
       writers += "bismark"
    }
    if (params.modality.export.cxreport){
       writers += " cxreport"
    }
    if (params.modality.export.bedgraph){
       writers += " bedgraph"
    }
    // BedMethyl writer is not scalable for CHH contexts
    if (params.modality.export.bedmethyl ){
       writers += " bedmethyl"
    }

    quant_mode = params.mode == "6bp" ? "evoC" : "modC"

    skip_empty_rows_rule = "--skip-rows-zero-counts"
    if (!params.modality.export.skip_rows_zero_counts){
       skip_empty_rows_rule = ""
    }

    // MODALITY SUMMARIZE

    summarize_args = ""
    
    if (params.genomes[params.ref_genome].mapping) {
      summarize_args += " --contig-mapping \"${params.genomes[params.ref_genome].mapping}\""
    }


    if (params.genomes[params.ref_genome].autosomes) {
  

      if (params.epiquant.primary_chromosomes_only && params.genomes[params.ref_genome].unplaced_contigs){
        // Remove unplaced contigs from autosomes if they exist in config
          all_autosomes = params.genomes[params.ref_genome].autosomes.split(" ")
          unplaced_contigs = params.genomes[params.ref_genome].unplaced_contigs.split(" ")
          autosomes = all_autosomes - unplaced_contigs
          autosomes = autosomes.join(" ")
          summarize_args += " --autosomes ${autosomes}"
        }else{
        summarize_args += " --autosomes ${params.genomes[params.ref_genome].autosomes}"
      }
      
    }

    // Create environment variables

    def threadsPerWorker = 2
    def nWorker = task.cpus / threadsPerWorker
    def safeMemPerCpuBytes = (((task.memory.toBytes() as BigDecimal) / (nWorker as BigDecimal)) * 0.8).longValue()


    """
    #!/usr/bin/env bash
   
    export DASK_SCHEDULER_N_WORKERS=${nWorker}
    export DASK_SCHEDULER_THREADS_PER_WORKER=${threadsPerWorker}
    export DASK_SCHEDULER_MEMORY_LIMIT=${safeMemPerCpuBytes}

    mkdir -p tmp

    for writer in $writers
      do
        for modification in $modification_count_columns
          do
            modality --tempdir tmp export \$writer \
                        --zarr-path $zarrz \
                        --modification-count-column \$modification \
                        --denominator-column $denominator_column \
                        $skip_empty_rows_rule \
                        --tag $filename_tag \
                        --tabix
          done
      done

    # We only generate a quant tsv if the context is CG and either
    # of the following conditions are true:
    # A.) It's a control zarr store - outputs are required by DQSPY
    # B.) The user explicitly requests quant outputs with params.modality.export.quant
    if ${context == "CG" && ( params.modality.export.quant || mode != "genome" )}
    then
      modality --tempdir tmp export quant \
                  --zarr-path $zarrz \
                  --mode $quant_mode \
                  --modc-degenerate-in-evoC \
                  --tag $filename_tag \
                  --tabix
    fi

    
    # Use modality summarize to generate cpg coverage stats on zarr (only for genome mode)
    if ${mode == "genome"}
    then
      modality --tempdir tmp summarize \
                  --zarr-path $zarrz \
                  $summarize_args \
                  --tag $filename_tag 
    fi

    if ${mode == "genome" && context == "CG"}
    then
      calculate_cpg_n_coverage.py -z $zarrz
    fi

    echo 'tag ${sample_id}_${context}'

    """
}
