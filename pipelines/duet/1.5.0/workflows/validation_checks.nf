/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

nextflow.enable.dsl=2

import groovy.json.JsonOutput

include { SPLIT_LANES; SPLIT_FASTQS_PAIRED; SPLIT_FASTQS_SINGLE } from '../modules/split_fastqs.nf'
include { SAMTOOLS_CRAM_TO_FASTQ_PAIRED; SAMTOOLS_CRAM_TO_FASTQ_SINGLE} from '../modules/samtools_cram_to_fastq.nf'


def file_check(path, param_name) {

    file = file(path)

    if ( ! file.exists() ) {
       System.out.println("Unable to locate the file ${path}")
       System.out.println("This file path is defined in the variable \$params.${param_name}")
       System.out.println("Check the nextflow.config file or ensure this parameter is overridden when launching the pipeline using --${param_name}")
       System.exit(0)
       }
}

def make_published_file(filename, path) {
    if ( ! path.matches("(.*)://(.*)") && ! file(path).exists()) {
        file(path).mkdirs()
        System.out.println("creating " + file(path))
    }
    params_filename = path + "/" + filename
    return file(params_filename)
}

// Output a copy of the runtime params to the publish directory
def output_params_json() {
    def params_str = JsonOutput.toJson(params)
    def params_pretty = JsonOutput.prettyPrint(params_str)
    def path = params.publish_path + "/diagnostics"
    params_file = make_published_file("params.json", path)
    params_file.write(params_pretty)
}


workflow validation_checks {

  main:

    // Output a copy of the runtime params to the publish directory
    output_params_json()

    // Validate that mode has been set
    if (!(params.mode == "5bp" || params.mode == "6bp")) {
        exit 1, "mode parameter must be set to either '5bp' (for duet +modC) or '6bp' (for duet evoC)"
    }

    // Validate presence of input files
    extensions = Arrays.asList("bed","csv","dict","fai","gz","intervals","sizes","txt")

    for (Map.Entry<String, ArrayList<String>> entry : params.entrySet()) {

       key = entry.getKey()
       value = entry.getValue()

       // We identify parameters that might be absolute file paths and check they exist
       // Assumptions: file paths will be strings without wildcards and with a known extension
       // We exclude NA12878 files, as these are only used internally and are not added to the
       // reference file bundle released to customers
       // We also exclude the demuxqc_stats.csv file which is only used internally
       // and the meta file which is no longer an absolute requirement

        if (value instanceof String && value.contains(".")
                                    && (! value.contains("*"))
                                    && (! value.contains("NA12878"))
                                    && (! key.equals("demuxqc_file"))
                                    && (! key.equals("meta_file"))) {
         if (value.tokenize('.').size() > 1){
            if (extensions.contains(value.tokenize('.').last())){
                file_check(value, key)
            }
         }
       }
    }

    // Ensure hartwig resolution (Biomodal Collapse has not been specified for 6bp mode)
    if (params.mode == "6bp" && (params.compare_resolution_strategies || params.trim_mode == "hartwig")) {
        exit 1, "Biomodal Collapse resolution strategy is not available for 6bp mode"
    }

    // dedup_by_contigs is only required for UMI or fragment_length_dedup
    if (params.dedup_by_contigs && !params.umi && !params.fragment_length_dedup) {
        exit 1, "Dedup by contigs is only available for UMI or fragment_length_dedup"
    }

    // Validate raw input FASTQ filename format
    if ( params.ultima_single_end_input ){
        tmp_reads = Channel
            .fromPath(params.input_files,
                        checkIfExists: params.alert_missing_inputs,
                        followLinks: params.follow_links)
            .map { file ->
                def sample_pattern = file.name.split('_R1')[0]
                def sample_pattern_parts = sample_pattern.tokenize('_')
                def sample_id = sample_pattern_parts.get(0)
                def lane = "Unknown"
                return tuple(sample_pattern, sample_id, lane,
                                file)
            }
        tmp_reads.view()
    }
    else {
        tmp_reads = Channel
            .fromFilePairs(params.input_files,
                        checkIfExists: params.alert_missing_inputs,
                        followLinks: params.follow_links)
            .map { filePair ->
                def sample_pattern = filePair[0]
                def (read1, read2) = filePair[1]
                def sample_pattern_parts = filePair[0].tokenize('_')
                def sample_id = sample_pattern_parts.get(0)
                def lane = "Unknown"
                return tuple(sample_pattern, sample_id, lane,
                                [read1, read2])
            }
    }
    
    // Validate resolved input FASTQ filename format
    // Assumes that resolved FASTQs are named as {sample_id}_{L00X}_successful_RR.fq.gz
    tmp_resolved_reads = Channel
        .fromPath(params.input_resolved_fastq_files,
                  checkIfExists: params.alert_missing_resolved_inputs,
                  followLinks: params.follow_links)
        .map { resolved_reads ->
               def sample_pattern = resolved_reads.name.split('_successful_RR')[0]
               def sample_pattern_parts = sample_pattern.tokenize('_')
               def sample_id = sample_pattern_parts.get(0)
               def lane = "Unknown"
               return tuple(sample_pattern, sample_id, lane, resolved_reads)
        }
    resolved_input_reads = Channel.empty()

    //Perform appropriate actions based on FASTQs lane split or lane merged 
    if ( params.lane_merged_inputs ){
        tmp_reads
            .map { read_ch ->
                   def sample_pattern = read_ch[0]
                   def sample_id = read_ch[1] 
                   def lane = read_ch[2]
                   lane = "Merged"
                   def (read1, read2) = read_ch[3]
                   return tuple(sample_pattern, sample_id, lane,
                               [read1, read2])
            }.set{ reads_lane_merged }

        SPLIT_LANES(reads_lane_merged)

        read_mix_ch = Channel.empty() 
        for(read_lane_ch in SPLIT_LANES.out){
          read_mix_ch = read_mix_ch.mix(read_lane_ch)
        }

        read_mix_ch.set{ raw_input_reads }
    }
    else if ( params.split_reads_pre_resolution.toInteger() > 0 ) {
        // TODO: This will not work if the input has more than 1 lane
        if ( params.ultima_cram_input ){
            if (params.ultima_single_end_input){
                SAMTOOLS_CRAM_TO_FASTQ_SINGLE(tmp_reads)
                tmp_reads = SAMTOOLS_CRAM_TO_FASTQ_SINGLE.out
            }
            else{
                SAMTOOLS_CRAM_TO_FASTQ_PAIRED(tmp_reads)
                tmp_reads = SAMTOOLS_CRAM_TO_FASTQ_PAIRED.out
            }
        }

        if (params.ultima_single_end_input){
            SPLIT_FASTQS_SINGLE(tmp_reads)

            SPLIT_FASTQS_SINGLE.out.flatten().map { read1 ->
                def sample_pattern_parts = read1.name.tokenize('_')

                def sample_pattern = sample_pattern_parts.get(0) + "_" + 
                sample_pattern_parts.get(1) + "_" + 
                sample_pattern_parts.get(2)
                def sample_id = sample_pattern_parts.get(0)
                def lane = sample_pattern_parts.get(2)
                return tuple(sample_pattern, sample_id, lane,
                        read1)
            }.set { raw_input_reads }
        }
        else {
            SPLIT_FASTQS_PAIRED(tmp_reads)

            tmp_reads = SPLIT_FASTQS_PAIRED.out.flatMap { arr1, arr2 -> arr1.indices.collect { [arr1[it], arr2[it]] } }

            tmp_reads.map { read1, read2 ->
                def sample_pattern_parts = read1.name.tokenize('_')

                def sample_pattern = sample_pattern_parts.get(0) + "_" + 
                sample_pattern_parts.get(1) + "_" + 
                sample_pattern_parts.get(2)
                def sample_id = sample_pattern_parts.get(0)
                def lane = sample_pattern_parts.get(2)
                return tuple(sample_pattern, sample_id, lane,
                        [read1, read2])
            }.set { raw_input_reads }
        }
    }
    else {

        if ( params.ultima_single_end_input ){
            // Raw input reads single end ultima
            tmp_reads
                .map { read_ch ->
                    def sample_pattern = read_ch[0]
                    def sample_id = read_ch[1] 
                    def lane = read_ch[2]
                    def read1 = read_ch[3]

                    def sample_pattern_parts = sample_pattern.tokenize('_')
                    def syntax_error = false
                    def error = ""
                    if (sample_pattern_parts.size() != 3) {
                        syntax_error = true
                        error = "Unexpected number of underscores in FASTQ filename"
                    }   
                    else if (!(sample_pattern_parts.get(2) ==~ /L?0*\d+/)) {
                        syntax_error = true
                        error = "Unexpected lane syntax: ${sample_pattern_parts.get(2)}\nExamples of expected lane syntax: L001, L1, 001, or 1"
                    }   
                    if (syntax_error){
                        System.out.println("Unexpected FASTQ filename syntax encountered: ${read1}")
                        System.out.println("Expected FASTQ filename syntax: {sample_id}_{sample_number}_{lane}_{R1|R2}_001.fastq.gz")
                        System.out.println("The FASTQ filenames will be split using '_' as a delimiter to separate: sample_id, sample_number, lane, R1 or R2")
                        System.out.println("Error: $error")
                        System.exit(0)
                    }   
                    sample_id = sample_pattern_parts.get(0)
                    lane = sample_pattern_parts.get(2)
                    return tuple(sample_pattern, sample_id, lane,
                                read1)
                    }.set{ raw_input_reads }
        }
        else {
            // Raw input reads paired end (default)
            tmp_reads
                .map { read_ch ->
                    def sample_pattern = read_ch[0]
                    def sample_id = read_ch[1] 
                    def lane = read_ch[2]
                    def (read1, read2) = read_ch[3]

                    def sample_pattern_parts = sample_pattern.tokenize('_')
                    def syntax_error = false
                    def error = ""
                    if (sample_pattern_parts.size() != 3) {
                        syntax_error = true
                        error = "Unexpected number of underscores in FASTQ filename"
                    }   
                    else if (!(sample_pattern_parts.get(2) ==~ /L?0*\d+/)) {
                        syntax_error = true
                        error = "Unexpected lane syntax: ${sample_pattern_parts.get(2)}\nExamples of expected lane syntax: L001, L1, 001, or 1"
                    }   
                    if (syntax_error){
                        System.out.println("Unexpected FASTQ filename syntax encountered: ${read1}")
                        System.out.println("Expected FASTQ filename syntax: {sample_id}_{sample_number}_{lane}_{R1|R2}_001.fastq.gz")
                        System.out.println("The FASTQ filenames will be split using '_' as a delimiter to separate: sample_id, sample_number, lane, R1 or R2")
                        System.out.println("Error: $error")
                        System.exit(0)
                    }   
                    sample_id = sample_pattern_parts.get(0)
                    lane = sample_pattern_parts.get(2)
                    return tuple(sample_pattern, sample_id, lane,
                                [read1, read2])
                    }.set{ raw_input_reads }
        }
        // Pre-resolved input reads
        tmp_resolved_reads
            .map { read_ch ->
                   def sample_pattern = read_ch[0]
                   def sample_id = read_ch[1]
                   def lane = read_ch[2]
                   def resolved_reads = read_ch[3]
                   def resolved_reads_filename = resolved_reads.name

                   def sample_pattern_parts = sample_pattern.tokenize('_')
                   def syntax_error = false
                   def error = ""
                   if (sample_pattern_parts.size() != 2) {
                       syntax_error = true
                       error = "Unexpected number of underscores in input resolved FASTQ filename"
                   }
                   else if (!(sample_pattern_parts.get(1) ==~ /L?0*\d+/)) {
                       syntax_error = true
                       error = "Unexpected lane syntax in resolved input FASTQ files: ${sample_pattern_parts.get(1)}\nExamples of expected lane syntax: L001, L1, 001, or 1"
                   }
                   if (syntax_error){
                       System.out.println("Unexpected resolved input FASTQ filename syntax encountered: ${resolved_reads_filename}")
                       System.out.println("Expected resolved input FASTQ filename syntax: {sample_id}_{lane}_successful_RR.fq.gz")
                       System.out.println("The resolved input FASTQ filenames will be split using '_' as a delimiter to separate: sample_id, and lane")
                       System.out.println("Error: $error")
                       System.exit(0)
                   }
                   sample_id = sample_pattern_parts.get(0)
                   lane = sample_pattern_parts.get(1)
                   return tuple(sample_pattern, sample_id, lane, resolved_reads)
                 }.set{ resolved_input_reads }

    }

    emit:
      raw_input_reads
      resolved_input_reads

}

