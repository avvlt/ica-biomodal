/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process PRELUDE {

    cpus 32
    memory '32GB'

    publishDir enabled: params.debug || params.verbose || params.publish_by_default.prelude,
               path: "$params.publish_path/diagnostics/resolved_fastqs/",
               pattern: "${sample_id}_${lane}_successful_RR.fq.gz",
               mode: 'copy'

    publishDir enabled: params.debug || params.prelude.output_trimmed_reads || params.prelude.output_discarded_reads,
               path: "$params.publish_path/diagnostics/prelude/",
               pattern: "${sample_id}/*",
               mode: 'copy'

    publishDir enabled: params.debug || params.verbose,
               path: "$params.publish_path/diagnostics/prelude/",
               pattern: "prelude_config.yaml",
               mode: 'copy'

    container "$params.registry/prelude:$params.image_versions.prelude"

    tag "$sample_id, $lane"

    input:
      tuple val(sample_pattern), val(sample_id), val(lane), path(reads), val(assay_mode), path(qtables)

    output:
      tuple val(sample_pattern), val(sample_id), val(lane),
            path("${sample_id}/*successful_R[1,2].fq.gz"), emit: trimmed_reads, optional: true
      tuple val(sample_pattern), val(sample_id), val(lane),
            path("${sample_id}/*discarded*.fq.gz"), emit: discarded_reads, optional: true
      tuple val(sample_pattern), val(sample_id), val(lane),
            path("${sample_id}*successful_RR.fq.gz"), emit: resolved_reads
      path("${sample_id}/*.yaml"), emit: stats
      path("prelude_config.yaml"), emit: conf
      


    when:
         params.run_by_default.prelude

    script:

      r1 = reads[0]
      r2 = reads[1]

      // Hard trimming settings
      r1_back_trim = params.prelude.r1_back_trim
      r2_back_trim = params.prelude.r2_back_trim
      r1_front_trim = params.prelude.r1_front_trim
      r2_front_trim = params.prelude.r2_front_trim

      // polyG trimming settings
      r1_polyG_length = params.prelude.r1_polyG_length
      r2_polyG_length = params.prelude.r2_polyG_length
      polyG_min_overlap = params.prelude.polyG_min_overlap

      // Hairpin trimming settings
      r1_hp = params.r1_adapter
      r2_hp = params.r2_adapter
      hp_min_overlap = params.prelude.hp_min_overlap
      hp_max_error_rate = params.prelude.hp_max_error_rate
      store_fragment_length_tag = params.prelude.tdt_trim ? "False" : params.prelude.store_fragment_length_tag

      // Max N trimming settings
      max_n = params.prelude.max_n

      // Trimming action/mode settings
      trim_action = params.prelude.trim_action

      // Min length filter settings
      min_length = params.prelude.min_length

      // Resolution settings
      store_resolution_type = params.prelude.store_resolution_type

      // Settings to mask Cs in read tails to mitigate
      // impact of end-repair on sensitivity
      mask_end_cs = params.prelude.mask_end_cs
      trim_trailing_n = params.prelude.trim_trailing_n ? "True" : "False"

      // Logging and debug settings
      output_discarded_reads = params.debug || params.prelude.output_discarded_reads ? "True" : "False"
      output_trimmed_reads = params.debug || params.prelude.output_trimmed_reads ? "True" : "False"
      split_discarded_reads = params.debug ? "True" : "False"
      log_additional_resolution_stats = params.prelude.log_additional_resolution_stats || params.run_internal_analysis ? "True" : "False"
      store_positional_stats = params.debug ? "True" : "False"
      store_resolved_epigenetic_sequence = params.prelude.store_resolved_epigenetic_sequence ? "True" : "False"
      store_original_quality = params.prelude.store_original_quality ? "True" : "False"
      fix_mismatch = params.prelude.fix_mismatch_in_redundant_pairs ? "True" : "False"
      high_conf_phred = params.prelude.fix_mismatch_in_redundant_pairs ? "high_conf_phred : ${params.prelude.fix_mismatch_high_conf_phred}" : ""

"""
if [[ ${params.prelude.phred} == "qtable" ]] ;
then
  # Untar qtables
  tar -xzvf ${qtables}
fi

identify_correct_qtable.py --r1 $r1 \
                           --r2 $r2 \
                           --assay $assay_mode \
                           --binning ${params.prelude.phred_binning_strategy} \
                           --phred_mode ${params.prelude.phred} \
                           --yaml qtable_metadata.yaml \
                           --instrument_override ${params.prelude.instrument_override}
                           
# Read the output from the script
qtable_file_name=\$(cat qtable.txt)
switch=\$(cat switch.txt)
echo "qtable: \${qtable_file_name}"
echo "R1/R2 switch: \${switch}"


if [[ -f \$qtable_file_name ]]; then
  echo "\${qtable_file_name} is a valid qtable file"
else
  if [[ ${params.prelude.phred} == "qtable" ]] && [[ \$qtable_file_name != "miniseq" ]] ; 
    then
    echo "\${qtable_file_name} is not a valid qtable file for this input data."
    echo "The resolution mode is set to qtable, but no compatible qtable was found."
    echo "This might indicate that the input data is from a sequencer, sequencing chemistry, or RTA software version that is not expected."
    echo "Please report this error to your biomodal representative."
    echo "It is still possible to process your data using the min strategy for quality score resolution."
    echo "Please refer to the biomodal duet multiomics solution software documentation where there is guidance about how to:"
    echo "a.) Invoke the min strategy for quality score resolution, rather than the qtable strategy"
    echo "b.) Provide instrument ID override information to map your sequencer ID to a compatible qtable"
    echo "c.) Set any necessary parameters for alternative sequencing platforms"
    exit 1
  fi
fi

if [[ \$switch == "switch" ]] ;
then
  echo "Invoking R1/R2 switch"
  mv $r1 orig_read1.fastq.gz
  mv $r2  $r1
  mv orig_read1.fastq.gz $r2
else
  echo "Not invoking R1/R2 switch" 
fi

# Prepare Prelude configuration
cat << EOL >> prelude_config.yaml
general_settings:
  chunk_size: ${params.prelude.chunk_size}
  output_dir: "${sample_id}"
  trim_mode: ${trim_action}
  output_unresolved: ${output_trimmed_reads}
  output_discarded: ${output_discarded_reads}
  split_discarded: ${split_discarded_reads}
  mode: $assay_mode

steps:
  - name: "Hard trim"
    type: "HardCutter"
    config:
      front_cut_r1: ${r1_front_trim}
      front_cut_r2: ${r2_front_trim}
      back_cut_r1: ${r1_back_trim}
      back_cut_r2: ${r2_back_trim}
  - name: "PolyG trim"
    type: "BackAdapterTrimmer"
    config:
      R1_adapter_sequence: "G{${r1_polyG_length}}"
      R2_adapter_sequence: "G{${r2_polyG_length}}"
      min_overlap: ${polyG_min_overlap}
  - name: "Trim Ns"
    type: "TrimN"
  - name: "HP trim"
    type: "HairpinTrimmer"
    config:
      R1_adapter_sequence: "${r1_hp}"
      R2_adapter_sequence: "${r2_hp}"
      min_overlap: ${hp_min_overlap}
      max_error_rate: ${hp_max_error_rate}
      store_fragment_length_tag: ${store_fragment_length_tag}
EOL

if [[ ${params.prelude.tdt_trim} == "true" ]]
then
cat << EOL >> prelude_config.yaml
  - name: "TdT trim"
    type: "HairpinTrimmer"
    config:
      R1_adapter_sequence: "T{${params.prelude.tdt_trim_length}}"
      R2_adapter_sequence: "T{${params.prelude.tdt_trim_length}}"
      min_overlap: 6
      max_error_rate: 0.1
      store_fragment_length_tag: "True"
  - name: "Trim Ns"
    type: "TrimN"
EOL
fi

cat << EOL >> prelude_config.yaml
  - name: "max N filter"
    type: "MaxNFilter"
    config:
      max_N: ${max_n}
  - name: "min length filter"
    type: "MinLengthFilter"
    config:
      min_length: ${min_length}
  - name: "naive resolve"
    type: "NaiveResolve"
    config:
      log_additional_stats: ${log_additional_resolution_stats}
      store_positional_stats: ${store_positional_stats}
      store_resolution_type : ${store_resolution_type}
      naive_mismatch_threshold_accept : ${params.prelude.naive_mismatch_threshold_accept}
      fix_mismatch : ${fix_mismatch}
      ${high_conf_phred}
  - name: "biopython resolve"
    type: "BiopythonAlignResolve"
    config:
      log_additional_stats: ${log_additional_resolution_stats}
      store_positional_stats: ${store_positional_stats}
      store_resolution_type : ${store_resolution_type}
      rescue_mismatch_threshold_accept : ${params.prelude.rescue_mismatch_threshold_accept}
      local_mismatch_aware_trimming_length : ${params.prelude.local_mismatch_aware_trimming_length}
      fix_mismatch : ${fix_mismatch}
      ${high_conf_phred}
  - name: "create resolved read"
    type: "CreateResolvedRead"
EOL

if [[ ${params.prelude.phred} == "qtable" ]] && [[ -f \$qtable_file_name ]]
then
echo "Qtable FOUND."
cat << EOL >> prelude_config.yaml
  - name: "qtable phred resolve"
    type: "PhredQtableResolve"
    config:
      quality_table_path: \$qtable_file_name
EOL
  if [[ ${params.prelude.phred_binning_strategy} != "none" ]]
    then
      cat <<EOL >> prelude_config.yaml
      phred_binning_strategy: "${params.prelude.phred_binning_strategy}"
EOL
    fi
else
echo "Qtable NOT FOUND, resorting to MIN strategy"
cat << EOL >> prelude_config.yaml
  - name: "resolve phred"
    type: "PhredMinResolve"
EOL
  if [[ ${params.prelude.phred_binning_strategy} != "none" ]]
    then
      cat <<EOL >> prelude_config.yaml
    config:
      phred_binning_strategy: "${params.prelude.phred_binning_strategy}"
EOL
    fi
fi

if [[ ${params.prelude.rr_front_trim} != 0 ]] || 
   [[ ${params.prelude.rr_back_trim} != 0 ]]
then
cat << EOL >> prelude_config.yaml
  - name: "Post Resolution Hard trim"
    type: "HardCutter"
    config:
      front_cut_rr: ${params.prelude.rr_front_trim}
      back_cut_rr: ${params.prelude.rr_back_trim}
EOL
fi

cat << EOL >> prelude_config.yaml
  - name: "mask c"
    type: "MaskEndC"
    config:
      num_bp_masked: ${mask_end_cs}
      trim_trailing_N: ${trim_trailing_n}
  - name: "compute MM tag"
    type: "ComputeBasemodTag"
    config:
      store_epigenetic_seq: ${store_resolved_epigenetic_sequence}
      store_original_quality: ${store_original_quality}
EOL

ls

cat prelude_config.yaml


prelude -r1 $r1 -r2 $r2 \
-c prelude_config.yaml \
-p ${sample_id}_${lane}_ \
-n $task.cpus

ls ./${sample_id}

mv ./${sample_id}/${sample_id}_${lane}_successful_RR.fq.gz .

"""
}



process PRELUDE_ULTIMA {

    cpus 32
    memory '32GB'

    publishDir enabled: params.debug || params.verbose || params.publish_by_default.prelude,
               path: "$params.publish_path/diagnostics/resolved_fastqs/",
               pattern: "${sample_id}_${lane}_successful_RR.fq.gz",
               mode: 'copy'

    publishDir enabled: params.debug || params.prelude.output_trimmed_reads || params.prelude.output_discarded_reads,
               path: "$params.publish_path/diagnostics/prelude/",
               pattern: "${sample_id}/*",
               mode: 'copy'

    container "$params.registry/prelude:$params.image_versions.prelude"

    tag "$sample_id, $lane"

    input:
      tuple val(sample_pattern), val(sample_id), val(lane), path(reads), val(assay_mode), path(qtables)

    output:
      tuple val(sample_pattern), val(sample_id), val(lane),
            path("${sample_id}/*successful_R[1,2].fq.gz"), emit: trimmed_reads, optional: true
      tuple val(sample_pattern), val(sample_id), val(lane),
            path("${sample_id}/*discarded*.fq.gz"), emit: discarded_reads, optional: true
      tuple val(sample_pattern), val(sample_id), val(lane),
            path("${sample_id}*successful_RR.fq.gz"), emit: resolved_reads
      path("${sample_id}/*.yaml"), emit: stats
      path("prelude_config.yaml"), emit: conf
      


    when:
         params.run_by_default.prelude

    script:
      // Hard trimming settings
      r1_back_trim = params.prelude.r1_back_trim
      r2_back_trim = params.prelude.r2_back_trim
      r1_front_trim = params.prelude.r1_front_trim
      r2_front_trim = params.prelude.r2_front_trim

      // Hairpin trimming settings
      r1_hp = params.r1_adapter
      r2_hp = params.r2_adapter
      hp_min_overlap = params.prelude.hp_min_overlap
      hp_max_error_rate = params.prelude.hp_max_error_rate
      store_fragment_length_tag = params.prelude.store_fragment_length_tag

      // Max N trimming settings
      max_n = params.prelude.max_n

      // Trimming action/mode settings
      trim_action = params.prelude.trim_action

      // Min length filter settings
      min_length = params.prelude.min_length

      // Resolution settings
      store_resolution_type = params.prelude.store_resolution_type

      // Settings to mask Cs in read tails to mitigate
      // impact of end-repair on sensitivity
      mask_end_cs = params.prelude.mask_end_cs

      // Logging and debug settings
      output_discarded_reads = params.debug || params.prelude.output_discarded_reads ? "True" : "False"
      output_trimmed_reads = params.debug || params.prelude.output_trimmed_reads ? "True" : "False"
      split_discarded_reads = params.debug ? "True" : "False"
      log_additional_resolution_stats = params.prelude.log_additional_resolution_stats || params.run_internal_analysis ? "True" : "False"
      store_resolved_epigenetic_sequence = params.prelude.store_resolved_epigenetic_sequence ? "True" : "False"
      store_original_quality = params.prelude.store_original_quality ? "True" : "False"
      fix_mismatch = params.prelude.fix_mismatch_in_redundant_pairs ? "True" : "False"
      high_conf_phred = params.prelude.fix_mismatch_in_redundant_pairs ? "high_conf_phred : ${params.prelude.fix_mismatch_high_conf_phred}" : ""

      if (reads instanceof List) {
        r1 = reads[0]
        r2 = reads[1]

"""
chemistry=ultima
instrument=ultima

echo "Instrument inferred as \${instrument}"

# qtables
bash file_path.sh ultima_empirical_q_table.csv

qtable_file_name="ultima_empirical_q_table.csv"
echo "qtable file: \${qtable_file_name}"


# Prepare Prelude configuration
cat << EOL >> prelude_config.yaml
general_settings:
  chunk_size: ${params.prelude.chunk_size}
  output_dir: "${sample_id}"
  trim_mode: ${trim_action}
  output_unresolved: ${output_trimmed_reads}
  output_discarded: ${output_discarded_reads}
  split_discarded: ${split_discarded_reads}
  mode: $assay_mode

steps:
  - name: "Hard trim"
    type: "HardCutter"
    config:
      front_cut_r1: ${r1_front_trim}
      front_cut_r2: ${r2_front_trim}
      back_cut_r1: ${r1_back_trim}
      back_cut_r2: ${r2_back_trim}
EOL

if [[ ${params.prelude.front_quality_trim} != 0 ]] || 
  [[ ${params.prelude.back_quality_trim} != 0 ]] || 
  [[ ${params.prelude.mean_quality_R1} != 0 ]] || 
  [[ ${params.prelude.mean_quality_R2} != 0 ]]
then
cat << EOL >> prelude_config.yaml
  - name: "Quality trim"
    type: "QualityTrimmer"
    config:
      front_trim_R1: ${params.prelude.front_quality_trim}
      front_trim_R2: ${params.prelude.front_quality_trim}
      back_trim_R1: ${params.prelude.back_quality_trim}
      back_trim_R2: ${params.prelude.back_quality_trim}
      mean_quality_R1: ${params.prelude.mean_quality_R1}
      mean_quality_R2: ${params.prelude.mean_quality_R2}
EOL
fi

cat << EOL >> prelude_config.yaml
  - name: "Concatemer filter"
    type: "ConcatemerFilter"
    config:
      R1_adapter_sequence: "${r1_hp}"
      R2_adapter_sequence: "${r2_hp}"
      min_overlap: ${hp_min_overlap}
      max_error_rate: ${hp_max_error_rate}
      concatemer_filter_action: "discard"
  - name: "max N filter"
    type: "MaxNFilter"
    config:
      max_N: ${max_n}
  - name: "min length filter"
    type: "MinLengthFilter"
    config:
      min_length: ${min_length}
  - name: "biopython resolve"
    type: "UltimaResolve"
    config:
      rescue_mismatch_threshold_accept: ${params.prelude.rescue_mismatch_threshold_accept}
      end_gap_penalty: 0
      end_extend_gap_penalty: 0
      left_mismatch_aware_trimming: True
      log_additional_stats: ${log_additional_resolution_stats}
      store_resolution_type : ${store_resolution_type}
  - name: "create resolved read"
    type: "CreateResolvedRead"
EOL

if [[ ${params.prelude.phred} == "qtable" ]] && [[ -f \$qtable_file_name ]]
then
echo "Qtable FOUND."
cat << EOL >> prelude_config.yaml
  - name: "qtable phred resolve"
    type: "PhredUltimaQtableResolve"
    config:
      quality_table_path: \$qtable_file_name
EOL
else
echo "Qtable NOT FOUND, resorting to MIN strategy"
cat << EOL >> prelude_config.yaml
  - name: "resolve phred"
    type: "PhredMinResolve"
EOL
fi

cat << EOL >> prelude_config.yaml
  - name: "mask c"
    type: "MaskEndC"
    config:
     num_bp_masked: ${mask_end_cs}
  - name: "compute MM tag"
    type: "ComputeBasemodTag"
    config:
     store_epigenetic_seq: ${store_resolved_epigenetic_sequence}
     store_original_quality: ${store_original_quality}
EOL

ls

cat prelude_config.yaml


prelude -r1 $r1 -r2 $r2 \
-c prelude_config.yaml \
-p ${sample_id}_${lane}_ \
-n $task.cpus

ls ./${sample_id}

mv ./${sample_id}/${sample_id}_${lane}_successful_RR.fq.gz .

"""
      }
      else {

        r1 = reads
"""
chemistry=ultima
instrument=ultima

echo "Instrument inferred as \${instrument}"

# qtables
bash file_path.sh ultima_empirical_q_table.csv

qtable_file_name="ultima_empirical_q_table.csv"
echo "qtable file: \${qtable_file_name}"


# Prepare Prelude configuration
cat << EOL >> prelude_config.yaml
general_settings:
  chunk_size: ${params.prelude.chunk_size}
  output_dir: "${sample_id}"
  trim_mode: ${trim_action}
  output_unresolved: ${output_trimmed_reads}
  output_discarded: ${output_discarded_reads}
  split_discarded: ${split_discarded_reads}
  mode: $assay_mode

steps:
  - name: "IlluminaAdaptorTrimmer"
    type: "ScarAdapterFilter"
    config:
      R1_adapter_sequence: "CTACACGACGCTCTTCCGATCT"
      scar_filter_action: "both"
      store_scar_count_stats: False
  - name: "Quality trim single read"
    type: "QualityTrimmer"
    config:
      back_trim_R1: ${params.prelude.back_quality_trim}
  - name: "BackIlluminaAdaptorTrimmer"
    type: "BackAdapterTrimmer"
    config:
      R1_adapter_sequence: "AGATCGGAAGAGCACACGTCTG"
  - name: "SplitSingleRead"
    type: "SplitSingleRead"
    config:
      R1_adapter_sequence: "${r1_hp}"
      max_error_rate: ${hp_max_error_rate}
      min_overlap: ${hp_min_overlap}
      min_read_length: ${min_length}
  - name: "SplitSingleReadMissingHairpin"
    type: "SplitSingleReadMissingHairpin"
    config:
      max_error_rate: ${hp_max_error_rate}
      min_read_length: ${min_length}
      kmer_size: 12
      step_size: 3
  - name: "Hard trim"
    type: "HardCutter"
    config:
      front_cut_r1: ${r1_front_trim}
      front_cut_r2: ${r2_front_trim}
      back_cut_r1: ${r1_back_trim}
      back_cut_r2: ${r2_back_trim}
EOL

if [[ ${params.prelude.mean_quality_R1} != 0 ]] || 
  [[ ${params.prelude.mean_quality_R2} != 0 ]]
then
cat << EOL >> prelude_config.yaml
  - name: "Quality trim"
    type: "QualityTrimmer"
    config:
      mean_quality_R1: ${params.prelude.mean_quality_R1}
      mean_quality_R2: ${params.prelude.mean_quality_R2}
EOL
fi

cat << EOL >> prelude_config.yaml
  - name: "Concatemer filter"
    type: "ConcatemerFilter"
    config:
      R1_adapter_sequence: "${r1_hp}"
      R2_adapter_sequence: "${r2_hp}"
      min_overlap: ${hp_min_overlap}
      max_error_rate: ${hp_max_error_rate}
      concatemer_filter_action: "discard"
  - name: "max N filter"
    type: "MaxNFilter"
    config:
      max_N: ${max_n}
  - name: "min length filter"
    type: "MinLengthFilter"
    config:
      min_length: ${min_length}
  - name: "biopython resolve"
    type: "UltimaResolve"
    config:
      rescue_mismatch_threshold_accept: ${params.prelude.rescue_mismatch_threshold_accept}
      end_gap_penalty: 0
      end_extend_gap_penalty: 0
      left_mismatch_aware_trimming: True
      log_additional_stats: ${log_additional_resolution_stats}
      store_resolution_type : ${store_resolution_type}
  - name: "create resolved read"
    type: "CreateResolvedRead"
EOL

if [[ ${params.prelude.phred} == "qtable" ]] && [[ -f \$qtable_file_name ]]
then
echo "Qtable FOUND."
cat << EOL >> prelude_config.yaml
  - name: "qtable phred resolve"
    type: "PhredUltimaQtableResolve"
    config:
      quality_table_path: \$qtable_file_name
EOL
else
echo "Qtable NOT FOUND, resorting to MIN strategy"
cat << EOL >> prelude_config.yaml
  - name: "resolve phred"
    type: "PhredMinResolve"
EOL
fi

cat << EOL >> prelude_config.yaml
  - name: "mask c"
    type: "MaskEndC"
    config:
     num_bp_masked: ${mask_end_cs}
  - name: "compute MM tag"
    type: "ComputeBasemodTag"
    config:
     store_epigenetic_seq: ${store_resolved_epigenetic_sequence}
     store_original_quality: ${store_original_quality}
EOL

ls

cat prelude_config.yaml


prelude -r1 $r1 \
-c prelude_config.yaml \
-p ${sample_id}_${lane}_ \
-n $task.cpus

ls ./${sample_id}

mv ./${sample_id}/${sample_id}_${lane}_successful_RR.fq.gz .

"""

      }

}