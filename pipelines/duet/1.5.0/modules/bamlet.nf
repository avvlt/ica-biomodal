/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process BAMLET {

    cpus 8
    memory '8GB'

    // Genome BAM
    // Default mode:  Deduplicated Genome BAM published to dedup_genome_bams/
    // Targeted mode: Marked Duplicate BAM published to /marked_dup_genome_bams/ but only in debug/verbose modes
    publishDir enabled: params.debug || params.verbose ||
                        ((!params.targeted) && params.publish_by_default.bamlet_dedup_genome &&
                        !(params.publish_crams || params.run_internal_analysis)),
               path:    "$params.publish_path/sample_outputs/bams/",
               pattern: '*.genome.*.bam*',
               mode:    'copy'

    // Short Control BAM
    publishDir enabled: params.debug || params.verbose || params.publish_by_default.bamlet_short_ctrls,
               path:    "$params.publish_path/controls/bams/",
               pattern: '*ctrls-short*.bam*',
               mode:    'copy'

    // Full depth Long Control BAM
    publishDir enabled: params.debug || params.verbose ||
                        (params.publish_by_default.bamlet_long_ctrls && params.long_control_depth <  0) ||
                        (params.publish_by_default.bamlet_long_ctrls && !params.dedup_long_ctrls) ||
                        (params.long_control_depth > 0 && params.publish_by_default.bamlet_full_depth_long_ctrls),
               path:    "$params.publish_path/controls/bams/",
               pattern: "*ctrls-long*.bam*",
               mode:    'copy',
               saveAs: { filename -> filename.contains(".${params.long_control_depth}X") ? null : filename }

    // downsampled Long Control BAM
    publishDir enabled: params.debug || params.verbose ||
                        (params.long_control_depth > 0 && params.publish_by_default.bamlet_long_ctrls),
               path:    "$params.publish_path/controls/bams/",
               pattern: "*ctrls-long*.${params.long_control_depth}*.bam*",
               mode:    'copy'

    // Decoy Contig BAM
    publishDir enabled: params.debug,
               path:    "$params.publish_path/sample_outputs/bams/decoy_contigs/",
               pattern: '*non-primary-assembly*.bam*',
               mode:    'move'

    // Targeted BAM
    publishDir enabled: !(params.publish_crams || params.run_internal_analysis) &&
                        params.targeted &&
                        (params.debug || params.verbose || params.publish_by_default.bamlet_targeted),
               path:    "$params.publish_path/sample_outputs/bams/",
               pattern: '*targeted*.bam*',
               mode:    'copy'

    // Bamlet Stats
    publishDir enabled: params.debug || params.verbose,
               path:    "$params.publish_path/diagnostics/bamlet/",
               pattern: '*.json',
               mode:    'copy'

    container "$params.registry/bamlet:$params.image_versions.bamlet"

    tag "$sample_id"

    input:
      tuple val(sample_id), path(bam), path(bai)
      path(genome_bed)
      path(short_ctrl_bed)
      path(long_ctrl_bed)
      path(primary_assembly_bed)
      path(targeted_panel_bed)
      path(blacklist_bed)
      path(unmapped_read_count)

    output:
      path("*.json")
      tuple val(sample_id), path("*genome*.bam"), path("*genome*.bai") 
      tuple val(sample_id), path("*ctrls-short*.bam"), path("*ctrls-short*.bai") optional true
      tuple val(sample_id), path("*ctrls-long*.bam"), path("*ctrls-long*.bai") optional true
      tuple val(sample_id), path("*targeted*.bam"), path("*targeted*.bai") optional true
      tuple val(sample_id), path("*non-primary-assembly*.bam"), path("*non-primary-assembly*.bai") optional true



    when:
      params.debug || params.run_by_default.one_step_bamlet


    script:

      def additional_args = ""
      def blacklist_filter = false
      def targeted_mode = false
      def interim_bam = "${sample_id}.interim.bam"
      def targeted_rm_dups_flag = ""
      def mito_contig = "chrM"
      def contigs_to_count = ""
      def contigs_to_count_friendly_name = ""

      if (blacklist_bed){
        blacklist_filter = true
      }

      if (targeted_panel_bed && params.targeted){
        targeted_mode = true
        if (params.bamlet.rm_targeted_dups){
          targeted_rm_dups_flag = "-F 1024"
        }
      }

      if (!params.dedup_genome){
        additional_args = additional_args + " --dedup_action_genome reset"
      } else if (targeted_mode) {
        // marked duplicates in targeted mode
        additional_args = additional_args + " --dedup_action_genome mark"
      }

      
      if (primary_assembly_bed) {
        // Filter for primary-assembly if available
        additional_args = additional_args + " --primary_genome_bed_path ${primary_assembly_bed}"
        if (params.bamlet.output_non_primary_assembly){
          additional_args = additional_args + " --output_non_primary_assembly"
        }
      }

      

      if (!params.dedup_long_ctrls || params.prelude.override_sequencer == "ultima"){
        additional_args = additional_args + " --dedup_action_longctrl reset"
      }
      if (params.bamlet.excl_contigs != "") {
        additional_args = additional_args + " --exclude_contigs ${params.bamlet.excl_contigs}"
      }

      if (params.bamlet.min_map_qual != 1) {
        additional_args = additional_args + " --mapq_threshold ${params.bamlet.min_map_qual}"
      }

      // dont downsample in ultima mode, as this wipes duplicate flag, and runs samtools markdup
      // we want to use duplicate flag marked with ultima deduplication
      if (params.long_control_depth > 0 && params.dedup_long_ctrls){ 
        additional_args = additional_args + " --longctrl-downsample-depth ${params.long_control_depth}"
      }



      if (params.genomes[ params.ref_genome ].mitochondria){
        //overwrite mito_contig var from genomes config
        mito_contig = params.genomes[ params.ref_genome ].mitochondria
      }

      if (params.bamlet.cov_bin_size != 50){
        additional_args = additional_args + " --coverage_bin_size ${params.bamlet.cov_bin_size}"
      }

      // if we are running internal analysis, set stats verbosity to a minimum of 2
        if (params.run_internal_analysis && params.bamlet.verbosity < 2){
        additional_args = additional_args + " --stats_verbosity 2"
      } else {
        additional_args = additional_args + " --stats_verbosity ${params.bamlet.verbosity}"
      }

      // count mitochondrial reads in internal mode
      if (params.run_internal_analysis){

        contigs_to_count = contigs_to_count + " " + mito_contig
        contigs_to_count_friendly_name = contigs_to_count_friendly_name + " " + "chrM"
        if (params.ref_genome.contains("e_coli")){
          contigs_to_count = contigs_to_count + " CP047231.1"
          contigs_to_count_friendly_name = contigs_to_count_friendly_name + " ecoli"
        }

        additional_args = additional_args + " --contigs_to_count ${contigs_to_count} --contigs_to_count_names ${contigs_to_count_friendly_name}"
      }

      if (params.trim_mode == "hartwig" && params.prelude.mask_end_cs > 0){
          softmask_cmd = """
              mv ${bam} interim.bam
              python nextflow-bin/softmask_tail_c_bam.py -i interim.bam -o ${bam} -n ${params.prelude.mask_end_cs} -t ${task.cpus}
          """.stripIndent()
      } else {
          softmask_cmd = ""
      }

      add_unmapped_reads_to_bam_stats = unmapped_read_count ? true : false

      """
      #!/usr/bin/env bash

      ${softmask_cmd}

      if ${blacklist_filter} ; then
        echo "Blacklist bed ${blacklist_bed} provided, filtering bam file"
        blacklist_bam="${sample_id}.blacklisted.bam"
        samtools view -c -@ ${task.cpus} -L ${blacklist_bed} ${bam} > ${sample_id}.blacklist_reads.txt
        samtools view -@ ${task.cpus} -L ${blacklist_bed} -U \${blacklist_bam} -o /dev/null ${bam}
        mv \${blacklist_bam} ${bam}
        samtools index -@ ${task.cpus} "${bam}"
      fi

      bamlet \
        --bam_path ${bam} \
        --genome_bed_path ${genome_bed} \
        --long_ctrl_bed_path ${long_ctrl_bed} \
        --short_ctrl_bed_path ${short_ctrl_bed} \
        --discard_flags "$params.bamlet.discard_flags" \
        --n_threads ${task.cpus} \
        ${additional_args}

      if ${add_unmapped_reads_to_bam_stats} ; then
        add_unmapped_reads_to_bamlet_stats.py .
        bam_stats=\$(ls *.json)
        echo "Adding unmapped reads ${unmapped_read_count} to bamlet stats \${bam_stats}"
        add_unmapped_reads_to_bamlet_stats.py -b \${bam_stats} -u ${unmapped_read_count}
      fi

      for pattern in "genome" "ctrls-long" "ctrls-short" "non-primary-assembly"; do
        for out_bam in \$(ls ${sample_id}.*\${pattern}*.bam 2>/dev/null); do
          samtools index -@ ${task.cpus} "\${out_bam}"
        done
      done

      ## if targeted mode, create an additional filtered BAM
      if ${targeted_mode} ; then
        genome_bam=\$(ls ${sample_id}.genome.*.bam)
        targeted_bam="\${genome_bam/.genome./.targeted.}"

        echo "Filtering \${genome_bam} based on ${targeted_panel_bed} to generate \${targeted_bam}"

        samtools view -@ ${task.cpus} ${targeted_rm_dups_flag} -L "${targeted_panel_bed}" "\${genome_bam}" -b -o "\${targeted_bam}"

        samtools index -@ ${task.cpus} "\${targeted_bam}"

      fi

      echo tag ${sample_id}

      """
}
