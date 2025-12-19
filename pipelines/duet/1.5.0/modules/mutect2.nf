/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process MUTECT2 {

    cpus 16
    memory '64GB'

    publishDir "$params.publish_path/sample_outputs/variant_call_files/somatic",
               enabled: !params.filter_somatic_variants,
               pattern: "*somatic.vcf.gz*",
               mode: 'copy',
               saveAs: { filename -> filename.contains(".stats") ? null : filename }

    publishDir "$params.publish_path/sample_outputs/variant_call_files/somatic",
               enabled: params.filter_somatic_variants,
               pattern: "*somatic.filtered.vcf.gz*",
               mode: 'copy',
               saveAs: { filename -> filename.contains(".stats") ? null : filename }

    publishDir "$params.publish_path/sample_outputs/variant_call_files/somatic/stats",
               enabled: !params.filter_somatic_variants,
               pattern: "*stats",
               mode: 'copy'

    container "$params.registry/gatk:$params.image_versions.gatk"

    tag "$sample_id"

    input:
      tuple val(sample_id), path(bam), path(bai), val(tag)
      path(ref_genome_gz)
      path(ref_genome_fai)
      path(ref_dict)
      path(ref_genome_bed)
      val(region)
      path(region_bed)

    output:
      tuple val(sample_id), path("*vcf.gz"), path("*vcf.gz.tbi"), path("*stats")
      path("${bam.getBaseName()}.mutect2_counts.txt")

    script:

      // We don't use more than 75% of total memory for the Java heap
      max_heap_size = (task.memory.mega * 0.75).toInteger()
      if (max_heap_size < 1) {
        println("mutect2.nf:::")
        println("\${max_heap_size} = ${task.memory}* 75%, max_heap_size throws / by zero error")
      }

      cpus_per_hmm = task.cpus
      hmms_per_process = task.cpus
      mem_per_process = max_heap_size

      output_vcf = "${bam.getBaseName()}.somatic.vcf.gz"
      filtered_vcf = "${bam.getBaseName()}.somatic.filtered.vcf.gz"
      contig_list = ""

      if (region == ""){
         // We parallelise over chromosomes/contigs if no region is provided
         cpus_per_hmm = 4
         if (task.cpus.toInteger() <= 4) {
            cpus_per_hmm = task.cpus.toInteger()
            println("\${task.cpus}: ${task.cpus}, hmms_per_process throws / by zero error when processing 4 hmm per cpu, cpus_per_hmm default to ${task.cpus}")
         }
         hmms_per_process = task.cpus.toInteger().intdiv(cpus_per_hmm)
         mem_per_process = max_heap_size.intdiv(hmms_per_process)
         output_vcf = "part_{#}_somatic.vcf.gz"
         filtered_vcf = "part_{#}_filtered.vcf.gz"

         // Fetch contigs for genome
         contig_list = params.genomes.get(params.ref_genome).get("contigs")
      }

      if (params.lenient_somatic_variants) {
        additional_args = "--initial-tumor-lod 0  " +
                          "--tumor-lod-to-emit 0  " +
                          "--f1r2-max-depth 100000  " +
                          "--f1r2-min-bq 0  " +
                          "--min-base-quality-score 0  " +
                          "--minimum-mapping-quality ${params.bamlet.min_map_qual} " +
                          "--max-reads-per-alignment-start 0  " + // 0 diasbles the filter
                          "--disable-tool-default-read-filters  "
      } else {
          additional_args = ""
      }

      refresh_bam_index = ""
      if (task.executor in params.cloud_executors) {
        refresh_bam_index = "touch " + bai
      }

      """
          # Touch bai file such that it has a more recent modification date than the bam file
          ${refresh_bam_index}

          # GATK needs the reference genome to be uncompressed
          gunzip -f ${ref_genome_gz}

          # Create directory for temporary files
          mkdir \${PWD}/temp_files

          if [[ -n "$region" ]]; then
            echo $region > chroms.txt
          elif [[ -n "$region_bed" ]]; then
            cut -f1 $region_bed | sort -u > chroms.txt
          else
            # Convert "chr {tab} start {tab} end" to "chr:{start+1}-end".
            # Note: Format has to be one-based, hence the '+1' part.
            # We will parallelise over the chromosomes 1-22,X,Y,M
            # and group the other contigs into an interval file

            # Load and run bash function to prepare parallelisation of contigs
            source prepare_parallelisation.sh
            prepare_parallelisation --ref_genome_bed ${ref_genome_bed} --primary_assemblies "${contig_list}" > chroms.txt
          fi

          # Make a list of the chromosomes that are present in the BAM file 
          # Then use them to filter the chromosome and contig lists
          samtools view -H ${bam} | grep -P '^@SQ' | cut -f2 | cut -d':' -f2 > bam_chroms.txt
          grep -Fwf bam_chroms.txt chroms.txt > filtered_chroms.txt
          if [ -f contigs.intervals ] ; then
            grep -Fwf bam_chroms.txt contigs.intervals > filtered_contigs.intervals
            mv filtered_contigs.intervals contigs.intervals
            echo contigs.intervals >> filtered_chroms.txt
          fi

          cat filtered_chroms.txt | parallel -j $hmms_per_process -k \
            gatk --java-options -Xmx${max_heap_size}m Mutect2 \
                 --native-pair-hmm-threads ${cpus_per_hmm} \
                 -R ${ref_genome_gz.getBaseName()} \
                 -I ${bam} \
                 -L {} \
                 -O ${output_vcf} \
                 ${additional_args}

          if [[ ! -n "$region" ]]; then
            # We merge the contig-specific vcfs
            ls -v part_*_somatic*.vcf.gz > somatic_vcfs.list
            gatk --java-options "-Xmx${max_heap_size}m" MergeVcfs -I somatic_vcfs.list -O ${bam.getBaseName()}.somatic.vcf.gz

            ## MERGE stats files
            all_stats=""
            for f in `ls -v part_*_somatic*.vcf.gz.stats`
              do all_stats="\$all_stats -stats \$f "
            done

            gatk --java-options "-Xmx${max_heap_size}m" MergeMutectStats \
                 \$all_stats \
                -O ${bam.getBaseName()}.somatic.vcf.gz.stats
          fi

          # Having merged the VCFs, we can remove the separate parts
          if [ -f part_1_somatic*.vcf.gz ] ; then
            rm *part*
          fi

          n_unfiltered_variants=\$(zcat ${bam.getBaseName()}.somatic.vcf.gz | grep -v '^#' | wc -l)
          echo "Number of unfiltered variants: \${n_unfiltered_variants}"
          echo "n_unfiltered_variants: \${n_unfiltered_variants}" > ${bam.getBaseName()}.mutect2_counts.txt

          if (${params.filter_somatic_variants}); then
            # Run FilterMutectCalls using the existing chroms.txt
            cat filtered_chroms.txt | parallel -j $hmms_per_process -k \
              gatk --java-options -Xmx${max_heap_size}m FilterMutectCalls \
                   -R ${ref_genome_gz.getBaseName()} \
                   -V ${bam.getBaseName()}.somatic.vcf.gz \
                   -L {} \
                   --stats ${bam.getBaseName()}.somatic.vcf.gz.stats \
                   --tmp-dir \${PWD}/temp_files \
                   -O ${filtered_vcf}

            if [[ ! -n "$region" ]]; then
              # We merge the contig-specific vcfs
              ls -v part_*_filtered.vcf.gz > filtered_vcfs.list
              gatk --java-options "-Xmx${max_heap_size}m" MergeVcfs -I filtered_vcfs.list -O ${bam.getBaseName()}.somatic.filtered.vcf.gz
            elif [[ "${filtered_vcf}" != "${bam.getBaseName()}.somatic.filtered.vcf.gz" ]]; then
              # Rename the output file only if the names are different
              mv ${filtered_vcf} ${bam.getBaseName()}.somatic.filtered.vcf.gz
            fi

            # Having merged the VCFs, we can remove the separate parts
            if [ -f part_1_filtered*.vcf.gz ] ; then
              rm *part*
            fi

            n_filtered_variants=\$(zcat ${bam.getBaseName()}.somatic.filtered.vcf.gz | awk '!/^#/ && \$7 == "PASS"' | wc -l)
            echo "Number of filtered variants: \${n_filtered_variants}"
            echo "n_filtered_variants: \${n_filtered_variants}" >> ${bam.getBaseName()}.mutect2_counts.txt
          fi

          echo 'tag ${sample_id}'
      """

}
