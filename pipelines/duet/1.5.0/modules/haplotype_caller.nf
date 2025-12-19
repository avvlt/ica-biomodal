/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/
process HAPLOTYPE_CALLER {

    cpus 16
    memory '64GB'

    publishDir "$params.publish_path/sample_outputs/variant_call_files/germline",
                pattern: "*.output.vcf.gz*",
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
      tuple val(sample_id), path("*.output.vcf.gz"), path("*.output.vcf.gz.tbi")
      tuple val(sample_id), path("*.atomised.vcf.gz"), path("*.atomised.vcf.gz.tbi")
      path("*filtered.dict")

    script:

      // We don't use more that 75% of total memory for the Java heap
      // in order to avoid memory exhaustion
      max_heap_size = (task.memory.mega * 0.75).toInteger()
      if (max_heap_size < 1) {
        throw new Exception("\${max_heap_size} = ${task.memory}* 75%, max_heap_size throws / by zero error")
      }

      cpus_per_hmm = task.cpus
      hmms_per_process = task.cpus
      mem_per_process = max_heap_size

      def additional_args = ""
      def output_name_tag = ""
      if (params.use_gvcf) {

         additional_args += "-ERC GVCF"
         output_name_tag += ".g"
      }

      contig_list = ""
      output_vcf = "${bam.getBaseName()}${output_name_tag}.output.vcf.gz"

      if (region == ""){
         // We parallelise over chromosomes/contigs if no region is provided
         cpus_per_hmm = 4
         if (task.cpus.toInteger() <= 4) {
            cpus_per_hmm = task.cpus.toInteger()
            println("\${task.cpus}: ${task.cpus}, hmms_per_process throws / by zero error when processing 4 hmm per cpu, cpus_per_hmm default to ${task.cpus}")
         }

         hmms_per_process = task.cpus.toInteger().intdiv(cpus_per_hmm)
         mem_per_process = max_heap_size.intdiv(hmms_per_process)
         output_vcf = "part_{#}_germline.vcf.gz"

         //Fetch contigs for genome
         contig_list = params.genomes.get(params.ref_genome).get("contigs")
      }

      refresh_bam_index = ""
      if (task.executor in params.cloud_executors) {
        refresh_bam_index = "touch " + bai
      }


      """
          #Touch bai file such that it has a more recent modification date than the bam file
          ${refresh_bam_index}

          #GATK needs the reference genome to be uncompressed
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

            #Load and run bash function to prepare parallelisation of contigs
            source prepare_parallelisation.sh
            prepare_parallelisation --ref_genome_bed ${ref_genome_bed} --primary_assemblies \"${contig_list}\" > chroms.txt
          fi

          # Make a list of the chromosomes that are present in the BAM file 
          # Then use them to filter the chromosome and contig lists
          samtools view -H ${bam} | grep -P '^@SQ' | cut -f2 | cut -d':' -f2 > bam_chroms.txt
          grep -Fwf bam_chroms.txt chroms.txt > filtered_chroms.txt
          if [ -f contigs.intervals ] ; then
             grep -Fwf bam_chroms.txt contigs.intervals> filtered_contigs.intervals
             mv filtered_contigs.intervals contigs.intervals
             echo contigs.intervals >> filtered_chroms.txt
          fi

          # Also filter the reference dictionary so that it can be used in subsequent processes
          head -1 ${ref_dict} > ${ref_dict.getBaseName()}_filtered.dict
          grep -Fwf bam_chroms.txt ${ref_dict} >> ${ref_dict.getBaseName()}_filtered.dict

          cat filtered_chroms.txt | parallel -j $hmms_per_process -k \
              gatk --java-options -Xmx${mem_per_process}m HaplotypeCaller \
                   --native-pair-hmm-threads ${cpus_per_hmm} \
                   -R ${ref_genome_gz.getBaseName()} \
                   -I ${bam} \
                   -L {} \
                   -O ${output_vcf} \
                   --tmp-dir \${PWD}/temp_files \
                   ${additional_args}

          if [[ ! -n "$region" ]]; then

            # We merge the contig-specific vcfs
            ls -v part_*_germline*.vcf.gz > germline_vcfs.list
            gatk --java-options "-Xmx${max_heap_size}m" MergeVcfs -I germline_vcfs.list -O ${bam.getBaseName()}${output_name_tag}.output.vcf.gz

          fi

          # Having merged the VCFs, we can remove the separate parts
          if [ -f part_1_germline*.vcf.gz ] ; then
             rm *part*
          fi

          bcftools norm -a -m - -O b -o ${bam.getBaseName()}${output_name_tag}.atomised.vcf.gz ${bam.getBaseName()}${output_name_tag}.output.vcf.gz
          tabix -p vcf ${bam.getBaseName()}${output_name_tag}.atomised.vcf.gz

          echo 'tag ${sample_id}'

      """
}
