/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process REFERENCE_EDITOR {

    cpus 16
    memory '16GB'

    publishDir "$params.publish_path/vcf_mod_reference_files/",
               pattern: "*_ref.fa",
               mode: 'copy'
    publishDir "$params.publish_path/vcf_mod_reference_files/",
               pattern: "*_ref.fa.fai",
               mode: 'copy'
    publishDir "$params.publish_path/vcf_mod_reference_files/",
               pattern: "*.filtered.vcf",
               mode: 'copy'

    container "$params.registry/gatk:$params.image_versions.gatk"

    tag "$sample_id"

    input:
      tuple val(sample_id), path(vcf_gz), path(vcf_tbi)
      path(ref_genome_gz)
      path(ref_genome_fai)
      path(ref_genome_dict)
      path(ref_genome_bed)

    when:
      params.debug || params.run_by_default.variant_calling

    output:
      tuple val(sample_id), path("*_ref.fa"), path("*_ref.fa.fai")
      path ("*.filtered.vcf")

    script:

      // We don't use more that 75% of total memory for the Java heap
      // in order to avoid memory exhaustion

      max_heap_size = (task.memory.mega * 0.75).toInteger()
      if (max_heap_size < 1) {
        println("reference_editor.nf:::")
        println("\${max_heap_size} = ${task.memory}* 75%, max_heap_size throws / by zero error")
      }

      cpus_per_hmm = 4
      if (task.cpus.toInteger() <= 4) {
        cpus_per_hmm = task.cpus.toInteger()
        println("\${task.cpus}: ${task.cpus}, hmms_per_process throws / by zero error when processing 4 hmm per cpu, cpus_per_hmm default to ${task.cpus}")
      }
      hmms_per_process = task.cpus.toInteger().intdiv(cpus_per_hmm)
      mem_per_process = max_heap_size.intdiv(hmms_per_process)

      vcf_base_name = "${vcf_gz.baseName}"
      vcf_filtered_name = "${vcf_gz.getSimpleName()}.filtered.vcf"
      output_ref = "${vcf_gz.getSimpleName()}_ref.fa"


      """
          # uncompress the vcf
          gunzip -f ${vcf_gz}

          # prepare regions for paralellisation
          # Convert "chr {tab} start {tab} end" to "chr:{start+1}-end".
          # Note: Format has to be one-based, hence the '+1' part.
          # We will parallelise over the chromosomes 1-22,X,Y,M
          cat ${ref_genome_bed} | grep -P 'chr[\\dXYM]+\\s' | awk '{print \$1 ":" \$2+1 "-" \$3}' > chroms.txt
          # But group the other contigs into an interval file
          cat ${ref_genome_bed} | grep -Pv 'chr[\\dXYM]+\\s' | awk '{print \$1 ":" \$2+1 "-" \$3}' > contigs.intervals
          echo contigs.intervals >> chroms.txt

          ### EXCLUDE INDELS

          gatk SelectVariants -V ${vcf_base_name} -O ${sample_id}_snp_only.vcf \
            --select-type-to-include SNP

          ### FILTER VCF

          # use --filter-expression to provide a single filter compound in line with GATK documentation
          gatk VariantFiltration -V ${sample_id}_snp_only.vcf\
            -O ${vcf_filtered_name}\
            --filter-expression ${params.vcf_filter_expression}\
            --filter-name "cegx_filter"

          ### PRODUCE ALTERNATIVE REFERENCE

          # reference dict and index files passed as inputs

          # uncompress the reference
          gunzip -f ${ref_genome_gz}

          # index vcf file
          gatk IndexFeatureFile -I ${vcf_filtered_name}

          # generate alternative reference file
          # use IUPAC ambiguity codes for het SNPs
          cat chroms.txt | parallel -j ${hmms_per_process} -k \
            gatk --java-options -Xmx${mem_per_process}m FastaAlternateReferenceMaker \
             -R ${ref_genome_gz.baseName} \
             -V ${vcf_filtered_name} \
             -L {} \
             -O {}.fa \
             --use-iupac-sample ${sample_id}

          # concat partial outputs
          while read line
          do
            cat \${line}.fa >> temp.fa
            rm \${line}.fa
          done < chroms.txt

          # reformat contigs names (e.g. from ">1 chr1:1-200" to ">chr1")
          sed 's/:.*//;s/>.* />/' temp.fa > ${output_ref}

          # delete temp ref
          rm temp.fa

          # index ref file
          samtools faidx ${output_ref}

          echo 'tag ${sample_id}'
      """
}
