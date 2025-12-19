/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process GENOTYPE_GVCFS {

    cpus 4
    memory '16GB'

    container "$params.registry/gatk:$params.image_versions.gatk"
    
    tag "Interval: ${interval_id}"

    input:
      tuple path(variants_db_tar_gz), path(interval), val(interval_id)
      path(ref_genome_gz)
      path(ref_genome_fai)
      path(ref_genome_dict)
      path(filtered_genome_dict)

    output:
      tuple path("joint_genotyping*.vcf.gz"), path("joint_genotyping*.vcf.gz.tbi")

    script:

      // We don't use more that 90% of total memory for the Java heap
      // in order to avoid memory exhaustion
      max_heap_size = task.memory.mega.intdiv(10) * 9

      """

        # Decompress joint variants database and reference genome
        tar -xzf ${variants_db_tar_gz}
        gunzip -f ${ref_genome_gz}

        # Create directory for temporary files
        mkdir \${PWD}/temp_files

        # Perform joint genotyping
        gatk --java-options -Xmx${max_heap_size}m GenotypeGVCFs \
             -R ${ref_genome_gz.baseName} \
             -V gendb://${variants_db_tar_gz.getBaseName(2)} \
             -L ${interval} \
             --sequence-dictionary ${filtered_genome_dict} \
             --tmp-dir \${PWD}/temp_files \
             -O joint_genotyping_${interval_id}_unsorted.vcf.gz

        # Sort vcf file by contigs in reference genome
        gatk --java-options "-Xmx${max_heap_size}m" SortVcf -I joint_genotyping_${interval_id}_unsorted.vcf.gz \
                -SD ${filtered_genome_dict} -O joint_genotyping_${interval_id}.vcf.gz

        # Create index for sorted VCF
        gatk --java-options "-Xmx${max_heap_size}m" IndexFeatureFile -I joint_genotyping_${interval_id}.vcf.gz

        # Remove unsorted VCF and index
        rm joint_genotyping_${interval_id}_unsorted.vcf.gz*

      """
}
