/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process GENOMICS_DB_IMPORT {

    cpus 16
    memory '64GB'
    disk '800GB'

    container "$params.registry/gatk:$params.image_versions.gatk"
    
    tag "Interval: ${interval_id}"

    input:
      path(gvcfs)
      path(interval)
      val(region)

    output:
      tuple path("joint_variants.db.tar.gz"), path(interval), val(interval_id)

    script:

      // We don't use more that 75% of total memory for the Java heap
      // in order to avoid memory exhaustion
      max_heap_size = task.memory.mega.intdiv(4) * 3

      interval_id = "$interval" - "-scattered.interval_list"


      additional_flags = ""
      if (region == ""){
        additional_flags = "--merge-contigs-into-num-partitions 50"
      }


      """

        # Define all the gvcfs
        all_gvcf_files=""
        for i in `ls -v *.g.*vcf.gz`; do all_gvcf_files="\${all_gvcf_files} -V \${i}" ; done
        echo \$all_gvcf_files > vcf_files_merged

        cat vcf_files_merged

        # Create directory for temporary files
        mkdir \${PWD}/temp_files

        # Create joint genomics database
        gatk --java-options -Xmx${max_heap_size}m GenomicsDBImport \
             \${all_gvcf_files} \
             -L ${interval} \
             --genomicsdb-workspace-path "joint_variants.db" \
             --tmp-dir \${PWD}/temp_files \
             --max-num-intervals-to-import-in-parallel ${task.cpus} ${additional_flags}

        # Compress database to file
        tar -czf joint_variants.db.tar.gz joint_variants.db

      """
}
