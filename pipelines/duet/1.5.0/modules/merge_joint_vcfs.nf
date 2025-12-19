/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process MERGE_JOINT_VCFS {

    cpus 4
    memory '16GB'

    publishDir "$params.publish_path/sample_outputs/variant_call_files/germline/",
               pattern: "*joint_genotyping.vcf.gz*",
               mode: 'copy'

    container "$params.registry/gatk:$params.image_versions.gatk"

    input:
      path(gvcfs)
      path(ref_genome_dict)

    output:
      // The joint genotyping VCF to be published
      tuple path("*joint_genotyping.vcf.gz"), path("*joint_genotyping.vcf.gz.tbi")
      // The atomised version used as an input for ASM
      tuple path("*joint_genotyping.atomised.vcf.gz"), path("*joint_genotyping.atomised.vcf.gz.tbi")

    script:

      // We don't use more that 75% of total memory for the Java heap
      // in order to avoid memory exhaustion
      max_heap_size = task.memory.mega.intdiv(4) * 3

      """
        ls

        # Make a list of the vcfs to be merged
        ls -v joint_genotyping_*.vcf.gz > joint_vcfs.list
        gatk --java-options "-Xmx${max_heap_size}m" MergeVcfs -I joint_vcfs.list -O joint_genotyping_unsorted.vcf.gz

        # Sort VCF to be in the order of the original reference genome
        gatk --java-options "-Xmx${max_heap_size}m" SortVcf -I joint_genotyping_unsorted.vcf.gz \
                -SD ${ref_genome_dict} -O ${params.run_name}_joint_genotyping.vcf.gz

        # Create index for VCF
        gatk --java-options "-Xmx${max_heap_size}m" IndexFeatureFile -I ${params.run_name}_joint_genotyping.vcf.gz


        bcftools norm -a -m - -O b -o ${params.run_name}_joint_genotyping.atomised.vcf.gz ${params.run_name}_joint_genotyping.vcf.gz
        tabix -p vcf ${params.run_name}_joint_genotyping.atomised.vcf.gz

      """
}
