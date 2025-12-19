/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/
process ASM {

    cpus 16
    memory '32GB'

    publishDir path: "$params.publish_path/sample_outputs/allele_specific_methylation/",
               pattern: "*.asm.csv",
               mode: 'copy'
    publishDir enabled: params.debug || params.verbose,
               path: "$params.publish_path/diagnostics/asm/",
               pattern: "*.asm_summary.csv",
               mode: 'copy'               

    container "$params.registry/asm:$params.image_versions.asm"

    tag "${vcf_tag}, ${sample_id}"

    input:
        tuple val(sample_id), path(bam), path(bai), path(vcf), path(vcf_index), val(vcf_tag)
        val(mode)

    output:
        path("*.asm.csv")
        path("*C.asm_summary.csv")
        path("*.all_mod.asm_summary.csv")

    when:
        params.compute_asm

    script:

      """
        asm --output-dir . --prefix ${sample_id} --vcf-path ${vcf} --bam-path ${bam} \
                            --min-reads ${params.asm_min_reads} --cpu-count ${task.cpus} \
                            --test-type ${params.asm_test}  \
                            --min-mapping-quality ${params.asm_min_map_qual}

        echo 'tag ${sample_id}'

        modC_file="${sample_id}.modC.asm_summary.csv"
        echo "\$modC_file"
        output_file="${sample_id}.all_mod.asm_summary.csv"
        echo "\$output_file"

        # Add the header from the first file
        head -n 1 "\$modC_file" > "\$output_file"
        # Add the relevant lines from the modC file
        tail -n +2 "\$modC_file" | sed -e 's/LOW_METH_DIFF/LOW_METH_DIFF_MODC/g' -e 's/PASS/PASS_MODC/g' >> "\$output_file"
        
        # In evoC mode, concatenate all the asm summary files for different C modifications
        if [ ${mode} == "6bp" ]; then
            # Add the relevant lines from the hmC and mC files
            mc_file="\${modC_file/modC/mC}"
            echo "\$mc_file"
            if [ -e \$mc_file ]; then
                grep -E 'LOW_METH_DIFF|PASS' "\$mc_file" | sed -e 's/LOW_METH_DIFF/LOW_METH_DIFF_MC/g' -e 's/PASS/PASS_MC/g' >> "\$output_file"
            else
                echo "File \$mc_file does not exist. Skipping."
            fi
            
            hmc_file="\${modC_file/modC/hmC}"
            echo "\$hmc_file"
            if [ -e \$hmc_file ]; then
                grep -E 'LOW_METH_DIFF|PASS' "\$hmc_file" | sed -e 's/LOW_METH_DIFF/LOW_METH_DIFF_HMC/g' -e 's/PASS/PASS_HMC/g' >> "\$output_file"
            else
                echo "File \$hmc_file does not exist. Skipping."
            fi
        fi
      """
}

process MERGE_ASM_OUTPUTS {

    cpus 1
    memory '1GB'

    publishDir "$params.publish_path/sample_outputs/allele_specific_methylation/"

    container "$params.registry/samtools:$params.image_versions.samtools"

    input:
        path(asm_csvs)
        val(mode)

    output:
        path("all_samples.*.asm.csv")

    when:
        params.compute_asm

    script:
        """

        # Concatenate all the asm files
        cat *modC.asm.csv > all_samples.modC.asm.unsorted.csv
        sort -k1,1Vf -k2,2n -o all_samples.modC.asm.csv all_samples.modC.asm.unsorted.csv
        if [ ${mode} == "6bp" ]; then
            cat *mC.asm.csv >> all_samples.mC.asm.unsorted.csv
            sort -k1,1Vf -k2,2n -o all_samples.mC.asm.csv all_samples.mC.asm.unsorted.csv
            cat *hmC.asm.csv >> all_samples.hmC.asm.unsorted.csv
            sort -k1,1Vf -k2,2n -o all_samples.hmC.asm.csv all_samples.hmC.asm.unsorted.csv
            cat *hmC.asm.csv >> all_samples.all_mod.asm.unsorted.csv
            sort -k1,1Vf -k2,2n -o all_samples.all_mod.asm.csv all_samples.all_mod.asm.unsorted.csv
        fi

        """
}
