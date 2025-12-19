def generateUnzippedPathAndCmd(path) {
    def is_gzipped = path.toString().endsWith('.gz')
    def unzipped_path = is_gzipped ? path.baseName : path.toString()
    def gunzip_cmd = is_gzipped ? "gunzip -f ${path}" : ""
    return [unzipped_path, gunzip_cmd]
}



process SOMATIC_VARIANT_METRICS {

    cpus 16
    memory '16GB'

    publishDir path: "$params.publish_path/diagnostics/somatic_variant_metrics/",
               pattern: '*somatic*csv',
               mode: 'copy'
    publishDir path: "$params.publish_path/diagnostics/somatic_variant_metrics/snv_pileup/",
               pattern: '*snv_pileup*csv',
               mode: 'copy'

    container "$params.registry/variant_calling_metrics:$params.image_versions.variant_calling_metrics"
    
    tag "$sample_id"

    input:
      tuple val(sample_id), path(bam), path(bam_index), path(sample_vcf), path(vcf_index)
      path(truth_set_vcf)
      path(bait_bed)
      path(ref_fasta)
      path(ref_fasta_index)
    
    output:
      path("*.csv")
      path("*_depth.txt")

    script:
    
    // Define unzipped paths as Groovy variables
    def (sample_vcf_unzipped, somatic_gunzip_cmd) = generateUnzippedPathAndCmd(sample_vcf)
    def (truth_set_vcf_unzipped, truth_set_gunzip_cmd) = generateUnzippedPathAndCmd(truth_set_vcf)
    def (ref_fasta_unzipped, ref_fasta_gunzip_cmd) = generateUnzippedPathAndCmd(ref_fasta)
    
    def truth_set_bed = truth_set_vcf_unzipped.replace('.vcf', '.bed')
    def truth_set_depth = "${sample_id}-${truth_set_vcf_unzipped.replace('.vcf', '_depth.txt')}"

    // refresh bam and fasta index timestamp in cloud
    refresh_index = ""
    if (task.executor in params.cloud_executors) {
      refresh_index = "touch ${bam_index} ${vcf_index} ${ref_fasta_index}"
    }
    

    """
    ${refresh_index}
    ${somatic_gunzip_cmd}
    ${truth_set_gunzip_cmd}
    ${ref_fasta_gunzip_cmd}


    # Convert truth set VCF to BED format using awk
    bcftools query -f '%CHROM\t%POS0\t%POS\n'  ${truth_set_vcf_unzipped} > ${truth_set_bed}
    
    # Extract Mutect2 command from VCF header
    GATK_LINE=\$(grep "##GATKCommandLine" ${sample_vcf_unzipped} | head -n 1 )
    # Extract min mapq used in HaplotypeCaller command
    MINMQ=\$(echo "\$GATK_LINE" | awk '{
        for (i=1; i<=NF; i++) {
            if (\$i == "--minimum-mapping-quality") {
            print \$(i+1)
            exit
            }
        }
    }')
    # Extract min base quality used in HaplotypeCaller command
    MINBQ=\$(echo "\$GATK_LINE" | awk '{
        for (i=1; i<=NF; i++) {
            if (\$i == "--min-base-quality-score") {
            print \$(i+1)
            exit
            }
        }
    }')
    if [ -z "\$MINMQ" ]; then
        MINMQ=0
    fi
    if [ -z "\$MINBQ" ]; then
        MINBQ=0
    fi

    # Calculate deduplicated coverage at truth set variants using samtools
    echo "Calculating depth at truth set variants with min mapq \$MINMQ and min base quality \$MINBQ"
    samtools depth \
        -b ${truth_set_bed} \
        --excl-flags DUP \
        --min-MQ "\$MINMQ" \
        --min-BQ "\$MINBQ" \
        ${bam} > ${truth_set_depth}

    # Run LOD statistics calculation with unzipped VCF paths

    analyse-variants somatic \
        --sample-vcf ${sample_vcf_unzipped} \
        --targeted-depth ${truth_set_depth} \
        --bait-bed ${bait_bed} \
        --truth-set-vcf ${truth_set_vcf_unzipped}

    analyse-variants snv-pileup \
        --bam ${bam} \
        --truth-set-vcf ${truth_set_vcf_unzipped} \
        --bait-bed ${bait_bed} \
        --ref-fasta ${ref_fasta_unzipped} \
        --max-non-snv-pos ${params.somatic_variant_metrics_non_snv_pos} \
        --exclude-dups

    ls -lh
    """
}
