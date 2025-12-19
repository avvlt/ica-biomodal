include {generateUnzippedPathAndCmd} from './somatic_variant_metrics'



process GERMLINE_VARIANT_METRICS {

    cpus 8
    memory '32GB'

    publishDir path: "$params.publish_path/diagnostics/germline_variant_metrics/",
               pattern: '*csv',
               mode: 'copy'

    container "$params.registry/variant_calling_metrics:$params.image_versions.variant_calling_metrics"
    
    tag "$sample_id"

    input:
      tuple val(sample_id), path(sample_vcf), path(sample_vcf_index), val(sample_vcf_tag), path(truth_set_vcf), path(bam), path(bam_index), val(bam_tag)
    
    output:
      path("*.csv")
      path("*-depth.txt")

    script:

    def (sample_vcf_unzipped, sample_gunzip_cmd) = generateUnzippedPathAndCmd(sample_vcf)
    def (truth_set_vcf_unzipped, truth_set_gunzip_cmd) = generateUnzippedPathAndCmd(truth_set_vcf)

    def filter_truth_cmd = ""
    def norm_cmd = ""

    // If filtering by region, operate on the unzipped truth set VCF
    if (params.variant_calling_region != "") {
        def filtered_truth_set_vcf = "${truth_set_vcf_unzipped.replace(".vcf", "")}_region.vcf"
        filter_truth_cmd = "bcftools view -t ${params.variant_calling_region} ${truth_set_vcf_unzipped} -o ${filtered_truth_set_vcf}"
        truth_set_vcf_unzipped = filtered_truth_set_vcf
    } 
    
    // If normalization is required, operate on the unzipped truth set VCF
    if (sample_vcf.toString().contains("atomised")) {
        def normalized_truth_set_vcf = "${truth_set_vcf_unzipped.replace(".vcf", "")}.atomised.vcf"
        norm_cmd = "bcftools norm -a -m - -o ${normalized_truth_set_vcf} ${truth_set_vcf_unzipped}"
        truth_set_vcf_unzipped = normalized_truth_set_vcf
    }
    
    def truth_set_bed = truth_set_vcf_unzipped.replace('.vcf', '.bed')
    def truth_set_depth = "${sample_id}-${truth_set_vcf_unzipped.replace('.vcf', '')}-depth.txt"

    // Refresh BAM and FASTA index timestamp in cloud
    def refresh_index = ""
    if (task.executor in params.cloud_executors) {
        refresh_index = "touch ${bam_index} ${sample_vcf_index}"
    }
    
    """
    ${refresh_index}
    ${sample_gunzip_cmd}
    ${truth_set_gunzip_cmd}
    ${filter_truth_cmd}
    ${norm_cmd}
    


    # Convert truth set VCF to BED format using awk
    bcftools query -f '%CHROM\t%POS0\t%POS\n'  ${truth_set_vcf_unzipped} > ${truth_set_bed}

    # Extract HaplotypeCaller command from VCF header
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

    analyse-variants germline \
        --sample-vcf ${sample_vcf_unzipped} \
        --truth-set-vcf ${truth_set_vcf_unzipped} \
        --depth-txt ${truth_set_depth}

    ls -lh
    """
}
