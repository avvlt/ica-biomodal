process BIOMODAL_COLLAPSE {

    cpus 32
    memory '32GB'

    publishDir enabled: params.debug || params.verbose || params.publish_by_default.biomodal_collapse,
               path: "$params.publish_path/diagnostics/resolved_fastqs/biomodal_collapse/",
               pattern: "*BiomodalCollapse.fq.gz",
               mode: 'copy'

    container "$params.registry/biomodal_collapse:$params.image_versions.biomodal_collapse"

    tag "$sample_id, $lane"

    input:
        tuple val(sample_id), val(lane), path(reads), path(ref_resolved_reads)

    output:
        tuple val(sample_id), val(lane), path("*BiomodalCollapse.fq.gz"), emit: resolved_reads
        tuple val(sample_id), val(lane), path("*BiomodalCollapse_debug.tsv.gz"), emit: debug_stats, optional: true

    script:
        def r1 = reads[0]
        def r2 = reads[1]

        // if ref_resolved_reads is a path that exists, use it
        if (ref_resolved_reads) {
            additional_args = " -ref_resolved_fastq ${ref_resolved_reads}"
            additional_args += " -out_debug_tsv ${sample_id}_${lane}_BiomodalCollapse_debug.tsv"
        } else {
            additional_args = ""
        }
        
        out_fastq = "${sample_id}_${lane}.BiomodalCollapse.fq"

        """
        # Count the number of C and G nucleotides in the first 10,000 reads of R1
        r1_c_content=\$(zcat $r1 | head -40000 | awk 'NR%4==2' | tr '\n' ' ' | awk -F 'C' '{print NF-1}')
        r1_g_content=\$(zcat $r1 | head -40000 | awk 'NR%4==2' | tr '\n' ' ' | awk -F 'G' '{print NF-1}')

        # If R1 is not C-depleted, invoke R1/R2 switch
        if [ \$r1_c_content -gt \$r1_g_content ] && [ ${params.prelude.override_sequencer} != "ultima" ] ;
        then
            echo "Invoking R1/R2 switch"
            mv $r1 orig_read1.fastq.gz
            mv $r2  $r1
            mv orig_read1.fastq.gz $r2;
        else
            echo "Not invoking R1/R2 switch" ;
        fi

        # Set JAVA_OPTS dynamically based on the allocated memory
        export JAVA_OPTS="-Xms512m -Xmx${task.memory.toMega()}m"

        # Execute the BiomodalCollapse tool
        java -cp /app/fastq-tools-v1.0.0-beta.1.jar com.hartwig.hmftools.fastqtools.biomodalcollapse.BiomodalCollapse \
            -threads ${task.cpus} \
            -fastq1 ${r1} \
            -fastq2 ${r2} \
            -out_fastq ${out_fastq} \
            ${additional_args} \
            -log_debug

        # Compress the output FASTQ file
        gzip ${out_fastq}

        for debug_tsv in \$(ls *BiomodalCollapse_debug.tsv 2>/dev/null); do
            gzip \${debug_tsv}
        done

        """
}
