process BAM_TO_CRAM {

    cpus 6
    memory '6GB'

    
    publishDir path:    "$params.publish_path/sample_outputs/crams/",
               pattern: '*.cra*',
               mode:    params.run_internal_analysis ? 'copy' : 'move' // if move, cannot resume
    publishDir enabled: !params.run_internal_analysis,
               path:    "$params.publish_path/sample_outputs/crams/",
               pattern: '*.fa*',
               mode:    'copy' // copy files to the publish directory


    container "$params.registry/samtools:$params.image_versions.samtools"

    tag "$sample_id"

    input:
      tuple val(sample_id), path(bam), path(bai)
      path(ref_fasta)
      path(ref_fasta_index)

    output:
        path("*cram") 
        path("*crai")
        path(ref_fasta, includeInputs: !params.run_internal_analysis, optional: true)
        path(ref_fasta_index, includeInputs: !params.run_internal_analysis, optional: true)

    when:
        params.publish_crams || params.run_internal_analysis

    script:

    // replace ".bam" with ".cram" in the bam file name
    unzip_ref_fasta = ref_fasta.baseName
    cram = bam.toString().replace(".bam", ".cram")
    cpu = "-@ ${task.cpus}"

    """
    gunzip -c ${ref_fasta} > ${unzip_ref_fasta}

    samtools view ${cpu} -T ${unzip_ref_fasta} -C -o ${cram} ${bam}

    samtools index ${cpu} ${cram}

    echo "BAM file size: \$(du -h ${bam})" 
    echo "CRAM file size: \$(du -h ${cram})"

    """

}


