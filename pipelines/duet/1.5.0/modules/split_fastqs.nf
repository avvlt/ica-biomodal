/*
* Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
*/

process SPLIT_LANES {

    cpus 1
    memory '1GB'

    publishDir enabled: params.debug || params.publish_by_default.split_lanes,
               path: "$params.publish_path/diagnostics/split_fastq/",
               pattern: "*.gz",
               mode: 'copy'

    container "$params.registry/bedgraph:$params.image_versions.bedgraph"
    
    tag "$sample_id"

    input:
      tuple val(sample_pattern), val(sample_id), val(lane), path(read_pairs)

    output:
      tuple val("${sample_pattern}_L001"), val(sample_id), val("L001"), path("*L001*{R1,R2}*fastq.gz")
      tuple val("${sample_pattern}_L002"), val(sample_id), val("L002"), path("*L002*{R1,R2}*fastq.gz") optional true
      tuple val("${sample_pattern}_L003"), val(sample_id), val("L003"), path("*L003*{R1,R2}*fastq.gz") optional true
      tuple val("${sample_pattern}_L004"), val(sample_id), val("L004"), path("*L004*{R1,R2}*fastq.gz") optional true

    script:
     """
        for RX in R1 R2
        do
            for file in "\$(ls ${sample_id}*\$RX*.fastq.gz)"
            do
                zcat \$file | awk -v RX=\$RX -v sample_id=$sample_id 'BEGIN {FS = ":"} \
                {lane=\$4 ; print > sample_id"_SX_L00"lane"_"RX"_001.fastq" ; \
                for (i = 1; i <= 3; i++) {getline ; print > sample_id"_SX_L00"lane"_"RX"_001.fastq"}}'
            done
        done

        find . -type f -name "*fastq" -exec gzip {} \\;
     """
}

// TODO: This will not work if the input has more than 1 lane
process SPLIT_FASTQS_PAIRED {

    cpus 8
    memory '16GB'
    disk '1000GB'

    publishDir enabled: params.debug || params.publish_by_default.split_fastqs,
               path: "$params.publish_path/diagnostics/split_fastq/",
               pattern: "*.gz",
               mode: 'copy'

    container "$params.registry/seqkit:$params.image_versions.seqkit"
    
    tag "$sample_id"

    input:
      tuple val(sample_pattern), val(sample_id), val(lane), path(read_pairs)

    output:
      tuple path("split/*R1*fastq.gz"), path("split/*R2*fastq.gz")

    script:
    """
      sample_pattern=${sample_pattern}
      new_name=\${sample_pattern%%_L00*}

      seqkit split2 -1 ${sample_id}*R1* -2 ${sample_id}*R2* -O split -s ${params.split_reads_pre_resolution} -e .gz

      cd split

      for f in *R1*.part_*.f*; do
          num=\$(echo "\$f" | grep -oP '(?<=part_)\\d+(?=\\.f)')
          new="\${new_name}_L\${num}_R1_001.fastq.gz"
          mv "\$f" "\$new"
      done

      for f in *R2*.part_*.f*; do
          num=\$(echo "\$f" | grep -oP '(?<=part_)\\d+(?=\\.f)')
          new="\${new_name}_L\${num}_R2_001.fastq.gz"
          mv "\$f" "\$new"
      done

    """
}

process SPLIT_FASTQS_SINGLE {

    cpus 8
    memory '16GB'
    disk '1000GB'

    publishDir enabled: params.debug || params.publish_by_default.split_fastqs,
               path: "$params.publish_path/diagnostics/split_fastq/",
               pattern: "*.gz",
               mode: 'copy'

    container "$params.registry/seqkit:$params.image_versions.seqkit"
    
    tag "$sample_id"

    input:
      tuple val(sample_pattern), val(sample_id), val(lane), path(read_pairs)

    output:
      path("split/*R1*fastq.gz")

    script:
    """
      sample_pattern=${sample_pattern}
      new_name=\${sample_pattern%%_L00*}

      seqkit split2 -1 ${sample_id}*R1* -O split -s ${params.split_reads_pre_resolution} -e .gz

      cd split

      for f in *R1*.part_*.f*; do
          num=\$(echo "\$f" | grep -oP '(?<=part_)\\d+(?=\\.f)')
          new="\${new_name}_L\${num}_R1_001.fastq.gz"
          mv "\$f" "\$new"
      done

    """
}

