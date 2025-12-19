/*
* Copyright (C) 2023-2025 Cambridge Epigenetix. All rights reserved.
*/

process JOIN_ZARR_STORES {

    cpus {context == "CG" ? 8 : 16}
    memory {context == "CG" ? "16GB" : "32GB"}

    
    // Genome Concat Zarr Store
    publishDir enabled: params.debug || params.verbose || params.publish_by_default.join_zarr.genome,
               path:   "$params.publish_path/sample_outputs/zarr_store/$context/",
               pattern: '*{genome,targeted}*zarrz',
               mode: 'copy'

    // save README.md for genome-only
    publishDir enabled: params.debug || params.verbose || params.publish_by_default.join_zarr.genome,
               path:   "$params.publish_path/sample_outputs/zarr_store/$context/",
               pattern: '*{genome,targeted}*md',
               mode: 'copy'

    // Long Control Concat Zarr Store
    publishDir enabled: params.debug || params.verbose || params.publish_by_default.join_zarr.long_ctrls,
               path:"$params.publish_path/controls/zarr_store/",
               pattern: '*ss-ctrls-long*zarrz',
               mode: 'copy'
    
    // Short Control Concat Zarr Store
    publishDir enabled: params.debug || params.verbose || params.publish_by_default.join_zarr.short_ctrls,
               path: "$params.publish_path/controls/zarr_store/",
               pattern: '*ss-ctrls-short*zarrz',
               mode: 'copy'
               

    container "$params.registry/modality:$params.image_versions.modality"

    tag "${params.run_name}-${mode}-${context}"

    input:
	    tuple val(context), val(mode), path(sample_stores)

    output:
	    path("${params.run_name}*.zarrz"), emit: store
	    path('*.md5'), emit: md5
        path('*.md'), emit: readme

    when:
        params.debug || params.verbose || params.run_by_default.join_zarr_stores[mode]


    script:

        // from 'CEG1234-AB01-001.genome.GRCh38.dedup_CG_zarr_store.zarrz'
        // extract 'genome.GRCh38.dedup_CG', as mode_str
        mode_str = sample_stores[0].toString().replace("_zarr_store", "").replace(".zarrz", "")
        // Strip text before the first dot, including the dot itself
        mode_str = mode_str.replaceFirst(/^[^.]+\./, '')

        // append run name to prefix, e.g. Run1234.genome.GRCh38.dedup_CG
        prefix = "${params.run_name}.${mode_str}"

        output_store = "${prefix}.zarrz"

        """
        modality join --zarr-path ${sample_stores} --output-path ${output_store}

        7z -so x ${output_store} | md5sum > ${output_store}.md5

        echo \\
        "${prefix}.zarrz is a concatenated zarr store object which aggregates data from:
        ${sample_stores}.
        Each sample store is a zarr store object that contains quantification data. This is an efficient data
        structure that allows for out-of-memory processing. You can work with this file using dask and xarray,
        or using our companion software, which provides an optimised toolkit of functions to perform exploratory
        and downstream analysis." > ${prefix}_README.md
        """
}
