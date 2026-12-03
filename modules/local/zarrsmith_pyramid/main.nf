process ZARRSMITH_PYRAMID {
    tag "${meta.id}"
    label 'process_low'
    // `zarrsmith pyramid` (ZarrSmith): the conda environment in environment.yml (ZarrSmith pinned to the timelapse_fuse
    // commit 09d8f4e, for testing), also when Apptainer is enabled, as ZARRSMITH_CONVERSION.
    conda "${moduleDir}/environment.yml"

    input:
    // method: mean (images, probabilities), nearest or mode (labels); empty: mean for images,
    // nearest for labels
    tuple val(meta), path(output_zarr), val(method)

    output:
    tuple val(meta), path(output_zarr), emit: zarr
    path "versions.yml"               , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def methodArg = method ? "-me ${method}" : ''
    def args = task.ext.args ?: ''
    // Keep this script indented with spaces only (see ZARRSMITH_ALLOCATE).
    """
    # every level after level 0 rebuilt from level 0, in place, with the levels the store was laid
    # out with (e.g. by ZARRSMITH_ALLOCATE from the source image)
    zarrsmith pyramid \\
        -z "${output_zarr}" \\
        ${methodArg} \\
        -nw ${task.cpus ?: 1} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))' 2>/dev/null || echo "unknown")
    END_VERSIONS
    """
}
