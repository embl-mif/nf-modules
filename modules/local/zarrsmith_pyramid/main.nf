process ZARRSMITH_PYRAMID {
    tag "${meta.id}"
    label 'process_low'
    // `zarrsmith pyramid` (ZarrSmith): the conda environment in environment.yml (ZarrSmith pinned to the timelapse_fuse
    // commit 23c15c8, for testing), also when Apptainer is enabled, as ZARRSMITH_CONVERSION.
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
    // The output's own path when meta.zarr_output is absolute (every job wrote there), else the staged
    // one. ZarrSmith keeps its records of parallel write jobs next to the output (<name>.write_regions/,
    // from zarrsmith fuse-labels --write_regions): it checks them, and refuses while one is missing, only
    // when given that path, not a link to it.
    def target = (meta.zarr_output && new File(meta.zarr_output.toString()).isAbsolute()) ? meta.zarr_output : output_zarr
    def args = task.ext.args ?: ''
    // Keep this script indented with spaces only (see ZARRSMITH_ALLOCATE).
    """
    # where this ran, added to the provenance step ZarrSmith writes into the image
    ${Utils.provenanceExport(task, workflow, nextflow, moduleDir)}
    # every level after level 0 rebuilt from level 0, in place, with the levels the store was laid
    # out with (e.g. by ZARRSMITH_ALLOCATE from the source image)
    zarrsmith pyramid \\
        -z ${Utils.shellQuote(target)} \\
        ${methodArg} \\
        -nw ${task.cpus ?: 1} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))' 2>/dev/null || echo "unknown")
    END_VERSIONS
    """
}
