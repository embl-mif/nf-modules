process ZARRSMITH_PYRAMID {
    tag "${meta.id}"
    label 'process_low'
    // `zarrsmith pyramid` (ZarrSmith 0.7.1): the image params.zarrsmith_container (conf/modules.config)
    // when a container engine is enabled (Apptainer on the EMBL cluster), otherwise the conda
    // environment in environment.yml. Conda is left out under a container engine: Nextflow would
    // otherwise build and activate the environment as well, since conda stays enabled for the
    // conda-only modules (ZARRSMITH_CONVERSION).
    container (params.zarrsmith_conda ? null : params.zarrsmith_container)
    conda     ((workflow.containerEngine && !params.zarrsmith_conda) ? null : "${moduleDir}/environment.yml")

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
    # for ZarrSmith: where this ran (added to its provenance step) and the task's memory limit
    ${Utils.zarrsmithEnv(task, workflow, nextflow, moduleDir)}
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

    stub:
    """
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: "stub"
    END_VERSIONS
    """
}
