process ILASTIK_ZARR {
    tag {
    def parts = [meta.id]
    if (meta.t_min != null) parts << "t${meta.t_min}"
    if (meta.y_min != null) parts << "y${meta.y_min}"
    if (meta.x_min != null) parts << "x${meta.x_min}"
    parts.join("_")
    }

    label 'process_medium'

    // ilastik 1.4.2 and, in a separate Python 3.12 environment, ZarrSmith 0.7.1 (containers/ilastik_zarrsmith):
    // ZarrSmith reads the tiles and writes the probabilities, ilastik classifies them (ilastik_bridge.py,
    // run by ilastik's own Python).
    container params.ilastik_zarrsmith_container

    input:
    tuple val(meta), path(local_input_zarr), val(input_zarr_uri), path(master_output_zarr)
    path  project

    output:
    tuple val(meta), path(master_output_zarr), emit: zarr
    path "versions.yml"                      , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def input_zarr = input_zarr_uri ?: local_input_zarr

    def hasLocalInput = !local_input_zarr.name.startsWith('NO_')
    if (!input_zarr_uri && !hasLocalInput) {
        error "ILASTIK_ZARR (${meta.id}): input_zarr (the original OME-Zarr image) is required."
    }

    def args = task.ext.args ?: ''
    def opt = { flag, value -> value != null && value.toString().trim() ? "${flag} ${value}" : "" }
    // the tile (bounds, with any overlap), the part of it this task writes (its core: up to the next
    // tile's start), the timepoints, and the margin read around the tile (default: from the project)
    def tileArgs = ['t_min', 't_max', 'z_min', 'z_max', 'y_min', 'y_max', 'x_min', 'x_max',
                    'z_core_max', 'y_core_max', 'x_core_max', 'halo', 'c_index']
        .collect { key -> opt("--${key.replace('_', '-')}", meta[key]) }
        .findAll { it }
        .join(' ')
    def levelArg = opt('--level', meta.resolution_level)

    """
    LAZYFLOW_THREADS=${task.cpus} LAZYFLOW_TOTAL_RAM_MB=${task.memory.toMega()} \
    python ${moduleDir}/resources/usr/bin/ilastik_zarr.py \
        --input-zarr "${input_zarr}" \
        --output-zarr "${master_output_zarr}" \
        --project "${project}" \
        --ilastik-python /opt/ilastik-1.4.2-Linux/bin/python3 \
        ${levelArg} \
        ${tileArgs} \
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ilastik: 1.4.2
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))')
    END_VERSIONS
    """

    stub:
    """
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ilastik: 1.4.2
    END_VERSIONS
    """
}
