process MEDIAL_SHEET_SHAPE {
    tag "${meta.id}"
    // The foreground voxel positions are held in memory (float64, several copies): use a coarser
    // level (medial_resolution_level) for a large mask.
    label 'process_medium'
    // numpy + scipy + ZarrSmith (core): the conda environment in environment.yml (ZarrSmith pinned to the timelapse_fuse
    // commit 09d8f4e, for testing), also when Apptainer is enabled, as ZARRSMITH_CONVERSION.
    conda "${moduleDir}/environment.yml"

    input:
    // mask_zarr: a tissue mask label image (non-zero = tissue), e.g. from TAPENADE_MASK.
    tuple val(meta), path(mask_zarr)

    output:
    tuple val(meta), path(output_csv_link), emit: csv
    path "versions.yml"                   , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    output_csv = meta.csv_output ?: "${meta.id}_medial_sheet.csv"
    // A `path` output must live in the work dir: an absolute output is exposed there as a
    // symlink named after it (see Utils.shellLinkOutput), a relative one is the output itself.
    output_csv_link = new File(output_csv.toString()).name

    def args = task.ext.args ?: ''

    def isPresent = { value ->
        value != null &&
        value.toString().trim() &&
        !['-1', 'none', 'null', 'nan'].contains(value.toString().trim().toLowerCase())
    }
    def shellQuote = { value ->
        "'${value.toString().replace("'", "'\"'\"'")}'"
    }

    def commandParts = [
        'medial_sheet_shape.py',
        '--mask', shellQuote(mask_zarr),
        '--id', shellQuote(meta.id),
        '--output', shellQuote(output_csv)
    ]
    [
        medial_resolution_level       : '--level',
        medial_smooth                 : '--smooth',
        medial_smooth_sigma           : '--smooth_sigma',
        medial_smooth_threshold       : '--smooth_threshold',
        medial_half_thickness         : '--medial_half_thickness',
        medial_grid_resolution        : '--grid_resolution',
        medial_pc3_line_step          : '--pc3_line_step',
        medial_footprint_closing_size : '--footprint_closing_size',
        medial_fill_footprint_holes   : '--fill_footprint_holes'
    ].each { key, option ->
        if (isPresent(meta[key])) {
            commandParts.addAll([option, shellQuote(meta[key].toString().trim())])
        }
    }

    def command = commandParts.join(' ')

    """
    ${command} ${args}

    ${Utils.shellLinkOutput(output_csv)}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))' 2>/dev/null || echo "unknown")
    END_VERSIONS
    """

    stub:
    output_csv = meta.csv_output ?: "${meta.id}_medial_sheet.csv"
    output_csv_link = new File(output_csv.toString()).name
    """
    touch "${output_csv_link}"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: "stub"
    END_VERSIONS
    """
}
