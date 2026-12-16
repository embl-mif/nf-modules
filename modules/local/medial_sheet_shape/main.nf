process MEDIAL_SHEET_SHAPE {
    tag "${meta.id}"
    // The foreground voxel positions are held in memory (float64, several copies): use a coarser
    // level (medial_resolution_level) for a large mask.
    label 'process_medium'
    // numpy + scipy + ZarrSmith 0.7.1 (core): the image params.zarrsmith_container
    // (conf/modules.config) when a container engine is enabled (Apptainer on the EMBL cluster),
    // otherwise the conda environment in environment.yml, the same file as the other ZarrSmith
    // modules. Conda is left out under a container engine (see RESAMPLE).
    container (params.zarrsmith_conda ? null : params.zarrsmith_container)
    conda     ((workflow.containerEngine && !params.zarrsmith_conda) ? null : "${moduleDir}/environment.yml")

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

    def commandParts = [
        'medial_sheet_shape.py',
        '--mask', Utils.shellQuote(mask_zarr),
        '--id', Utils.shellQuote(meta.id),
        '--output', Utils.shellQuote(output_csv)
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
            commandParts.addAll([option, Utils.shellQuote(meta[key].toString().trim())])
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
    // the columns every row of the real CSV has, so steps that read it (gastruloid_sc's merge) work
    """
    mkdir -p "\$(dirname ${Utils.shellQuote(output_csv)})"
    printf 'dataset_id,status,level,voxel_size_zyx,unit\\n%s,success,0,1;1;1,micrometer\\n' ${Utils.shellQuote(meta.id)} > ${Utils.shellQuote(output_csv)}
    ${Utils.shellLinkOutput(output_csv)}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: "stub"
    END_VERSIONS
    """
}
