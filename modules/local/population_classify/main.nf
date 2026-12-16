process POPULATION_CLASSIFY {
    tag "${meta.id}"
    label 'process_low'
    // pandas + scikit-image + ZarrSmith 0.7.1 (core): the image params.zarrsmith_container
    // (conf/modules.config) when a container engine is enabled (Apptainer on the EMBL cluster),
    // otherwise the conda environment in environment.yml, the same file as the other ZarrSmith
    // modules. Conda is left out under a container engine (see RESAMPLE).
    container (params.zarrsmith_conda ? null : params.zarrsmith_container)
    conda     ((workflow.containerEngine && !params.zarrsmith_conda) ? null : "${moduleDir}/environment.yml")

    input:
    // features_csv: per-cell features (FEATURE_EXTRACTION, usually through FILTER).
    // labels_zarr: the labels they were measured on (the filtered labels), or assets/NO_LABELS_ZARR
    // for no population label images and no volume in um^3.
    tuple val(meta), path(features_csv), path(labels_zarr, stageAs: 'labels/*')

    output:
    tuple val(meta), path(cells_link), path(summary_link), path(settings_link), emit: csv
    tuple val(meta), path("${meta.id}_population_*.ome.zarr")                , emit: populations, optional: true
    path "versions.yml"                                                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    cells_csv     = meta.cells_output    ?: "${meta.id}_populations.csv"
    summary_csv   = meta.summary_output  ?: "${meta.id}_populations_summary.csv"
    settings_json = meta.settings_output ?: "${meta.id}_populations_settings.json"
    // A `path` output must live in the work dir: an absolute output is exposed there as a
    // symlink named after it (see Utils.shellLinkOutput), a relative one is the output itself.
    cells_link    = new File(cells_csv.toString()).name
    summary_link  = new File(summary_csv.toString()).name
    settings_link = new File(settings_json.toString()).name
    def populations_dir = meta.populations_dir ?: '.'

    def args = task.ext.args ?: ''

    def isPresent = { value ->
        value != null &&
        value.toString().trim() &&
        !['-1', 'none', 'null', 'nan'].contains(value.toString().trim().toLowerCase())
    }

    if (!isPresent(meta.classify_channels)) {
        error "POPULATION_CLASSIFY (${meta.id}): meta.classify_channels is required (e.g. 'C1;C2')."
    }
    def withLabels = !Utils.isPlaceholder(labels_zarr)

    def commandParts = [
        'population_classify.py',
        '--features', Utils.shellQuote(features_csv),
        '--id', Utils.shellQuote(meta.id),
        '--channels', Utils.shellQuote(meta.classify_channels.toString().trim()),
        '--cells_output', Utils.shellQuote(cells_csv),
        '--summary_output', Utils.shellQuote(summary_csv),
        '--settings_output', Utils.shellQuote(settings_json)
    ]
    if (withLabels) {
        commandParts.addAll(['--labels', Utils.shellQuote(labels_zarr), '--populations_dir', Utils.shellQuote(populations_dir)])
    }
    [
        classify_methods        : '--methods',
        classify_classes        : '--classes',
        classify_percentile_high: '--percentile_high',
        classify_labels_level   : '--labels_level'
    ].each { key, option ->
        if (isPresent(meta[key])) {
            commandParts.addAll([option, Utils.shellQuote(meta[key].toString().trim())])
        }
    }

    def command = commandParts.join(' ')
    // Population label images written elsewhere are linked into the work dir, named after them.
    def linkPopulations = (withLabels && new File(populations_dir.toString()).isAbsolute()) ? """
    for store in ${Utils.shellQuote(populations_dir)}/${Utils.shellQuote(meta.id)}_population_*.ome.zarr; do
        [ -e "\$store" ] && ln -sfn "\$store" "\$(basename "\$store")"
    done
    """ : ''

    """
    ${command} ${args}

    ${Utils.shellLinkOutput(cells_csv)}
    ${Utils.shellLinkOutput(summary_csv)}
    ${Utils.shellLinkOutput(settings_json)}
    ${linkPopulations}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))' 2>/dev/null || echo "unknown")
        scikit-image: \$(python -c 'from importlib.metadata import version; print(version("scikit-image"))' 2>/dev/null || echo "unknown")
    END_VERSIONS
    """

    stub:
    cells_csv     = meta.cells_output    ?: "${meta.id}_populations.csv"
    summary_csv   = meta.summary_output  ?: "${meta.id}_populations_summary.csv"
    settings_json = meta.settings_output ?: "${meta.id}_populations_settings.json"
    cells_link    = new File(cells_csv.toString()).name
    summary_link  = new File(summary_csv.toString()).name
    settings_link = new File(settings_json.toString()).name
    // a header and one row per table, so steps that read them (gastruloid_sc's merge) work
    """
    for f in ${Utils.shellQuote(cells_csv)} ${Utils.shellQuote(summary_csv)} ${Utils.shellQuote(settings_json)}; do
        mkdir -p "\$(dirname "\$f")"
    done
    printf 'dataset_id,label,population\\n%s,1,0\\n' ${Utils.shellQuote(meta.id)} > ${Utils.shellQuote(cells_csv)}
    printf 'dataset_id,population,n_cells\\n%s,0,1\\n' ${Utils.shellQuote(meta.id)} > ${Utils.shellQuote(summary_csv)}
    echo '{}' > ${Utils.shellQuote(settings_json)}
    ${Utils.shellLinkOutput(cells_csv)}
    ${Utils.shellLinkOutput(summary_csv)}
    ${Utils.shellLinkOutput(settings_json)}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: "stub"
    END_VERSIONS
    """
}
