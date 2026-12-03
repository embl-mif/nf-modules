process ZARRSMITH_FUSE_LABELS {
    tag "${meta.id}${meta.fuse_step ? " (${meta.fuse_step}${meta.timepoints ? ' t' + meta.timepoints.first() + '-' + meta.timepoints.last() : ''}${meta.write_regions ? ' ' + meta.write_regions : ''})" : ''}"
    label 'process_medium'
    // `zarrsmith fuse-labels` (ZarrSmith after 0.7.0: time-lapses, --allocate_only, --write_regions, remote
    // inputs): the image params.zarrsmith_container (conf/modules.config) when a container engine is
    // enabled (Apptainer on the EMBL cluster), otherwise the conda environment in environment.yml. Conda
    // is left out under a container engine: Nextflow would otherwise build and activate the environment
    // as well, since conda stays enabled for the conda-only modules (ZARRSMITH_CONVERSION).
    container params.zarrsmith_container
    conda     (workflow.containerEngine ? null : "${moduleDir}/environment.yml")

    input:
    // tile_rows: [tile_index, store name, t_min] of every staged tile store (t_min null without a t axis)
    // global_mappings: LABEL_SOLVER's mappings, one per timepoint of a time-lapse
    // (<id>_t<T>_global_label_mapping.json), or NO_* sentinels when there are none (allocate)
    tuple val(meta), path(tile_labels, stageAs: 'tiles/*'), val(tile_rows), path(global_mappings, stageAs: 'mappings/*'), path(local_image), val(image_uri)

    output:
    tuple val(meta), path(output_zarr_link), emit: zarr
    path "versions.yml"                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // meta.fuse_step: null fuses in one job; for parallel jobs, 'allocate' (the output, empty, once),
    // then 'write' (level 0 of meta.timepoints, share meta.write_regions of the regions, in many jobs),
    // then ZARRSMITH_FUSE_LABELS_PYRAMID. Every step gets the same tiles and options.
    def step = meta.fuse_step
    if (!(step in [null, 'allocate', 'write'])) {
        error "ZARRSMITH_FUSE_LABELS (${meta.id}): unknown meta.fuse_step '${step}'."
    }
    output_zarr = meta.zarr_output ?: "${meta.id}_merged_labels.ome.zarr"
    // A `path` output must live in the work dir: an absolute output is exposed there as a
    // symlink named after it (see Utils.shellLinkOutput), a relative one is the output itself.
    output_zarr_link = new File(output_zarr.toString()).name
    if (step && !new File(output_zarr.toString()).isAbsolute()) {
        error "ZARRSMITH_FUSE_LABELS (${meta.id}): parallel jobs write one output, so meta.zarr_output must be an absolute path on a filesystem every job sees (got '${output_zarr}')."
    }
    if (meta.label_offset_step == null) {
        error "ZARRSMITH_FUSE_LABELS (${meta.id}): meta.label_offset_step is required."
    }
    def args = task.ext.args ?: ''
    def shellQuote = { value -> Utils.shellQuote(value) }
    // local_image is a NO_*-named sentinel when the image is given by URI (see ZARRSMITH_ALLOCATE)
    def source = image_uri ?: (!local_image.name.startsWith('NO_') ? local_image : null)

    // The tiles CSV: every staged store with its tile_index (and, for a time-lapse, the timepoint of
    // its first t index: the stores of one tile_index are that tile at different timepoints).
    def timelapse = meta.timelapse as boolean
    def header = timelapse ? 'tile_index,segmented_tile_path,t_min' : 'tile_index,segmented_tile_path'
    def csvLines = [header] + tile_rows.collect { row ->
        timelapse ? "${row[0]},tiles/${row[1]},${row[2]}" : "${row[0]},tiles/${row[1]}"
    }

    // -lm: one mapping for an image without t; one per timepoint (T=JSON) for a time-lapse, read from
    // the names LABEL_SOLVER gave them. A write job gets those of its timepoints only.
    def mappings = (global_mappings instanceof List ? global_mappings : [global_mappings])
        .findAll { !it.name.startsWith('NO_') }
    def mappingArgs = []
    if (timelapse) {
        mappingArgs = mappings.collect { f ->
            def m = (f.name =~ /_t(\d+)_global_label_mapping\.json$/)
            if (!m.find()) { error "ZARRSMITH_FUSE_LABELS (${meta.id}): no timepoint in the mapping name ${f.name}." }
            shellQuote("${m.group(1)}=${f}")
        }
    } else if (mappings.size() == 1) {
        mappingArgs = [shellQuote(mappings[0])]
    } else if (mappings.size() > 1) {
        error "ZARRSMITH_FUSE_LABELS (${meta.id}): ${mappings.size()} mappings for an image without timepoints."
    }
    if (step != 'allocate' && !mappingArgs) {
        error "ZARRSMITH_FUSE_LABELS (${meta.id}): no label mapping to fuse with."
    }

    // -i: a folder of OME-Zarr stores, each placed by its own NGFF translation.
    // --tiles_csv/--label_offset_step: every tile's ids get tile_index * step added (the numbering
    // LOCAL_LABEL_MATCHER gave the graph nodes), after checking that the staged stores and the CSV
    // list the same tiles; the offsets used are written next to the output (<name>.label_offsets.csv).
    // -lm: LABEL_SOLVER's mapping merges the objects split between tiles. Labels are never blended.
    // -idf/-sl: the pyramid follows the source image from the segmented level on, so level k of the
    // labels matches level resolution_level + k of the image; -nl/-df override it.
    def fuseParts = [
        'zarrsmith', 'fuse-labels',
        '-i', 'tiles',
        '-z', shellQuote(output_zarr),
        '--tiles_csv', 'tiles.csv',
        '--label_offset_step', meta.label_offset_step,
        '-dt', meta.dtype ?: 'uint32',
        '-rw', task.cpus ?: 1,
    ]
    if (mappingArgs && step != 'allocate') { fuseParts.add('-lm'); fuseParts.addAll(mappingArgs) }
    if (source)                        { fuseParts.addAll(['-idf', shellQuote(source)]) }
    if (source && meta.resolution_level != null) { fuseParts.addAll(['-sl', meta.resolution_level]) }
    if (meta.num_levels != null)       { fuseParts.addAll(['-nl', meta.num_levels]) }
    if (meta.downscale_factor != null) { fuseParts.add('-df'); fuseParts.addAll(meta.downscale_factor.toString().split(/[\s,;]+/).findAll { it }) }
    if (meta.pyramid_method != null)   { fuseParts.addAll(['-me', meta.pyramid_method]) }
    def storageOptionsArg = Utils.storageOptionsArg(params.get('storage_options'))
    if (storageOptionsArg)             { fuseParts.add(storageOptionsArg) }
    if (step == 'allocate') {
        // the output with every level, empty (an earlier output and its job records are replaced)
        fuseParts.addAll(['-ow', '--allocate_only'])
    } else if (step == 'write') {
        // level 0 of these timepoints, this share of the regions (all of them without one)
        fuseParts.add('--write_regions')
        if (meta.write_regions) { fuseParts.add(meta.write_regions) }
        if (meta.timepoints)    { fuseParts.add('-tp'); fuseParts.addAll(meta.timepoints) }
    } else {
        fuseParts.add('-ow')
    }

    // Keep this script indented with spaces only: Nextflow dedents it, and stray tabs
    // leave the END_VERSIONS heredoc terminator indented, so bash never closes it.
    """
    printf '%s\\n' ${csvLines.collect { shellQuote(it) }.join(' ')} > tiles.csv
    mkdir -p "\$(dirname ${shellQuote(output_zarr)})"
    ${fuseParts.join(' ')} ${args}

    if [ ! -e ${shellQuote(output_zarr)}/zarr.json ] && [ ! -e ${shellQuote(output_zarr)}/.zgroup ]; then
        echo "ERROR: expected zarr store not found: ${output_zarr}" >&2
        exit 1
    fi

    ${Utils.shellLinkOutput(output_zarr)}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))' 2>/dev/null || echo "unknown")
    END_VERSIONS
    """

    stub:
    output_zarr = meta.zarr_output ?: "${meta.id}_merged_labels.ome.zarr"
    output_zarr_link = new File(output_zarr.toString()).name
    """
    mkdir -p "${output_zarr}"
    ${Utils.shellLinkOutput(output_zarr)}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: "stub"
    END_VERSIONS
    """
}

process ZARRSMITH_FUSE_LABELS_PYRAMID {
    tag "${meta.id}"
    label 'process_low'
    // the same image or environment as ZARRSMITH_FUSE_LABELS
    container params.zarrsmith_container
    conda     (workflow.containerEngine ? null : "${moduleDir}/environment.yml")

    input:
    // writes: anything, emitted once every 'write' job of this output is done
    tuple val(meta), val(writes)

    output:
    tuple val(meta), path(output_zarr_link), emit: zarr
    path "versions.yml"                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // The output's own path (not a link to it): its job records sit next to it, <name>.write_regions/.
    output_zarr = meta.zarr_output
    if (!output_zarr || !new File(output_zarr.toString()).isAbsolute()) {
        error "ZARRSMITH_FUSE_LABELS_PYRAMID (${meta.id}): meta.zarr_output must be the absolute path the write jobs wrote."
    }
    output_zarr_link = new File(output_zarr.toString()).name
    def args = task.ext.args ?: ''
    // Keep this script indented with spaces only (see ZARRSMITH_FUSE_LABELS).
    """
    # the levels after level 0, as allocated, with the recorded method (nearest for labels). It refuses,
    # listing them, while a timepoint or share was not written.
    zarrsmith pyramid -z ${Utils.shellQuote(output_zarr)} -nw ${task.cpus ?: 1} ${args}

    ${Utils.shellLinkOutput(output_zarr)}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))' 2>/dev/null || echo "unknown")
    END_VERSIONS
    """

    stub:
    output_zarr = meta.zarr_output
    output_zarr_link = new File(output_zarr.toString()).name
    """
    mkdir -p "${output_zarr}"
    ${Utils.shellLinkOutput(output_zarr)}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: "stub"
    END_VERSIONS
    """
}
