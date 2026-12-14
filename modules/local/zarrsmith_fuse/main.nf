process ZARRSMITH_FUSE {
    tag "${meta.id}"
    label 'process_medium'
    // `zarrsmith fuse` (ZarrSmith 0.7.1 with the microscope readers), from the conda environment in
    // environment.yml only: the published ZarrSmith image holds the core, without the readers that
    // raw Luxendo, Opera and Zeiss tiles need. Same environment file as ZARRSMITH_CONVERSION.
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(input_dataset)

    output:
    tuple val(meta), path(output_zarr_link)      , emit: zarr
    tuple val(meta), path(output_transforms_link), emit: transforms
    path "versions.yml"                          , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    output_zarr = meta.zarr_output ?: "${meta.id}.ome.zarr"
    // A `path` output must live in the work dir: an absolute output is exposed there as a
    // symlink named after it (see Utils.shellLinkOutput), a relative one is the output itself.
    output_zarr_link = new File(output_zarr.toString()).name
    // zarrsmith writes the tile positions next to the output: fused.ome.zarr -> fused.transforms.json
    output_transforms = output_zarr.toString().replaceAll(/\/+$/, '').replaceFirst(/(?i)(\.ome)?\.zarr$/, '') + '.transforms.json'
    output_transforms_link = new File(output_transforms).name

    def args = task.ext.args ?: ''

    // A cell is unset when empty or -1 (as in `zarrsmith fuse --batch`), or none/null/nan, except
    // in the columns where "none" is a value (projection, blend, shards, ...).
    def noneIsValue = ['projection', 'blend', 'shards', 'shard_exclude_axes', 'compressor']
    def isPresent = { String column ->
        def value = meta[column]
        if (value == null || !value.toString().trim()) { return false }
        def text = value.toString().trim().toLowerCase()
        def unset = noneIsValue.contains(column) ? ['-1', 'null', 'nan'] : ['-1', 'none', 'null', 'nan']
        !unset.contains(text)
    }
    def shellQuote = { value -> "'${value.toString().replace("'", "'\"'\"'")}'" }
    def text = { String column -> meta[column].toString().trim() }
    def isTrue = { String column ->
        def value = text(column).toLowerCase()
        if (value in ['true', 't', 'yes', 'y', '1']) { return true }
        if (value in ['false', 'f', 'no', 'n', '0']) { return false }
        error "ZARRSMITH_FUSE (${meta.id}): ${column} must be true or false, got '${meta[column]}'."
    }
    // Numbers: separated by spaces, commas or semicolons (e.g. downsample "4 8 8").
    def numbers = { String column -> text(column).split(/[\s,;]+/).findAll { it } }
    // Names (channels, tiles, ...): separated by spaces, a name with spaces in double quotes,
    // e.g. "Alexa 488" Brightfield, as `zarrsmith fuse --batch` reads them.
    def names = { String column ->
        def found = []
        (text(column) =~ /"([^"]*)"|(\S+)/).each { match -> found << (match[1] != null ? match[1] : match[2]) }
        found
    }
    // Channel names and colours: separated by commas if there are any, else by spaces.
    def channelValues = { String column ->
        text(column).split(text(column).contains(',') ? /,\s*/ : /\s+/).findAll { it }
    }

    ['transforms_only', 'label_offsets', 'label_mapping'].each { column ->
        if (isPresent(column)) {
            error "ZARRSMITH_FUSE (${meta.id}): the ${column} column is not supported by this module" +
                (column == 'transforms_only' ? ' (it always fuses; every fusion also writes the transforms file).'
                                             : '; label tiles are fused by ZARRSMITH_FUSE_LABELS.')
        }
    }

    def fuseParts = [
        'zarrsmith', 'fuse',
        '--input_path', shellQuote(input_dataset),
        '--zarr_path', shellQuote(output_zarr),
    ]
    def addValue = { String column, String option ->
        if (isPresent(column)) { fuseParts.addAll([option, shellQuote(text(column))]) }
    }
    def addList = { String column, String option, Closure split ->
        if (isPresent(column)) {
            fuseParts.add(option)
            fuseParts.addAll(split(column).collect { shellQuote(it) })
        }
    }

    // What to read
    addValue('microscope', '--microscope')
    addValue('scene_index', '--scene_index')
    if (isPresent('flatfield') && !isTrue('flatfield')) { fuseParts.add('--no_flatfield') }
    ['channels', 'groups', 'cameras', 'fields', 'tiles', 'skip_tiles'].each { column ->
        addList(column, "--${column}", names)
    }
    addList('timepoints', '--timepoints', numbers)
    addValue('reference_timepoint', '--reference_timepoint')
    addValue('subset', '--subset')

    // Fusion ("read_downsample" and "dtype": other spellings of the downsample and out_dtype columns)
    def downsample = isPresent('downsample') ? 'downsample' : (isPresent('read_downsample') ? 'read_downsample' : null)
    if (downsample) { addList(downsample, '--downsample', numbers) }
    addValue('projection', '--projection')
    addValue('blend', '--blend')
    addValue('sigmoid_steepness', '--sigmoid_steepness')
    addValue('midline_axis', '--midline_axis')
    addValue(isPresent('out_dtype') ? 'out_dtype' : 'dtype', '--dtype')
    addValue('data_type', '--data_type')

    // Tile positions. transforms: the path of a transforms JSON, read where it is (not staged).
    addValue('transforms', '--transforms')
    if (isPresent('register_cameras') && isTrue('register_cameras')) { fuseParts.add('--register_cameras') }
    addValue('register_model', '--register_model')
    addValue('register_channel', '--register_channel')

    // Pyramid
    addValue('num_levels', '--num_levels')
    addList('downscale_factor', '--downscale_factor', numbers)
    addValue('method', '--method')

    // Storage layout. An explicit chunk size wins over max_size(MB), as in `zarrsmith fuse --batch`.
    addValue('zarr_format', '--zarr_format')
    if (isPresent('chunk_size')) {
        addList('chunk_size', '--chunk_size', numbers)
    } else {
        addValue('max_size(MB)', '--max_size')
    }
    addList('shards', '--shards', numbers)
    addValue('shard_target_mb', '--shard_target_mb')
    addList('shard_exclude_axes', '--shard_exclude_axes', numbers)
    addValue('compressor', '--compressor')
    addValue('compressor_level', '--compressor_level')
    // zarrsmith drops singleton t/c/z axes by default. Downstream modules expect the full axis
    // layout, so keep them unless drop_singleton is set (as ZARRSMITH_CONVERSION does).
    fuseParts.addAll(['--drop_singleton', isPresent('drop_singleton') && isTrue('drop_singleton') ? 'true' : 'false'])

    // Channel metadata
    addList('channel_names', '--channel_names', channelValues)
    addList('channel_colors', '--channel_colors', channelValues)

    // Performance. zarrsmith counts the cores of the whole node, so the fusion workers are capped
    // at the task's cpus (zarrsmith lowers them further to what fits in memory).
    addValue('num_workers', '--num_workers')
    fuseParts.addAll(['--read_workers', isPresent('read_workers') ? shellQuote(text('read_workers')) : (task.cpus ?: 1)])

    // Run. An existing output is always replaced (the overwrite column is ignored), so a retry
    // after a failed attempt at an absolute zarr_output replaces the partial store it left.
    fuseParts.add('--overwrite')

    // Keep this script indented with spaces only: Nextflow dedents it, and stray tabs
    // leave the END_VERSIONS heredoc terminator indented, so bash never closes it.
    """
    out=${shellQuote(output_zarr)}
    mkdir -p "\$(dirname "\$out")"
    ${fuseParts.join(' ')} ${args}

    if [ ! -e "\$out/zarr.json" ] && [ ! -e "\$out/.zgroup" ]; then
        echo "ERROR: expected zarr store not found: ${output_zarr}" >&2
        exit 1
    fi
    if [ ! -e ${shellQuote(output_transforms)} ]; then
        echo "ERROR: expected transforms file not found: ${output_transforms}" >&2
        exit 1
    fi

    ${Utils.shellLinkOutput(output_zarr)}
    ${Utils.shellLinkOutput(output_transforms)}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))' 2>/dev/null || echo "unknown")
    END_VERSIONS
    """

    stub:
    output_zarr = meta.zarr_output ?: "${meta.id}.ome.zarr"
    output_zarr_link = new File(output_zarr.toString()).name
    output_transforms = output_zarr.toString().replaceAll(/\/+$/, '').replaceFirst(/(?i)(\.ome)?\.zarr$/, '') + '.transforms.json'
    output_transforms_link = new File(output_transforms).name
    """
    mkdir -p "${output_zarr}"
    touch "${output_transforms}"
    ${Utils.shellLinkOutput(output_zarr)}
    ${Utils.shellLinkOutput(output_transforms)}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: "stub"
    END_VERSIONS
    """
}
