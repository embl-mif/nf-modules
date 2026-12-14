process TILE_CONSTRUCTOR {
    tag "$meta.id"
    label 'process_low'

    // `zarrsmith plan-tiles` (ZarrSmith 0.7.1): the image params.zarrsmith_container (conf/modules.config)
    // when a container engine is enabled (Apptainer on the EMBL cluster), otherwise the conda
    // environment in environment.yml. Conda is left out under a container engine: Nextflow would
    // otherwise build and activate the environment as well, since conda stays enabled for the
    // conda-only modules (ZARRSMITH_CONVERSION).
    container (params.zarrsmith_conda ? null : params.zarrsmith_container)
    conda     ((workflow.containerEngine && !params.zarrsmith_conda) ? null : "${moduleDir}/environment.yml")

    input:
    tuple val(meta), path(local_image), val(image_uri)

    output:
    tuple val(meta), path("*_tiles.csv"), emit: tiles
    // timepoints of the image (its t axis), 0 without a t axis: for splitting a time-lapse into batches
    tuple val(meta), env('SIZE_T')       , emit: size_t

    script:
    def image = image_uri ?: local_image
    def output_csv = "${meta.id}_tiles.csv"
    def shellQuote = { value -> "'${value.toString().replace("'", "'\"'\"'")}'" }
    def present = { value -> value != null && value.toString().trim() }
    // tile sizes per axis ("x=512;y=512"), and the part of the level to tile ("x=0:900;z=10:")
    def tileSize = ['x', 'y', 'z'].findAll { present(meta["tile_size_${it}"]) }
        .collect { "${it}=${meta["tile_size_${it}"]}" }.join(';')
    def roi = ['x', 'y', 'z'].findAll { present(meta["${it}_min"]) || present(meta["${it}_max"]) }
        .collect { "${it}=${present(meta["${it}_min"]) ? meta["${it}_min"] : ''}:${present(meta["${it}_max"]) ? meta["${it}_max"] : ''}" }
        .join(';')
    def optional = { flag, value -> present(value) ? "${flag} ${shellQuote(value)}" : "" }
    def storage_options = Utils.normalizeOptionalText(params.get('storage_options'))
    def storage_options_arg = Utils.storageOptionsArg(storage_options)

    // zarrsmith plan-tiles: one row per tile, with its bounds and its forward neighbours
    // (right/bottom/behind_dataset_id), in the voxels of --level unless --physical.
    """
    zarrsmith plan-tiles \\
        -i ${shellQuote(image)} \\
        -oc ${output_csv} \\
        -id ${shellQuote(meta.id)} \\
        ${optional('-lv', meta.resolution_level)} \\
        ${optional('-ts', tileSize)} \\
        ${optional('-mtv', meta.max_tile_voxels)} \\
        ${optional('-rs', meta.tile_resize)} \\
        ${optional('-ov', meta.tile_overlap)} \\
        ${optional('-ha', meta.halo)} \\
        ${optional('-roi', roi)} \\
        ${meta.use_physical_units ? '-pu' : ''} \\
        ${storage_options_arg}

    # the number of timepoints, read from the metadata only (0: no t axis)
    SIZE_T=\$(python -c 'import json, sys
from zarrsmith.microscope_manager import ZarrManager
md = ZarrManager(sys.argv[1], mode="r", **({"storage_options": json.loads(sys.argv[2])} if sys.argv[2] else {})).metadata
axes = list(md["axes"])
print(md["size"][0][axes.index("t")] if "t" in axes else 0)' ${shellQuote(image)} ${shellQuote(storage_options ?: '')})
    echo "Timepoints: \$SIZE_T"
    """

    stub:
    // For tests: params.stub_tiles tiles in a row along x, each with its right neighbour (default 1),
    // and params.stub_size_t timepoints (default 0: no t axis).
    def image = image_uri ?: local_image
    def output_csv = "${meta.id}_tiles.csv"
    def nTiles = (params.get('stub_tiles') ?: 1) as int
    def sizeT = (params.get('stub_size_t') ?: 0) as int
    def header = 'dataset_id,source_dataset_id,tile_id,tile_index,input_uri,x_min,x_max,y_min,y_max,z_min,z_max,' +
        'resolution_level,tile_overlap_x,tile_overlap_y,tile_overlap_z,tile_size_x,tile_size_y,tile_size_z,' +
        'right_dataset_id,right_tile_index,bottom_dataset_id,bottom_tile_index,behind_dataset_id,behind_tile_index'
    def rows = (1..nTiles).collect { i ->
        def tile = String.format('tile_%06d', i)
        def right = i < nTiles ? ["${meta.id}__${String.format('tile_%06d', i + 1)}", i + 1] : ['', '']
        "${meta.id}__${tile},${meta.id},${tile},${i},${image},${(i - 1) * 8},${i * 8 + 2},0,8,,,0,2,2,,8,8,," +
            "${right[0]},${right[1]},,,,"
    }
    """
    printf '%s\\n' ${Utils.shellQuote(header)} ${rows.collect { Utils.shellQuote(it) }.join(' ')} > ${output_csv}
    SIZE_T=${sizeT}
    """
}
