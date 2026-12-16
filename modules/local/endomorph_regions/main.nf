process ENDOMORPH_REGIONS {
    tag "${meta.id}"
    label 'process_medium'
    // The ZarrSmith image params.zarrsmith_container (conf/modules.config), ZarrSmith 0.7.1
    container params.zarrsmith_container

    input:
    // nucleus_zarr: the clean-channel zarr, whose "<channel>_clean" nuclei are never gap.
    tuple val(meta), path(labels_zarr), path(intensity_zarr), path(nucleus_zarr, stageAs: 'nucleus/*')

    output:
    tuple val(meta), path(output_zarr_link), emit: zarr
    tuple val(meta), path(empty_qc_json)   , emit: qc
    path "versions.yml"                    , emit: versions

    script:
    output_zarr = meta.zarr_output ?: "${meta.id}_endomorph_regions.ome.zarr"
    // A `path` output must live in the work dir: an absolute output is exposed there as a
    // symlink named after it (see Utils.shellLinkOutput), a relative one is the output itself.
    output_zarr_link = new File(output_zarr.toString()).name
    // QC diagnostics of the empty-area estimation. Always in the work dir.
    empty_qc_json = "${meta.id}_endomorph_empty_qc.json"


    def levelArg = Utils.optionalCliArg('--resolution-level', meta.endomorph_labels_resolution_level)
    def intensityLevelArg = Utils.optionalCliArg('--intensity-resolution-level', meta.endomorph_intensity_resolution_level)
    def timepointArg = Utils.optionalCliArg('--timepoint', meta.endomorph_timepoint)
    def ringDepthsArg = Utils.optionalCliArg('--ring-depths', meta.endomorph_ring_depths, true)
    def borderMarginArg = Utils.optionalCliArg('--border-margin', meta.endomorph_border_margin)
    def emptyChannelsArg = Utils.optionalCliArg('--empty-channels', meta.endomorph_empty_channels, true)
    def emptySmoothingArg = Utils.optionalCliArg('--empty-smoothing', meta.endomorph_empty_smoothing)
    def emptyMinAreaArg = Utils.optionalCliArg('--empty-min-area', meta.endomorph_empty_min_area)
    def emptySeedPercentileArg = Utils.optionalCliArg('--empty-seed-percentile', meta.endomorph_empty_seed_percentile)
    def emptyMinContrastArg = Utils.optionalCliArg('--empty-min-contrast', meta.endomorph_empty_min_contrast)
    def emptyNucleusChannelArg = Utils.optionalCliArg('--empty-nucleus-channel', meta.endomorph_empty_nucleus_channel, true)
    def emptyNucleusFactorArg = Utils.optionalCliArg('--empty-nucleus-factor', meta.endomorph_empty_nucleus_factor)
    def emptyCoreMinAreaArg = Utils.optionalCliArg('--empty-core-min-area', meta.endomorph_empty_core_min_area)
    def emptyCellPercentileArg = Utils.optionalCliArg('--empty-cell-percentile', meta.endomorph_empty_cell_percentile)
    def emptyCoreThresholdArg = Utils.optionalCliArg('--empty-core-threshold', meta.endomorph_empty_core_threshold)
    def emptyEdgeThresholdArg = Utils.optionalCliArg('--empty-edge-threshold', meta.endomorph_empty_edge_threshold)
    def emptyMaxFloorRatioArg = Utils.optionalCliArg('--empty-max-floor-ratio', meta.endomorph_empty_max_floor_ratio)
    def emptyBorderMarginArg = Utils.optionalCliArg('--empty-border-margin', meta.endomorph_empty_border_margin)

    """
    mkdir -p \$(dirname ${Utils.shellQuote(output_zarr)})

    create_endomorph_regions.py \
        --labels "${labels_zarr}" \
        --intensity "${intensity_zarr}" \
        --empty-nucleus-zarr "${nucleus_zarr}" \
        --output "${output_zarr}" \
        --output-empty-qc "${empty_qc_json}" \
        ${emptyChannelsArg} \
        ${levelArg} \
        ${intensityLevelArg} \
        ${timepointArg} \
        ${ringDepthsArg} \
        ${borderMarginArg} \
        ${emptySmoothingArg} \
        ${emptyMinAreaArg} \
        ${emptySeedPercentileArg} \
        ${emptyMinContrastArg} \
        ${emptyNucleusChannelArg} \
        ${emptyNucleusFactorArg} \
        ${emptyCoreMinAreaArg} \
        ${emptyCellPercentileArg} \
        ${emptyCoreThresholdArg} \
        ${emptyEdgeThresholdArg} \
        ${emptyMaxFloorRatioArg} \
        ${emptyBorderMarginArg}

    if [ ! -e ${Utils.shellQuote(output_zarr)}/zarr.json ] && [ ! -e ${Utils.shellQuote(output_zarr)}/.zgroup ]; then
        echo "ERROR: expected zarr store not found: ${output_zarr}" >&2
        exit 1
    fi

    if [ ! -e ${Utils.shellQuote(empty_qc_json)} ]; then
        echo "ERROR: expected empty-area QC file not found: ${empty_qc_json}" >&2
        exit 1
    fi

    ${Utils.shellLinkOutput(output_zarr)}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))' 2>/dev/null || echo "unknown")
    END_VERSIONS
    """

    stub:
    output_zarr = meta.zarr_output ?: "${meta.id}_endomorph_regions.ome.zarr"
    output_zarr_link = new File(output_zarr.toString()).name
    empty_qc_json = "${meta.id}_endomorph_empty_qc.json"
    """
    mkdir -p ${Utils.shellQuote(output_zarr)}
    touch ${Utils.shellQuote(output_zarr)}/zarr.json
    echo '{}' > ${Utils.shellQuote(empty_qc_json)}
    ${Utils.shellLinkOutput(output_zarr)}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: "stub"
    END_VERSIONS
    """
}
