process ENDOMORPH_FEATURES {
    tag "${meta.id}"
    label 'process_medium'
    // The ZarrSmith image params.zarrsmith_container (conf/modules.config), ZarrSmith 0.7.1
    container params.zarrsmith_container

    input:
    tuple val(meta), path(intensity_zarr), path(labels_zarr), path(regions_zarr)

    output:
    tuple val(meta), path(output_csv_link), path(output_summary_csv_link), path(output_gaps_csv_link), emit: csv
    path "versions.yml"                                                                             , emit: versions

    script:
    output_csv = meta.csv_output ?: "${meta.id}_endomorph_cells.csv"
    output_summary_csv = meta.summary_csv_output ?: "${meta.id}_endomorph_summary.csv"
    output_gaps_csv = meta.gaps_csv_output ?: "${meta.id}_endomorph_gaps.csv"
    // A `path` output must live in the work dir: an absolute output is exposed there as a
    // symlink named after it (see Utils.shellLinkOutput), a relative one is the output itself.
    output_csv_link = new File(output_csv.toString()).name
    output_summary_csv_link = new File(output_summary_csv.toString()).name
    output_gaps_csv_link = new File(output_gaps_csv.toString()).name


    def intensityLevelArg = Utils.optionalCliArg('--intensity-resolution-level', meta.endomorph_intensity_resolution_level)
    def labelsLevelArg = Utils.optionalCliArg('--labels-resolution-level', meta.endomorph_labels_resolution_level)
    def timepointArg = Utils.optionalCliArg('--timepoint', meta.endomorph_timepoint)
    def ringDepthsArg = Utils.optionalCliArg('--ring-depths', meta.endomorph_ring_depths, true)
    def measureChannelsArg = Utils.optionalCliArg('--measure-channels', meta.endomorph_measure_channels, true)

    """
    if [ -e ${Utils.shellQuote(output_csv)} ] && [ -e ${Utils.shellQuote(output_summary_csv)} ] && [ -e ${Utils.shellQuote(output_gaps_csv)} ]; then
        echo "Output already exists, skipping endo_morph feature extraction: ${output_csv}"
    else
        mkdir -p \$(dirname ${Utils.shellQuote(output_csv)})
        mkdir -p \$(dirname ${Utils.shellQuote(output_summary_csv)})
        mkdir -p \$(dirname ${Utils.shellQuote(output_gaps_csv)})

        extract_endomorph_features.py \
            --intensity "${intensity_zarr}" \
            --labels "${labels_zarr}" \
            --regions "${regions_zarr}" \
            --output "${output_csv}" \
            --output-summary "${output_summary_csv}" \
            --output-gaps "${output_gaps_csv}" \
            --dataset-id ${Utils.shellQuote(meta.id)} \
            ${intensityLevelArg} \
            ${labelsLevelArg} \
            ${timepointArg} \
            ${ringDepthsArg} \
            ${measureChannelsArg}
    fi

    if [ ! -e ${Utils.shellQuote(output_csv)} ]; then
        echo "ERROR: expected cells CSV not found: ${output_csv}" >&2
        exit 1
    fi

    if [ ! -e ${Utils.shellQuote(output_summary_csv)} ]; then
        echo "ERROR: expected summary CSV not found: ${output_summary_csv}" >&2
        exit 1
    fi

    if [ ! -e ${Utils.shellQuote(output_gaps_csv)} ]; then
        echo "ERROR: expected gaps CSV not found: ${output_gaps_csv}" >&2
        exit 1
    fi

    ${Utils.shellLinkOutput(output_csv)}
    ${Utils.shellLinkOutput(output_summary_csv)}
    ${Utils.shellLinkOutput(output_gaps_csv)}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))' 2>/dev/null || echo "unknown")
    END_VERSIONS
    """

    stub:
    output_csv = meta.csv_output ?: "${meta.id}_endomorph_cells.csv"
    output_summary_csv = meta.summary_csv_output ?: "${meta.id}_endomorph_summary.csv"
    output_gaps_csv = meta.gaps_csv_output ?: "${meta.id}_endomorph_gaps.csv"
    output_csv_link = new File(output_csv.toString()).name
    output_summary_csv_link = new File(output_summary_csv.toString()).name
    output_gaps_csv_link = new File(output_gaps_csv.toString()).name
    """
    for f in ${Utils.shellQuote(output_csv)} ${Utils.shellQuote(output_summary_csv)} ${Utils.shellQuote(output_gaps_csv)}; do
        mkdir -p "\$(dirname "\$f")"
        printf 'dataset_id\\n%s\\n' ${Utils.shellQuote(meta.id)} > "\$f"
    done
    ${Utils.shellLinkOutput(output_csv)}
    ${Utils.shellLinkOutput(output_summary_csv)}
    ${Utils.shellLinkOutput(output_gaps_csv)}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: "stub"
    END_VERSIONS
    """
}
