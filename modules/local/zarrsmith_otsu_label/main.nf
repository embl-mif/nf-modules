process ZARRSMITH_OTSU_LABEL {
    tag "${meta.id}"
    label 'process_high'
    // `zarrsmith threshold` (ZarrSmith 0.7.1): the image params.zarrsmith_container (conf/modules.config)
    // when a container engine is enabled (Apptainer on the EMBL cluster), otherwise the conda
    // environment in environment.yml. Conda is left out under a container engine: Nextflow would
    // otherwise build and activate the environment as well, since conda stays enabled for the
    // conda-only modules (ZARRSMITH_CONVERSION).
    container (params.zarrsmith_conda ? null : params.zarrsmith_container)
    conda     ((workflow.containerEngine && !params.zarrsmith_conda) ? null : "${moduleDir}/environment.yml")

    input:
    tuple val(meta), path(input_zarr)

    output:
    tuple val(meta), path(output_labels_link), emit: zarr
    path "versions.yml"                      , emit: versions

    script:
    output_labels = meta.zarr_output ?: "${meta.id}_otsu_labels.ome.zarr"
    // A `path` output must live in the work dir: an absolute output is exposed there as a
    // symlink named after it (see Utils.shellLinkOutput), a relative one is the output itself.
    output_labels_link = new File(output_labels.toString()).name

    def shellQuote = { value ->
        "'${value.toString().replace("'", "'\"'\"'")}'"
    }

    def resolutionLevelArg = meta.otsu_resolution_level != null ? "-lv ${meta.otsu_resolution_level}" : ""
    def otsuMultiplierArg = meta.otsu_multiplier != null ? "-fa ${meta.otsu_multiplier}" : ""
    // the level the Otsu value is computed at (a coarser one is faster, with nearly the same value);
    // default: the labelling level
    def otsuLevelArg = meta.otsu_level != null ? "--otsu_level ${meta.otsu_level}" : ""
    // a fixed threshold instead of Otsu x multiplier: one value, or one per timepoint
    def thresholdValues = meta.otsu_threshold != null ? meta.otsu_threshold.toString().trim().split(/[\s,;]+/).findAll { it } : []
    // (zarrsmith refuses it with otsu_level or a multiplier other than 1)
    def thresholdArg = thresholdValues ? "--threshold ${thresholdValues.join(' ')}" : ""

    """
    # for ZarrSmith: where this ran (added to its provenance step) and the task's memory limit
    ${Utils.zarrsmithEnv(task, workflow, nextflow, moduleDir)}
    out=${shellQuote(output_labels)}
    if [ -d "\$out" ] && { grep -q '"ome"' "\$out/zarr.json" 2>/dev/null || grep -q '"multiscales"' "\$out/.zattrs" 2>/dev/null; }; then
        echo "Output already exists, skipping Otsu label: ${output_labels}"
    else
        if [ -e "\$out" ]; then
            echo "Incomplete output found (no OME metadata), removing: ${output_labels}"
            rm -rf "\$out"
        fi
        mkdir -p "\$(dirname "\$out")"

        # Otsu threshold x factor (computed chunk by chunk, at --otsu_level), connected components at
        # one level, the labels on every level; what was done is recorded in the output's attributes
        zarrsmith threshold \
            -i "${input_zarr}" \
            -z "${output_labels}" \
            -c ${shellQuote(meta.otsu_channel)} \
            ${resolutionLevelArg} \
            ${otsuMultiplierArg} \
            ${otsuLevelArg} \
            ${thresholdArg}
    fi

    if [ ! -e ${shellQuote(output_labels)}/zarr.json ] && [ ! -e ${shellQuote(output_labels)}/.zgroup ]; then
        echo "ERROR: expected zarr store not found: ${output_labels}" >&2
        exit 1
    fi

    ${Utils.shellLinkOutput(output_labels)}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))' 2>/dev/null || echo "unknown")
    END_VERSIONS
    """
}
