process ORGANOIDCYTE_FEATURE_EXTRACTION {
    tag "${meta.id}"
    label 'process_medium'
    // ZarrSmith 0.7.1: the image params.zarrsmith_container (conf/modules.config) when a container engine
    // is enabled, otherwise the conda environment in environment.yml (the same as the other ZarrSmith modules)
    container (params.zarrsmith_conda ? null : params.zarrsmith_container)
    conda     ((workflow.containerEngine && !params.zarrsmith_conda) ? null : "${moduleDir}/environment.yml")

    input:
    // intensity_zarr: the image, or a NO_* sentinel when meta.intensity_uri gives it as a remote address
    // (https://, s3://, gs://), read in place (needs an image with ZarrSmith after 0.7.0)
    tuple val(meta), path(intensity_zarr), path(labels_zarr)

    output:
    tuple val(meta), path(output_csv_link), emit: csv
    path "versions.yml"                   , emit: versions

    script:
    output_csv = meta.csv_output ?: "${meta.id}_features.csv"
    // A `path` output must live in the work dir: an absolute output is exposed there as a
    // symlink named after it (see Utils.shellLinkOutput), a relative one is the output itself.
    output_csv_link = new File(output_csv.toString()).name

    def shellQuote = { value ->
        "'${value.toString().replace("'", "'\"'\"'")}'"
    }

    def intensityLevelArg = meta.features_intensity_resolution_level != null ? "--intensity-resolution-level ${meta.features_intensity_resolution_level}" : ""
    def labelsLevelArg = meta.features_labels_resolution_level != null ? "--labels-resolution-level ${meta.features_labels_resolution_level}" : ""
    def channelsArg = meta.features_channels ? "--channels ${shellQuote(meta.features_channels)}" : ""
    def extraPropertiesArg = meta.features_extra_properties ? "--extra-properties ${shellQuote(meta.features_extra_properties)}" : ""
    def extraIntensityPropertiesArg = meta.features_extra_intensity_properties ? "--extra-intensity-properties ${shellQuote(meta.features_extra_intensity_properties)}" : ""
    // Unset -> the script's default percentiles (25 and 75).
    def intensityPercentilesArg = meta.features_intensity_percentiles ? "--intensity-percentiles ${shellQuote(meta.features_intensity_percentiles)}" : ""
    // Unset -> the script's default ring width (5 cell radii); 0 disables the background columns.
    def backgroundRadiusArg = meta.features_background_radius != null ? "--background-radius ${shellQuote(meta.features_background_radius)}" : ""

    def intensity = Utils.normalizeOptionalText(meta.intensity_uri) ?: intensity_zarr
    def storage_options = Utils.normalizeOptionalText(params.get('storage_options'))
    def storageOptionsArg = storage_options ? "--storage-options ${Utils.shellQuote(storage_options)}" : ""

    """
    if [ -e ${shellQuote(output_csv)} ]; then
        echo "Output already exists, skipping feature extraction: ${output_csv}"
    else
        mkdir -p \$(dirname ${shellQuote(output_csv)})

        extract_organoidcyte_features.py \
            --intensity ${shellQuote(intensity)} \
            --labels "${labels_zarr}" \
            --output "${output_csv}" \
            --dataset-id ${shellQuote(meta.id)} \
            ${intensityLevelArg} \
            ${labelsLevelArg} \
            ${channelsArg} \
            ${extraPropertiesArg} \
            ${extraIntensityPropertiesArg} \
            ${intensityPercentilesArg} \
            ${backgroundRadiusArg} \
            ${storageOptionsArg} \
            --threads ${task.cpus}
    fi

    if [ ! -e ${shellQuote(output_csv)} ]; then
        echo "ERROR: expected features CSV not found: ${output_csv}" >&2
        exit 1
    fi

    ${Utils.shellLinkOutput(output_csv)}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))' 2>/dev/null || echo "unknown")
    END_VERSIONS
    """

    stub:
    output_csv = meta.csv_output ?: "${meta.id}_features.csv"
    output_csv_link = new File(output_csv.toString()).name
    def intensity = Utils.normalizeOptionalText(meta.intensity_uri) ?: intensity_zarr
    """
    mkdir -p "\$(dirname ${Utils.shellQuote(output_csv)})"
    printf 'dataset_id,intensity,labels\\n%s,%s,%s\\n' ${Utils.shellQuote(meta.id)} ${Utils.shellQuote(intensity)} ${Utils.shellQuote(labels_zarr)} > ${Utils.shellQuote(output_csv)}
    ${Utils.shellLinkOutput(output_csv)}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: "stub"
    END_VERSIONS
    """
}
