process FEATURE_EXTRACTION {
    tag "${meta.id}"
    label 'process_medium'
    // `zarrsmith measure` (ZarrSmith 0.7.1): the image params.zarrsmith_container (conf/modules.config)
    // when a container engine is enabled (Apptainer on the EMBL cluster), otherwise the conda
    // environment in environment.yml. Conda is left out under a container engine: Nextflow would
    // otherwise build and activate the environment as well, since conda stays enabled for the
    // conda-only modules (CONVERSION).
    container (params.zarrsmith_conda ? null : params.zarrsmith_container)
    conda     ((workflow.containerEngine && !params.zarrsmith_conda) ? null : "${moduleDir}/environment.yml")

    input:
    tuple val(meta), path(intensity_zarr), path(labels_zarr)

    output:
    tuple val(meta), path(output_csv_link), emit: csv
    path "versions.yml"                   , emit: versions

    script:
    output_csv = meta.csv_output ?: "${meta.id}_features.csv"
    // A `path` output must live in the work dir: an absolute output is exposed there as a
    // symlink named after it (see Utils.shellLinkOutput), a relative one is the output itself.
    output_csv_link = new File(output_csv.toString()).name


    // List values ("0,2", "solidity; euler_number") become one argument per item.
    def listArg = { flag, value ->
        def items = value ? value.toString().trim().split(/[;,\s]+/).findAll { it } : []
        items ? "${flag} ${items.collect { Utils.shellQuote(it) }.join(' ')}" : ""
    }
    def intensityLevelArg = meta.features_intensity_resolution_level != null ? "-lv ${meta.features_intensity_resolution_level}" : ""
    def labelsLevelArg = meta.features_labels_resolution_level != null ? "-llv ${meta.features_labels_resolution_level}" : ""
    def channelsArg = listArg('-ch', meta.features_channels)
    def extraPropertiesArg = listArg('--properties', meta.features_extra_properties)
    def extraIntensityPropertiesArg = listArg('--intensity_properties', meta.features_extra_intensity_properties)

    """
    if [ -e ${Utils.shellQuote(output_csv)} ]; then
        echo "Output already exists, skipping feature extraction: ${output_csv}"
    else
        mkdir -p \$(dirname ${Utils.shellQuote(output_csv)})

        zarrsmith measure \
            -i "${intensity_zarr}" \
            -l "${labels_zarr}" \
            -oc "${output_csv}" \
            --dataset_id ${Utils.shellQuote(meta.id)} \
            ${intensityLevelArg} \
            ${labelsLevelArg} \
            ${channelsArg} \
            ${extraPropertiesArg} \
            ${extraIntensityPropertiesArg}
    fi

    if [ ! -e ${Utils.shellQuote(output_csv)} ]; then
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
    """
    mkdir -p \$(dirname ${Utils.shellQuote(output_csv)})
    printf 'label,dataset_id\\n1,%s\\n' ${Utils.shellQuote(meta.id)} > ${Utils.shellQuote(output_csv)}
    ${Utils.shellLinkOutput(output_csv)}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: "stub"
    END_VERSIONS
    """
}
