process ZARRSMITH_CLEAN_CHANNEL {
    tag "${meta.id}"
    label 'process_high'
    // `zarrsmith mask` (ZarrSmith): the conda environment in environment.yml (ZarrSmith pinned to the timelapse_fuse
    // commit 23c15c8, for testing), also when Apptainer is enabled, as ZARRSMITH_CONVERSION.
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(intensity_zarr), path(labels_zarr)

    output:
    tuple val(meta), path(output_zarr_link), emit: zarr
    path "versions.yml"                    , emit: versions

    script:
    output_zarr = meta.zarr_output ?: "${meta.id}_clean.ome.zarr"
    // A `path` output must live in the work dir: an absolute output is exposed there as a
    // symlink named after it (see Utils.shellLinkOutput), a relative one is the output itself.
    output_zarr_link = new File(output_zarr.toString()).name

    def shellQuote = { value ->
        "'${value.toString().replace("'", "'\"'\"'")}'"
    }

    """
    # where this ran, added to the provenance step ZarrSmith writes into the image
    ${Utils.provenanceExport(task, workflow, nextflow, moduleDir)}
    out=${shellQuote(output_zarr)}
    if [ -d "\$out" ] && { grep -q '"ome"' "\$out/zarr.json" 2>/dev/null || grep -q '"multiscales"' "\$out/.zattrs" 2>/dev/null; }; then
        echo "Output already exists, skipping clean channel: ${output_zarr}"
    else
        if [ -e "\$out" ]; then
            echo "Incomplete output found (no OME metadata), removing: ${output_zarr}"
            rm -rf "\$out"
        fi
        mkdir -p "\$(dirname "\$out")"

        # every channel, plus <channel>_clean: the channel zeroed outside the labels
        zarrsmith mask \
            -i "${intensity_zarr}" \
            -l "${labels_zarr}" \
            -z "${output_zarr}" \
            -c ${shellQuote(meta.clean_channel)}
    fi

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
}
