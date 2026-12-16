process ALLOCATE {
    tag "${meta.id}"
    label 'process_low'
    // `zarrsmith allocate` (ZarrSmith 0.7.1): the image params.zarrsmith_container (conf/modules.config)
    // when a container engine is enabled (Apptainer on the EMBL cluster), otherwise the conda
    // environment in environment.yml. Conda is left out under a container engine: Nextflow would
    // otherwise build and activate the environment as well, since conda stays enabled for the
    // conda-only modules (CONVERSION).
    container (params.zarrsmith_conda ? null : params.zarrsmith_container)
    conda     ((workflow.containerEngine && !params.zarrsmith_conda) ? null : "${moduleDir}/environment.yml")

    input:
    tuple val(meta), path(local_template), val(template_uri)

    output:
    tuple val(meta), path(output_zarr_link), emit: zarr
    path "versions.yml"                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // local_template is a NO_*-named sentinel when the template is given as a path string
    def template = template_uri ?: local_template
    if (!template_uri && Utils.isPlaceholder(local_template)) {
        error "ALLOCATE (${meta.id}): a template OME-Zarr image is required."
    }
    output_zarr = meta.zarr_output ?: "${meta.id}.ome.zarr"
    // A `path` output must live in the work dir: an absolute output is exposed there as a
    // symlink named after it (see Utils.shellLinkOutput), a relative one is the output itself.
    output_zarr_link = new File(output_zarr.toString()).name

    // the part of the template to keep, e.g. t=0:5 (in voxels of the template's level 0)
    def crop = ['t', 'z', 'y', 'x']
        .findAll { Utils.normalizeOptionalText(meta["${it}_min"]) || Utils.normalizeOptionalText(meta["${it}_max"]) }
        .collect { "${it}=${Utils.normalizeOptionalText(meta["${it}_min"]) ? meta["${it}_min"] : ''}:${Utils.normalizeOptionalText(meta["${it}_max"]) ? meta["${it}_max"] : ''}" }
        .join(';')
    def names = meta.channel_labels ?: meta.channel_names
    def nameList = names instanceof List ? names : (Utils.normalizeOptionalText(names) ? names.toString().split(/\s*,\s*/) as List : [])
    def parts = ['zarrsmith', 'allocate', '-t', Utils.shellQuote(template), '-z', Utils.shellQuote(output_zarr)]
    if (Utils.normalizeOptionalText(meta.dtype))       { parts.addAll(['-dt', meta.dtype]) }
    if (Utils.normalizeOptionalText(meta.data_type))   { parts.addAll(['-dty', meta.data_type]) }
    if (nameList)                  { parts.add('-cn'); parts.addAll(nameList.collect { Utils.shellQuote(it) }) }
    else if (Utils.normalizeOptionalText(meta.num_channels)) { parts.addAll(['-nc', meta.num_channels]) }
    if (crop)                      { parts.addAll(['-cr', Utils.shellQuote(crop)]) }
    if (Utils.normalizeOptionalText(meta.num_levels))  { parts.addAll(['-nl', meta.num_levels]) }
    if (Utils.normalizeOptionalText(meta.zarr_format)) { parts.addAll(['-zf', meta.zarr_format]) }
    def args = task.ext.args ?: ''
    // write_block: {z: .., y: .., x: ..}, the stride of a tile plan (tile size - overlap). Each tile's
    // core is then whole write blocks, so parallel tasks never share a file: the chunks (and, on zarr
    // v3, the shards) along those axes; 1 along t, the whole axis along c and untiled axes.
    def block = meta.write_block ?: [:]
    def blockArgs = block ? "\$(write_block_args ${Utils.shellQuote(template)} ${Utils.shellQuote(groovy.json.JsonOutput.toJson(block))} ${Utils.shellQuote(meta.zarr_format ?: '')} ${nameList ? nameList.size() : (Utils.normalizeOptionalText(meta.num_channels) ? meta.num_channels : '')})" : ''

    // Keep this script indented with spaces only: Nextflow dedents it, and stray tabs
    // leave the END_VERSIONS heredoc terminator indented, so bash never closes it.
    """
    # for ZarrSmith: where this ran (added to its provenance step) and the task's memory limit
    ${Utils.zarrsmithEnv(task, workflow, nextflow, moduleDir)}
    out=${Utils.shellQuote(output_zarr)}
    if [ -d "\$out" ] && { grep -q '"ome"' "\$out/zarr.json" 2>/dev/null || grep -q '"multiscales"' "\$out/.zattrs" 2>/dev/null; }; then
        # an earlier run's store (perhaps partly filled): kept, the writers fill it again
        echo "Output already exists, keeping it: ${output_zarr}"
    else
        if [ -e "\$out" ]; then
            echo "Incomplete output found (no OME metadata), removing: ${output_zarr}"
            rm -rf "\$out"
        fi
        mkdir -p "\$(dirname "\$out")"

        # an empty image with the template's geometry, pyramid levels and zarr format
        ${parts.join(' ')} ${blockArgs} ${args}
    fi

    ${Utils.shellLinkOutput(output_zarr)}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: \$(python -c 'from importlib.metadata import version; print(version("zarrsmith"))' 2>/dev/null || echo "unknown")
    END_VERSIONS
    """

    stub:
    output_zarr = meta.zarr_output ?: "${meta.id}.ome.zarr"
    output_zarr_link = new File(output_zarr.toString()).name
    """
    mkdir -p ${Utils.shellQuote(output_zarr)}
    touch ${Utils.shellQuote(output_zarr)}/zarr.json
    ${Utils.shellLinkOutput(output_zarr)}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        zarrsmith: "stub"
    END_VERSIONS
    """
}
