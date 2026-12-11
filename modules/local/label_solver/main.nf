process LABEL_SOLVER {
    tag "$meta.id"
    label "process_low"

    // label_matching.py and label_solver.py are in the image (containers/multicut_stitching)
    container "ghcr.io/embl-mif/multicut_stitching:0.9.0"

    input:
    tuple val(meta), path(local_graphs)

    output:
    tuple val(meta), path("*.json"), emit: global_mapping

    script:
    def beta_arg    = Utils.optionalCliArg("--beta", meta.beta)
    // Objects numbered 1..N unless meta.sequential_labels is false (then the mapping keeps
    // the tile-offset IDs: smallest node ID of each merged object).
    def sequential_arg = meta.sequential_labels == false ? "" : "--sequential"
    def output_json = "${meta.id}_global_label_mapping.json"

    """
    label_solver.py \\
        --local-graphs ${local_graphs} \\
        ${beta_arg} \\
        ${sequential_arg} \\
        --output ${output_json}
    """

    stub:
    def output_json = "${meta.id}_global_label_mapping.json"
    """
    cat > ${output_json} <<-END_GLOBAL_MAPPING
    {}
    END_GLOBAL_MAPPING
    """
}

