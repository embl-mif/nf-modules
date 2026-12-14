process CELLPOSE_SAM_ZARR_MIF {
    tag "$meta.id"
    label "process_high"
    label "gpu"

    // Retry GPU OOM / GPU init errors, and jobs killed for host memory or time (137, 140):
    // each retry doubles memory and time. This replaces base.config's
    // errorStrategy, so the exit codes it retries have to be listed here too.
    // FIXME: Also add retries for out of time
    errorStrategy {
        if (task.exitStatus in [137, 140]) {
            log.warn(
                "Retrying ${task.process} [${task.tag}] attempt ${task.attempt}/${task.maxRetries + 1} " +
                "(cause=HOST_OOM_OR_TIME, exit=${task.exitStatus}, jobId=${task.native_id}, workDir=${task.workDir})"
            )
            return 'retry'
        }
        def errFile = new File("${task.workDir}/.command.err")
        def stderr = errFile.exists() ? errFile.text : ""
        def lowered = stderr.toLowerCase()
        def isGPUOOM = [
            'out of memory',
            'cuda_error_out_of_memory',
            'cudaerrormemoryallocation',
            'resourceexhaustederror',
            'cuda out of memory',
            'cudnn fails to initialize',
            'failed to allocate',
        ].any { pattern -> lowered.contains(pattern) }
        def isGPUInitFailure = [
            'gpu_init_error',
            'cuda unknown error',
            'cuda initialization',
            'no cuda gpus are available',
            'torch not compiled with cuda',
            'cuda driver version is insufficient',
            'neither torch cuda nor mps version not installed/working',
        ].any { pattern -> lowered.contains(pattern) }

        if (isGPUOOM || isGPUInitFailure) {
            def retryCause = isGPUOOM ? 'GPU_OOM' : 'GPU_INIT_FAILURE'
            def lines = stderr ? stderr.readLines() : []
            def interesting = lines.findAll { line ->
                def l = line.toLowerCase()
                l.contains('gpu_init_error') ||
                l.contains('cuda') ||
                l.contains('torch') ||
                l.contains('cellpose') ||
                l.contains('out of memory') ||
                l.contains('traceback')
            }
            def excerpt = (interesting ? interesting : lines).takeRight(25).join('\n')
            log.warn(
                "Retrying ${task.process} [${task.tag}] attempt ${task.attempt}/${task.maxRetries + 1} " +
                "(cause=${retryCause}, jobId=${task.native_id}, workDir=${task.workDir})\n" +
                "--- .command.err excerpt ---\n${excerpt}\n--- end excerpt ---"
            )
            return 'retry'
        }

        return 'terminate'
    }
    maxRetries 2
    
    // Cellpose-SAM 4.1.1, PyTorch 2.8 (CUDA 12.8) and ZarrSmith 0.7.1: the image
    // params.cellpose_zarr_container (built from containers/cellpose_zarr) when a container engine is
    // enabled, otherwise the conda environment in environment.yml (the same packages).
    container (params.zarrsmith_conda ? null : params.cellpose_zarr_container)
    conda     ((workflow.containerEngine && !params.zarrsmith_conda) ? null : "${moduleDir}/environment.yml")

    input:
    tuple val(meta), path(local_image), val(image_uri)
    path(pretrained_cellpose_model)

    output:
    tuple val(meta), path(output_zarr_link), emit: labels

    script:
    def image = image_uri ?: local_image
    // pretrained_cellpose_model is always a staged, non-null Path (even the NO_MODEL_FILE
    // sentinel from assets/NO_MODEL_FILE when no custom model was requested -- see
    // tiled_cellpose_sam_zarr subworkflow), so presence must be checked by name,
    // not truthiness (same pitfall documented in locallabelmatcher/main.nf). It's a
    // distinct filename from the local_image sentinel (assets/NO_FILE) on purpose --
    // two `path` inputs resolving to the same filename in one task otherwise trigger a
    // Nextflow "input file name collision" error.
    def cellpose_model_arg = pretrained_cellpose_model.name != 'NO_MODEL_FILE' ? "-m ${pretrained_cellpose_model}" : ""
    // Use direct_output_path for untiled workflows
    output_zarr = meta.zarr_output ?: "${meta.id}_labels.ome.zarr"
    // A `path` output must live in the work dir: an absolute output (written directly to
    // shared storage) is exposed there as a symlink named after it (see
    // Utils.shellLinkOutput), a relative one is the output itself.
    output_zarr_link = new File(output_zarr.toString()).name
    def x_min_arg = Utils.optionalCliArg("--x-min", meta.x_min)
    def x_max_arg = Utils.optionalCliArg("--x-max", meta.x_max)
    def y_min_arg = Utils.optionalCliArg("--y-min", meta.y_min)
    def y_max_arg = Utils.optionalCliArg("--y-max", meta.y_max)
    def z_min_arg = Utils.optionalCliArg("--z-min", meta.z_min)
    def z_max_arg = Utils.optionalCliArg("--z-max", meta.z_max)
    def channels_arg = Utils.optionalCliArg("--segmentation_channels", meta.segmentation_channels)
    def halo_arg = Utils.optionalCliArg("--halo", meta.halo)
    def resolution_level_arg = Utils.optionalCliArg("--resolution-level", meta.resolution_level)
    def use_physical_units_arg = meta.use_physical_units ? "--use-physical-units" : ""
    def diameter_arg = Utils.optionalCliArg("--diameter", meta.diameter)
    def niter_arg = Utils.optionalCliArg("--niter", meta.niter)
    def flow_threshold_arg = Utils.optionalCliArg("--flow_threshold", meta.flow_threshold)
    def cellprob_threshold_arg = Utils.optionalCliArg("--cellprob_threshold", meta.cellprob_threshold)
    def do_3D_arg = "--do_3D ${meta.do_3D}"
    // Sigma of the smoothing of the 3D flows; only used with do_3D.
    def flow3D_smooth_arg = Utils.optionalCliArg("--flow3D_smooth", meta.flow3D_smooth)
    // Tiles are only read at level 0 (LOCAL_LABEL_MATCHER, ZARRSMITH_FUSE_LABELS): no pyramid.
    // Untiled outputs keep a pyramid that follows the source image.
    def num_levels_arg = meta.is_tiled ? "--num-levels 1" : ""
    // A batch of a time-lapse: the timepoints to segment ("0 1 2"), written along t of the output
    // store. Unset: every timepoint of the image.
    def timepoints_arg = Utils.optionalCliArg("--timepoints", meta.timepoints)
    // fsspec options of a remote image (https://, s3://, gs://), e.g. an S3 endpoint; never credentials.
    def storage_options_arg = Utils.storageOptionsArg(params.get('storage_options'))
    def args = task.ext.args ?: ''

    """
    # for ZarrSmith: where this ran (added to its provenance step) and the task's memory limit
    ${Utils.zarrsmithEnv(task, workflow, nextflow, moduleDir)}
    cellpose_sam_zarr.py \
        --input_zarr "${image}" \
        --output_zarr ${output_zarr} \
        ${channels_arg} \
        ${x_min_arg} \
        ${x_max_arg} \
        ${y_min_arg} \
        ${y_max_arg} \
        ${z_min_arg} \
        ${z_max_arg} \
        ${halo_arg} \
        ${resolution_level_arg} \
        ${use_physical_units_arg} \
        ${cellpose_model_arg} \
        ${diameter_arg} \
        ${niter_arg} \
        ${flow_threshold_arg} \
        ${cellprob_threshold_arg} \
        ${do_3D_arg} \
        ${flow3D_smooth_arg} \
        ${num_levels_arg} \
        ${timepoints_arg} \
        ${storage_options_arg} \
        ${args}

    ${Utils.shellLinkOutput(output_zarr)}
    """

    stub:
    output_zarr = meta.zarr_output ?: "${meta.id}_labels.ome.zarr"
    output_zarr_link = new File(output_zarr.toString()).name
    """
    mkdir -p ${output_zarr}
    touch ${output_zarr}/.zgroup
    ${Utils.shellLinkOutput(output_zarr)}
    """

}
