import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths
import java.security.MessageDigest

class Utils {
    static String serializeMobieInputUri(def image, Path tableDir) {
        if (image == null) {
            return ""
        }

        Path imagePath = null
        if (image instanceof java.nio.file.Path) {
            imagePath = image
        } else {
            def text = image.toString().trim()
            if (!text) {
                return ""
            }

            // Preserve URI-like values (e.g. https://..., s3://...) as-is.
            if (!(text ==~ /^[A-Za-z][A-Za-z0-9+.-]*:\/\/.*/)) {
                try {
                    imagePath = Paths.get(text)
                } catch (Exception _ignored) {
                    // Not a valid local filesystem path; keep original text.
                }
            }

            if (imagePath == null) {
                return text
            }
        }

        def imageAbs = imagePath.toAbsolutePath().normalize()
        try {
            return tableDir.relativize(imageAbs).toString()
        } catch (Exception _ignored) {
            // Fall back to absolute path when paths are not relativizable (e.g. different roots).
            return imageAbs.toString()
        }
    }

    static String normalizeQuotedCsvText(def value) {
        if (value == null) {
            return ""
        }

        // Convert to string, trim, and strip matching leading/trailing single or double quotes.
        return value.toString().trim().replaceAll(/^["']|["']$/, '')
    }

    static String deriveMobieViewName(def inputUri) {
        if (inputUri == null) {
            return ""
        }

        def text = inputUri.toString().trim()
        // Keep filename-like part even for directory-like paths/URIs.
        text = text.replaceAll(/\/+$/, '')
        if (!text) {
            return ""
        }

        def slashIndex = text.lastIndexOf('/')
        def viewName = slashIndex >= 0 ? text.substring(slashIndex + 1) : text

        // Drop URL query/fragment suffixes to keep names readable and stable.
        def queryIndex = viewName.indexOf('?')
        if (queryIndex >= 0) {
            viewName = viewName.substring(0, queryIndex)
        }
        def fragmentIndex = viewName.indexOf('#')
        if (fragmentIndex >= 0) {
            viewName = viewName.substring(0, fragmentIndex)
        }

        return viewName
    }

    static String shortStableHash(def value, int length = 8) {
        def text = value == null ? "" : value.toString()
        byte[] digest = MessageDigest.getInstance("SHA-1").digest(text.getBytes("UTF-8"))
        def hex = digest.collect { String.format("%02x", it) }.join('')
        return hex.substring(0, Math.min(length, hex.length()))
    }

    static createSegmentationMoBIECollectionTable(chInputRows, chLabels, outdir, outputFileName) {
        chInputRows
            .map { meta, image ->
                [meta.id, meta, image]
            }
            .join(
                chLabels.map { meta, label -> [meta.id, label] }
            )
            .flatMap { datasetID, meta, image, label ->
                def tableDir = Paths.get(outdir.toString()).toAbsolutePath().normalize()
                def inputUri = serializeMobieInputUri(image, tableDir)
                def baseViewName = deriveMobieViewName(inputUri)

                def labelRow = [
                    baseViewName,
                    "cellpose/${label.name}",
                    'OmeZarr',
                    '',
                    'labels',
                    'true',
                    ''
                ]

                def channelsText = normalizeQuotedCsvText(meta.segmentation_channels)
                def channelsForTable = channelsText ? channelsText.split(/\s*;\s*/).findAll { value -> value } : []

                def intensityRows
                if (channelsForTable) {
                    intensityRows = channelsForTable.collect { ch ->
                        [
                            baseViewName,
                            inputUri,
                            'OmeZarr',
                            ch.toString(),
                            'intensity',
                            'true',
                            'auto'
                        ]
                    }
                } else {
                    intensityRows = [
                        [
                            baseViewName,
                            inputUri,
                            'OmeZarr',
                            '',
                            'intensity',
                            'true',
                            'auto'
                        ]
                    ]
                }

                ([[sourceInputUri: inputUri, row: labelRow]] + intensityRows.collect { row -> [sourceInputUri: inputUri, row: row] })
            }
            .toList()
            .flatMap { annotatedRows ->
                def urisByBaseView = [:].withDefault { new LinkedHashSet<String>() }
                annotatedRows.each { annotated ->
                    def row = annotated.row
                    def sourceInputUri = annotated.sourceInputUri.toString()
                    urisByBaseView[row[0].toString()].add(sourceInputUri)
                }

                def resolvedViewByInputUri = [:]
                urisByBaseView.each { baseView, sourceUris ->
                    if (sourceUris.size() == 1) {
                        def onlyUri = sourceUris.iterator().next()
                        resolvedViewByInputUri[onlyUri] = baseView
                    } else {
                        sourceUris.each { sourceUri ->
                            resolvedViewByInputUri[sourceUri] = "${baseView}_${shortStableHash(sourceUri)}"
                        }
                    }
                }

                def seenIntensityRows = new LinkedHashSet<String>()
                annotatedRows.findAll { annotated ->
                    def row = annotated.row
                    def sourceInputUri = annotated.sourceInputUri.toString()
                    row[0] = resolvedViewByInputUri[sourceInputUri]

                    def type = row[4]
                    if (type != 'intensity') {
                        return true
                    }

                    // Same input URI rows should share a view, so keep each intensity source once per view+channel.
                    def dedupKey = row.join('\t')
                    return seenIntensityRows.add(dedupKey)
                }.collect { annotated -> annotated.row }
            }
            .map { view, uri, format, channel, type, exclusive, contrastLimits ->
                "${view},${uri},${format},${channel},${type},${exclusive},${contrastLimits}"
            }
            .collectFile(
                name: outputFileName,
                storeDir: outdir,
                seed: 'view,uri,format,channel,type,exclusive,contrast_limits',
                newLine: true
            )
    }

    static String normalizeOptionalText(def value) {
        if (value == null) {
            return null
        }

        def text = value.toString().trim()
        text = text.replaceAll(/^"+|"+$/, '')
        text = text.replaceAll(/^'+|'+$/, '')
        text = text.trim()

        return text ? text : null
    }

    /**
     * Shell command that exposes an absolute process output in the task work directory,
     * as a symlink named after the file. Modules declare that name as their `path`
     * output: Nextflow only accepts `path` outputs inside the work directory, and the
     * link lets it track an output written elsewhere and re-check on -resume that it
     * still exists. Empty for a relative output, which already lives in the work dir.
     */
    static String shellLinkOutput(def path) {
        def text = path.toString()
        if (!new File(text).isAbsolute()) {
            return ''
        }
        def quote = { String s -> "'" + s.replace("'", "'\"'\"'") + "'" }
        return "ln -sfn ${quote(text)} ${quote(new File(text).name)}"
    }

    // ---- per-row settings ----------------------------------------------------------------------
    // A setting of one CSV row: its cell, else the run's parameter (--<key>, nextflow.config), else
    // null (the module's default). Shared by the workflows and PREPARE_IMAGES.
    static String setting(Map row, String key, Map params) {
        return normalizeOptionalText(row[key]) ?: (params.containsKey(key) ? normalizeOptionalText(params[key]) : null)
    }

    static Integer intSetting(Map row, String key, Map params) {
        return parseOptionalInt(setting(row, key, params), key)
    }

    static Double floatSetting(Map row, String key, Map params) {
        return parseOptionalFloat(setting(row, key, params), key)
    }

    static Boolean boolSetting(Map row, String key, Map params) {
        def value = setting(row, key, params)
        return value == null ? null : (value.toLowerCase() in ['true', '1', 'yes', 'y'])
    }

    static String optionalCliArg(String flag, def value) {
        def normalized = normalizeOptionalText(value)
        return normalized != null ? "${flag} ${normalized}" : ""
    }

    // ---- provenance --------------------------------------------------------------------------
    // ZarrSmith records every step that writes or changes an OME-Zarr image in the image itself
    // (provenance:steps, the Zarr provenance convention). The modules that run it add where the work
    // ran to that same step, through ZARRSMITH_PROVENANCE_EXTRA: the process and task, the container or
    // conda environment, and this repository at its commit. They also give ZarrSmith the task's memory,
    // ZARRSMITH_MEMORY_LIMIT, so its writes keep within it where nothing enforces it (the local
    // executor, a cluster that does not confine jobs to their memory). Use in a module's script:
    //     ${Utils.zarrsmithEnv(task, workflow, nextflow, moduleDir)}

    private static Map gitCache = [:]

    // [repository, commit, dirty] of the git checkout holding dir, read once per run on the head node.
    static synchronized Map gitInfo(def dir) {
        def key = dir.toString()
        if (!gitCache.containsKey(key)) {
            def run = { List<String> cmd ->
                try {
                    def proc = (['git', '-C', key] + cmd).execute()
                    def out = proc.text.trim()
                    proc.waitFor() == 0 ? out : null
                } catch (Exception ignored) {
                    null
                }
            }
            def status = run(['status', '--porcelain'])
            gitCache[key] = [
                repository: run(['remote', 'get-url', 'origin']),
                commit    : run(['rev-parse', 'HEAD']),
                dirty     : status == null ? null : !status.isEmpty(),
            ]
        }
        return gitCache[key]
    }

    static String zarrsmithEnv(def task, def workflow, def nextflow, def moduleDir) {
        def git = gitInfo(moduleDir)
        def env = task.container ? null : "modules/local/${new File(moduleDir.toString()).name}/environment.yml"
        def extra = [
            'nextflow:process'  : task.process,
            'nextflow:task'     : task.name,
            'nextflow:attempt'  : task.attempt,
            'nextflow:container': task.container ?: null,
            'nextflow:conda'    : env,
            'nextflow:workflow' : [
                name            : workflow.projectDir?.name,
                repository      : git.repository,
                commit          : git.commit,
                dirty           : git.dirty,
                run_name        : workflow.runName,
                session_id      : workflow.sessionId?.toString(),
                nextflow_version: nextflow.version?.toString(),
            ],
        ].findAll { k, v -> v != null }
        def lines = ["export ZARRSMITH_PROVENANCE_EXTRA=${shellQuote(groovy.json.JsonOutput.toJson(extra))}"]
        if (task.memory) {
            lines << "export ZARRSMITH_MEMORY_LIMIT=${task.memory.toBytes()}"
        }
        return lines.join('\n')
    }

    // One shell word, single-quoted: safe for paths, URLs and JSON.
    static String shellQuote(def value) {
        return "'" + value.toString().replace("'", "'\"'\"'") + "'"
    }

    // --storage_options of the ZarrSmith commands and scripts that read a remote image
    // (params.storage_options: JSON fsspec options, e.g. {"endpoint_url": "https://s3.example.org"}).
    // ZarrSmith refuses credentials there: they come from the environment or a profile.
    static String storageOptionsArg(def value) {
        def text = normalizeOptionalText(value)
        return text ? "--storage_options ${shellQuote(text)}" : ""
    }

    // An http(s)://, s3:// or gs:// address: read in place by ZarrSmith, never staged by Nextflow.
    static boolean isRemote(def value) {
        return value != null && (value.toString() =~ /(?i)^(https?|s3|gs):\/\//).find()
    }

    // The input column of a CSV row when it is a remote OME-Zarr, as the address to read in place;
    // null for a local input (to stage, and convert where the workflow does).
    static String remoteInput(def value) {
        def text = normalizeOptionalText(value)
        return isRemote(text) ? text : null
    }

    // Default dataset name of a remote store: its last path segment without .ome.zarr or .zarr.
    static String remoteName(String uri) {
        return uri.tokenize('/').last().replaceAll(/(?i)(\.ome)?\.zarr$/, '')
    }

    static String requireColumnValue(def row, String columnName) {
        def value = row[columnName]
        if (value == null || !value.toString().trim()) {
            throw new IllegalArgumentException("Samplesheet is missing required '${columnName}' column value.")
        }
        def text = value.toString().trim()
        // Tolerate accidental quote artifacts in CSV fields.
        text = text.replaceAll(/^"+/, '').replaceAll(/"+$/, '')
        text = text.replaceAll(/^'+/, '').replaceAll(/'+$/, '')
        return text
    }

    /**
     * Resolves an output location from a samplesheet row: the value of `columnName`
     * when it is an absolute path, `defaultPath` when the cell is blank. A relative
     * path is rejected, because it would silently land in the task work directory.
     */
    static String resolveOutput(def row, String columnName, String defaultPath, String datasetId) {
        def requested = normalizeOptionalText(row[columnName])
        if (requested && !new File(requested).isAbsolute()) {
            throw new IllegalArgumentException(
                "${columnName} must be an absolute path (dataset_id=${datasetId}): " +
                "got '${requested}'. Leave the column blank to use the default location " +
                "instead (${defaultPath})."
            )
        }
        return requested ?: defaultPath
    }

    static String resolvePath(String uri, String samplesheetPath) {
        
        if (uri == null) {
            return null
        }

        // absolute uri
        def hasUriScheme = (uri =~ /(?i)https?:/)
        if(hasUriScheme) {
            return uri
        }

        // absolute file path
        Path inputPath = Paths.get(uri)
        if(inputPath.isAbsolute()) {
            if (!Files.exists(inputPath)) {
                throw new IllegalArgumentException("No such file or directory: ${inputPath}")
            }    
            return inputPath
        }

        // relative file path -- resolve to absolute so downstream `path()` process inputs
        // (which need a properly resolvable filesystem path, not one relative to whatever
        // the task's working directory happens to be) can stage it correctly.
        Path resolvedPath = Paths.get(samplesheetPath).toAbsolutePath().parent.resolve(inputPath).normalize()
        if (!Files.exists(resolvedPath)) {
            throw new IllegalArgumentException("No such file or directory: ${resolvedPath}")
        }
        return resolvedPath
    }

    // resolvePath returns either a resolved local Path or an untouched http(s) URI String
    // (see above). A `path()` process input must never receive that URI String directly --
    // Nextflow would try to stage it by downloading exactly that URI as one foreign file,
    // which fails for OME-Zarr stores (they're a directory of many objects, not one
    // downloadable file). Split the value into a `path`-safe slot (the real file, or
    // noFileSentinel when there is none) and a `val`-safe slot (the raw URI, or '' when
    // there is none) so a process can accept either kind without Nextflow attempting to
    // stage a store URL.
    static List splitImageInput(def image, def noFileSentinel) {
        def isRemote = (image instanceof String)
        return [isRemote ? noFileSentinel : image, isRemote ? image : '']
    }

    static List<Integer> parseIndexList(def value, String columnName) {
        if (!value) {
            return null
        }

        def text = value.toString().trim()
        text = text.replaceAll(/^"+|"+$/, '')
        text = text.replaceAll(/^'+|'+$/, '')
        if (!text) {
            return null
        }

        def tokens = text.split(/[;,\s]+/).findAll { it }
        if (!tokens) {
            return null
        }

        try {
            return tokens.collect { token -> Integer.parseInt(token) }
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException(
                "Invalid '${columnName}' value '${value}'. Expected integer indices separated by comma, semicolon, or whitespace.",
                e
            )
        }
    }

    static List<Integer> parseSemicolonIndexList(def value, String columnName) {
        if (!value) {
            return null
        }

        def text = value.toString().trim()
        text = text.replaceAll(/^"+|"+$/, '')
        text = text.replaceAll(/^'+|'+$/, '')
        if (!text) {
            return null
        }

        def tokens = text.split(/\s*;\s*/).findAll { it }
        if (!tokens) {
            return null
        }

        try {
            return tokens.collect { token -> Integer.parseInt(token) }
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException(
                "Invalid '${columnName}' value '${value}'. Expected integer indices separated by semicolon (for example: 0;1;2).",
                e
            )
        }
    }

    static List<Double> parseFloatList(def value, String columnName, Integer expectedCount = null) {
        if (!value) {
            return null
        }

        def text = value.toString().trim()
        text = text.replaceAll(/^"+|"+$/, '')
        text = text.replaceAll(/^'+|'+$/, '')
        if (!text) {
            return null
        }

        def tokens = text.split(/[;,\s]+/).findAll { it }
        if (!tokens) {
            return null
        }

        if (expectedCount != null && tokens.size() != expectedCount) {
            throw new IllegalArgumentException(
                "Invalid '${columnName}' value '${value}'. Expected exactly ${expectedCount} numeric values."
            )
        }

        try {
            return tokens.collect { token -> Double.parseDouble(token) }
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException(
                "Invalid '${columnName}' value '${value}'. Expected numeric values separated by comma, semicolon, or whitespace.",
                e
            )
        }
    }

    /**
     * A tile size from a CSV cell (tile_size_x/y/z): a whole number of voxels (``512``, ``512.0``),
     * or, with ``physicalUnits``, any positive number (``60.5`` micrometers). Empty -> null.
     */
    static Number parseTileSize(def value, boolean physicalUnits, String columnName) {
        def text = normalizeOptionalText(value)
        if (!text) {
            return null
        }
        BigDecimal number
        try {
            number = new BigDecimal(text)
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException("Invalid '${columnName}' value '${value}'. Expected a number.", e)
        }
        if (number <= 0) {
            throw new IllegalArgumentException("Invalid '${columnName}' value '${value}'. Expected a positive number.")
        }
        if (physicalUnits) {
            return number.doubleValue()
        }
        try {
            return number.intValueExact()
        } catch (ArithmeticException e) {
            throw new IllegalArgumentException(
                "Invalid '${columnName}' value '${value}': a size in voxels must be a whole number " +
                "(set use_physical_units to true for a size in physical units).", e)
        }
    }

    static Integer parseOptionalInt(def value, String columnName) {
        if (!value) {
            return null
        }

        def text = value.toString().trim()
        text = text.replaceAll(/^"+|"+$/, '')
        text = text.replaceAll(/^'+|'+$/, '')
        if (!text) {
            return null
        }

        try {
            return Integer.parseInt(text)
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException(
                "Invalid '${columnName}' value '${value}'. Expected an integer.",
                e
            )
        }
    }

    static Double parseOptionalFloat(def value, String columnName) {
        if (!value) {
            return null
        }

        def text = value.toString().trim()
        text = text.replaceAll(/^"+|"+$/, '')
        text = text.replaceAll(/^'+|'+$/, '')
        if (!text) {
            return null
        }

        try {
            return Double.parseDouble(text)
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException(
                "Invalid '${columnName}' value '${value}'. Expected a numeric value.",
                e
            )
        }
    }

    static List<Double> parseOptionalFloatRange(def value, String columnName) {
        if (!value) {
            return null
        }

        def text = value.toString().trim()
        text = text.replaceAll(/^"+|"+$/, '')
        text = text.replaceAll(/^'+|'+$/, '')
        if (!text) {
            return null
        }

        def matcher = (text =~ /^\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*:\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*$/)
        if (!matcher.matches()) {
            throw new IllegalArgumentException(
                "Invalid '${columnName}' value '${value}'. Expected 'start:end' with numeric bounds (for example: 12.5:48.0)."
            )
        }

        def start = Double.parseDouble(matcher[0][1])
        def end = Double.parseDouble(matcher[0][2])
        if (end <= start) {
            throw new IllegalArgumentException(
                "Invalid '${columnName}' value '${value}'. End value must be greater than start value."
            )
        }

        return [start, end]
    }

    static List<Integer> parseOptionalRange(def value, String columnName) {
        if (!value) {
            return null
        }

        def text = value.toString().trim()
        text = text.replaceAll(/^"+|"+$/, '')
        text = text.replaceAll(/^'+|'+$/, '')
        if (!text) {
            return null
        }

        def matcher = (text =~ /^\s*(\d+)\s*:\s*(\d+)\s*$/)
        if (!matcher.matches()) {
            throw new IllegalArgumentException(
                "Invalid '${columnName}' value '${value}'. Expected 'start:end' with integer bounds (for example: 128:512)."
            )
        }

        def start = Integer.parseInt(matcher[0][1])
        def end = Integer.parseInt(matcher[0][2])
        if (start < 0) {
            throw new IllegalArgumentException(
                "Invalid '${columnName}' value '${value}'. Start index must be >= 0."
            )
        }
        if (end <= start) {
            throw new IllegalArgumentException(
                "Invalid '${columnName}' value '${value}'. End index must be greater than start index."
            )
        }

        return [start, end]
    }
}

