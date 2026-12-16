---
name: checking-redundancy
description: Use when writing or reviewing Nextflow code in nf-modules (modules, subworkflows, workflows, lib/Utils.groovy), when asked to recheck it for redundant or repeated code ("is there any redundancy", "can we cut anything", "does Utils already do this"), and before handing over a change that adds a helper, a closure or a function to lib/Utils.groovy. Writes things the Nextflow DSL2 way first, finds code that repeats Utils or itself, keeps lib/Utils.groovy for what Nextflow cannot express, and tests the script blocks, not only the stubs.
---

# Nextflow first, Utils last

Two copies of one rule drift apart. Here, the placeholder rule (`assets/NO_*`
means "no file") was written as `x.name.startsWith('NO_')` in several modules.
It broke for inputs staged into a folder (`stageAs: 'mappings/*'`): there `.name`
is `mappings/NO_FILE`. A time-lapse run then failed in FUSE_LABELS, and
two other modules would have read a placeholder as real labels. One shared rule
(`Utils.isPlaceholder`) fixed all of them at once.

The opposite mistake is just as common: a Groovy helper in `lib/Utils.groovy`
for something Nextflow already does, which readers then have to learn on top of
Nextflow.

Modules meant for a registry cannot call `lib/Utils.groovy` (it is not part of a
module): see `.claude/skills/preparing-registry-modules/SKILL.md`. For those, a
rule the module needs is a function in its own `main.nf`.

## 1. Scope

- Look at the change: `git status`, `git diff`, and the branch against its base
  (`git diff <base> --stat`). Do not switch branches or commit; the developer does.
- List what it adds: closures (`def x = {`), functions (`def x(`), `Utils.` calls
  and new `static` methods in `lib/Utils.groovy`.
- Search the whole repository, not only the changed files:
  `grep -rn "def shellQuote = \|startsWith('NO_')" modules subworkflows workflows lib`.
- Check the Nextflow version the runs use (`nextflow -version`; 25.10.1 on
  ba-training and in the `nf-test` env) and read the docs for it
  (<https://docs.seqera.io/nextflow/>), not memory: features and limits change
  between versions (see section 3).

## 2. Where code goes, in this order

1. **Nextflow itself**: channel operators, process directives, `params`,
   config (`ext.args`, `ext.when`, `withName`), `file()`, `error`, `log.warn`.
2. **Groovy's standard library**: `String`, `List` and `Map` methods
   (`tokenize`, `isNumber`, `toInteger`, `collectEntries`, `findAll`),
   `groovy.json.JsonSlurper`.
3. **A function or closure local to the one `.nf` file** that needs it. A
   function a few `.nf` files share can live in a `.nf` file and be included
   (`include { fn } from './functions.nf'`, checked on 25.10.1, also inside a
   process script).
4. **`lib/Utils.groovy`** only for a rule that several modules, subworkflows or
   workflows must apply the same way and that 1-3 cannot express, e.g. the
   placeholder convention, shell quoting, the ZarrSmith provenance environment,
   the CSV-row-then-params setting rule. Say in a comment why it is there.

## 3. Native ways to do common things

| Need | Write | Not |
| --- | --- | --- |
| Read a samplesheet | `channel.fromPath(csv).splitCsv(header: true)`, or `file(csv).splitCsv(header: true)` | a CSV parser in Utils |
| A file must exist | `file(path, checkIfExists: true)` | `new File(path).exists()` + `error` |
| File name parts | `x.name`, `x.baseName`, `x.simpleName`, `x.extension`, `x.parent` | regexes on `toString()` |
| Bare name of an input staged into a folder (`stageAs: 'dir/*'`) | `x.fileName.name` (`x.name` is `dir/file`) | `x.name` |
| No file for an optional input | an `assets/NO_*` placeholder checked with `Utils.isPlaceholder(x)`; for several optional files, `path(xs, arity: '0..*')` given `[]` (checked on 25.10.1: `arity: '0..1'` is refused there) | `x.name.startsWith('NO_')` (breaks with `stageAs`) |
| Pick a branch per item | `branch { ... }`, `filter`, `multiMap` | `if` chains in `map` that return markers |
| Bring results of one item together | `join` (by key), `combine(by: 0)`, `groupTuple` with `groupKey(key, size)` so a group is released as soon as it is complete | `collect()` then searching lists |
| Extra command-line options of a tool | `task.ext.args ?: ''`, set per process in config (`withName`) | new process inputs for each option |
| Skip a process | `task.ext.when` in config, or `filter` the channel before it | an `if` around the whole script |
| Output name | `task.ext.prefix ?: meta.id` | building names in several places |
| Stop with a message | `error "MODULE (${meta.id}): what is wrong and what to do"` | `throw new Exception` |
| A setting from the CSV row, else the run's parameter | `Utils.setting(row, key, params)` (and `intSetting`, `floatSetting`, `boolSetting`) | a closure doing the same in a subworkflow |
| Cellpose-SAM settings of a row (`<prefix>diameter`, `<prefix>channels`, ...) | `Utils.cellposeSettings(row, params, prefix)`, then only the keys that differ (`do_3D` column, halo default) | the ten keys mapped again in each workflow |
| Segment with Cellpose-SAM, whatever the image size | `CELLPOSE_SAM_SEGMENTATION` (one Cellpose job for an image of one tile and one timeframe batch, tiled and merged otherwise); `CELLPOSE_SAM_TWO_PASS` for seed → filter → clean → final | `CELLPOSE_SAM` called directly from a workflow, or a second untiled variant of a workflow |
| A workflow that differs from another by one optional step | one workflow with a column/parameter that switches the step on (`mip` in conv_cellpose, `pixel_size` in organoid_cyte) | a copy of the workflow with the step added |
| Quote a value for the shell | `Utils.shellQuote(value)` | a local `def shellQuote = { ... }` |
| An optional flag | `Utils.optionalCliArg('-lv', value)`; `Utils.optionalCliArg('-ts', value, true)` when the value must stay one shell word (`x=512;y=512`) | local `present`/`optional` closures |
| A Python helper used by the scripts of several modules | a function in ZarrSmith (e.g. `zarrsmith.utils.resize`, `max_plane`, `parse_list`), when it is general image or OME-Zarr code; tool-specific code (e.g. reading an ilastik `.ilp`) stays in the module that runs the tool, imported by each script; then re-pin the environments (`scripts/pin_zarrsmith.py`). One process per module: the Seqera registry accepts "a single process or named workflow" per module, and nf-core one command per module, so modules cannot share a `resources/usr/bin` | a copy in each module, or several processes in one `main.nf` to share scripts |
| A rule used inside one module | a function at the top of its `main.nf` (modules may define functions) | a closure repeated in the process |
| Is an optional value given (not null, not blank) | `Utils.normalizeOptionalText(value)` (Groovy truth: `0` counts as given, unlike `value ?:`) | a local `present` closure |

## 4. What counts as redundant

1. **A closure or function that repeats a Utils function**, often copied from
   another module: a local `def shellQuote = { ... }`, or `present`/`optional`
   closures. Until 2026-12, 20 modules each had their own `shellQuote`; they now
   all call `Utils.shellQuote`. Find new copies with
   `grep -rn "def [a-zA-Z]* = {" modules subworkflows workflows`. A hand-written
   `meta.x != null ? "--flag ${meta.x}" : ""` is `Utils.optionalCliArg` too
   (`grep -rnE '\? "--[a-z_-]+ ' modules`).
2. **Two versions of one rule that behave differently** (the placeholder check
   above). Keep the more complete one, use it everywhere, and say which won.
3. **A Utils function Nextflow or Groovy already provides** (section 3): replace
   its callers, then remove it.
4. **Utils functions without callers** (count them with the command below):
   remove them, after asking the developer, since a workflow on another branch
   may use them. In 2026-12 the MoBIE collection table functions and four
   unused parsers were removed this way.
5. **Helpers with one caller** that only split a short block in two, and thin
   wrappers that only rename a Nextflow or Groovy call.

Count the callers of every Utils function before and after:

```bash
grep -oh "Utils\.[a-zA-Z]*" -r modules subworkflows workflows --include=*.nf | sort | uniq -c | sort -rn
```

The tables above go stale: update them in the same change when
they miss something or name something that moved.

## 5. Apply

- Write the single version, point every caller at it, delete the old copies,
  and grep the old names until nothing is left (`modules`, `subworkflows`,
  `workflows`, `lib`, `tests`, READMEs).
- Keep behaviour the same unless a divergent rule is being unified; then say
  which behaviour won and why.
- Keep the `stub:` block of a module in step with its `script:` block.

## 6. Test the script blocks, not only the stubs

`nf-test` here runs stubs: a stub run executes only the `stub:` block, never the
Groovy at the top of `script:`, where most rules live. The placeholder bug passed
every test for that reason.

- Run the suite: `PATH=~/miniforge3/envs/nf-test/bin:$PATH nf-test test`.
- For a changed `script:` block, also run the real block with a stand-in for the
  tool: a scratch folder (outside the repository) with `lib` linked to
  `nf-modules/lib`, a `main.nf` that includes the module by absolute path and
  feeds it one tuple, and a `bin/<tool>` script that records its arguments and
  creates the expected output; put `bin` on `PATH` with
  `process.beforeScript` in the scratch `nextflow.config`. Check the recorded
  command line, then delete nothing in the repository.
- Never run anything on the cluster or ba-training: give the developer the
  commands, and ask for the output.

## 7. Report

A short list: what was repeated (file:line), what replaced it, what was kept in
Utils and why, and what is left for the developer to decide (e.g. unused
functions). Give test results as numbers ("8 of 8 nf-tests passed").

## Common mistakes

- Adding a Utils function for something a channel operator, a directive,
  `task.ext` or `file()` already does.
- Copying a helper into a module as a closure "to keep the module self-contained".
- Checking only the changed files, so a copy elsewhere goes unnoticed.
- Trusting stub tests for changes to the Groovy in a `script:` block.
- Using a Nextflow feature from memory without checking it on the version the
  runs use.
