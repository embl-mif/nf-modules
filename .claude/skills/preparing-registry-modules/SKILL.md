---
name: preparing-registry-modules
description: Use when writing a new module in nf-modules, restructuring one, or preparing modules to be published to the Seqera module registry, nf-core/modules or another registry ("make this module registry-ready", "can we publish this", "is this nf-core compliant"). Gives the layout and rules a published module must follow (one process, its own main.nf, meta.yml, README.md, container and environment; no lib/Utils.groovy and no params), what this repository does differently today, and a read-only checker that lists what blocks each module.
---

# Modules ready for a registry

A module published to a registry is downloaded on its own, into someone else's
pipeline. Everything it needs must be inside its folder: the process, its
scripts, its software, its documentation. Anything it borrows from this
repository (`lib/Utils.groovy`, `params.*`, `conf/modules.config`, another
module's scripts) is missing there, and the module breaks.

We plan to publish these modules to the Seqera registry and to others. Write new
modules this way, and move old ones towards it when you touch them.

## 1. Check where a module stands

The checker is read-only and needs only Python:

```bash
python .claude/skills/preparing-registry-modules/scripts/check_registry_ready.py            # every module
python .claude/skills/preparing-registry-modules/scripts/check_registry_ready.py mip filter # some modules
python .claude/skills/preparing-registry-modules/scripts/check_registry_ready.py --summary  # counts
python .claude/skills/preparing-registry-modules/scripts/check_registry_ready.py --blockers # blockers only
```

It reports three kinds of finding:

- `blocker`: the module would not work, or would not be accepted, outside this
  pipeline (no `meta.yml`, several processes, `Utils.` calls, `params.*`, no
  container of its own, includes of local modules).
- `nf-core`: allowed by Seqera but against nf-core's rules (custom `meta` keys,
  no `task.ext.args`, long `script:` blocks without `templates/`).
- `advice`: recommended (`environment.yml`, a `stub:` block, `versions.yml`).

It reads text only. A clean report does not prove the module runs: test it
(section 5).

## 2. The rules

Checked on 2026-12-16 against the Seqera docs
(https://docs.seqera.io/nextflow/modules/developing-modules, `module-registry`,
`reference/cli/module`) and the nf-core module guidelines
(https://nf-co.re/docs/guidelines/components/modules). Read them again before
publishing: both change.

| Rule | Seqera registry | nf-core/modules |
| --- | --- | --- |
| Processes per module | "a single process or named workflow"; any number of functions and types | one command or subcommand (`<tool>` or `<tool>/<subtool>`) |
| Files | `main.nf`, `meta.yml`, `README.md`; optional `resources/`, `templates/` | `main.nf`, `meta.yml`, `environment.yml`, tests; `templates/` for long scripts |
| `meta.yml` | name, version, description, license (SPDX), authors, inputs and outputs | inputs and outputs one-to-one with the process, every tool with its licence |
| Names | lowercase; digits, `.`, `_`, `-`; process name by convention the module name in uppercase | folder `tool/subtool`, process `TOOL_SUBTOOL` |
| Scripts bundled with the module | `resources/usr/bin/` (with Wave, or `nextflow.enable.moduleBinaries` and a shared file system) | not covered; large code should be a packaged tool (Conda/container) |
| Includes | only other registry modules, at exact versions | other nf-core modules |
| Settings | not specified | optional arguments through `task.ext.args`; `meta` holds only `id`, `single_end`, `strandedness` |
| Nextflow | `nextflow module` commands and the registry: 26.04 or later | nf-core tools (`nf-core modules lint`) |

Registries that list workflows rather than modules (WorkflowHub, Dockstore)
take a whole pipeline; a tool registry (bio.tools) describes the tool. Their
requirements were not checked here: read their documentation before submitting.

## 3. Layout of a module

```
modules/local/<name>/
├── main.nf             one process; functions it needs, defined here
├── meta.yml            name, version, description, license, tools, input, output, authors
├── README.md           what it does, inputs, outputs, settings, an example
├── environment.yml     conda environment, pinned
└── resources/usr/bin/  the scripts its process calls, by name (executable)
```

- **One process per module.** Two processes that share a script are two
  modules. Shared Python code goes into ZarrSmith when it is general image or
  OME-Zarr code (`zarrsmith.utils.resize`, `max_plane`, `label_plane`,
  `parse_list`); code specific to one tool stays in the module that runs it
  (e.g. reading an ilastik `.ilp` in `ilastik_zarr.py`), even if a few lines
  repeat in another module.
- **Functions in `main.nf`.** A rule the module needs (quote a value, an
  optional flag) is a function at the top of its `main.nf`, not a call to
  `lib/Utils.groovy`.
- **Software of its own.** A literal, pinned image in `container`, and an
  `environment.yml` next to `main.nf`. Not `params.zarrsmith_container`: the
  pipeline that installs the module has no such parameter.
- **Settings from inputs and `task.ext`.** No `params.*` in the module. For
  nf-core, optional arguments go in `task.ext.args` and `meta` holds only `id`.
- **`meta.yml` in step with `main.nf`.** Every input and output, in order, with
  its type (`map`, `file`, `directory`, `string`) and a description. Bump
  `version` when the inputs, outputs or behaviour change.
- **`stub:` and `versions.yml`.** A stub that creates the outputs, and a
  `versions.yml` with every tool's version.

## 4. What this repository does differently today

Most modules were written for the pipelines in this repository, not for
publishing. Run the checker for the current numbers. On 2026-12-16:

| Finding | Modules | Why it is here |
| --- | --- | --- |
| `Utils.` calls | 25 of 27 | shared rules (`shellQuote`, `optionalCliArg`, `isPlaceholder`, `shellLinkOutput`, `zarrsmithEnv`) live in `lib/Utils.groovy` (see the `checking-redundancy` skill) |
| Custom `meta` keys | 25 | per-row settings of the sample sheet travel in `meta` |
| Container from `params` | 23 | one switch (`--zarrsmith_commit`) for every ZarrSmith image, in `conf/modules.config` |
| `params.*` | 18 | the same, plus `zarrsmith_conda` and `storage_options` |

Moving a module out of these is a design change, not a cleanup. Agree on the
approach before changing many modules. The options for `lib/Utils.groovy` are
(1) copy the few functions each module uses into its `main.nf`, or (2) publish
one small module of functions that the others include at a fixed version. Do
not mix the two.

## 5. Before publishing

1. Run the checker on the module: no `blocker` left.
2. `nextflow lint modules/local/<name>/main.nf` (needs no `lib/` once `Utils` is gone).
3. Run the module's real `script:` block on small data, not only its stub (see
   the `checking-redundancy` skill, section 6), with the container and with the
   conda environment.
4. With Nextflow 26.04 or later: `nextflow module validate` on the module.
5. The developer publishes (`nextflow module publish <namespace>/<name>`): it
   needs a claimed namespace and a registry token, which the agent never
   handles. Do not publish, push or tag yourself.

## Common mistakes

- Several processes in one `main.nf` to share a script: not publishable.
- A module that calls `Utils.` or reads `params.`: works here, breaks when installed elsewhere.
- `container params.x`: the installing pipeline has no `params.x`.
- `meta.yml` inputs that no longer match `main.nf`.
- Moving tool-specific code into ZarrSmith only so two modules can share it.
- Trusting the checker or a stub run as proof that the module works.
