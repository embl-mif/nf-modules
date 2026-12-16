#!/usr/bin/env python3
"""Read-only check of what stops each module of modules/local from being published to a module
registry (the Seqera registry, nf-core/modules). Prints one line per module and finding.

    python .claude/skills/preparing-registry-modules/scripts/check_registry_ready.py            # every module
    python .claude/skills/preparing-registry-modules/scripts/check_registry_ready.py mip filter # some
    python ... --summary                                                                        # counts only

Needs only the Python standard library (and PyYAML, if installed, to parse meta.yml strictly).
"""
from __future__ import annotations

import argparse
import re
import sys
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
MODULES = REPO / "modules" / "local"
META_FIELDS = ("name", "version", "description", "license", "input", "output", "authors")
NF_CORE_META_KEYS = {"id", "single_end", "strandedness"}

# code: (severity, text). blocker = the module would not work, or not be accepted, outside this pipeline;
# nf-core = against nf-core's rules only;
# advice = recommended.
CHECKS = {
    "no-main": ("blocker", "no main.nf"),
    "no-readme": ("blocker", "no README.md"),
    "no-meta": ("blocker", "no meta.yml"),
    "meta-field": ("blocker", "meta.yml lacks a field"),
    "meta-name": ("blocker", "meta.yml name is not the folder name"),
    "processes": ("blocker", "not exactly one process (or named workflow) in main.nf"),
    "utils": ("blocker", "calls lib/Utils.groovy, which belongs to the pipeline, not the module"),
    "params": ("blocker", "reads params.*: a module gets its settings from its inputs and task.ext"),
    "no-container": ("blocker", "no container of its own (a literal image, not a pipeline parameter)"),
    "no-conda": ("advice", "no environment.yml"),
    "no-stub": ("advice", "no stub: block"),
    "no-versions": ("advice", "no versions.yml output"),
    "include-local": ("blocker", "includes a local module"),
    "meta-keys": ("nf-core", "reads custom meta keys (nf-core allows only id, single_end, strandedness)"),
    "no-ext-args": ("nf-core", "no task.ext.args for optional arguments"),
    "long-script": ("nf-core", "script: block over ~20 lines and no templates/ folder"),
}


def processes(src: str) -> list[str]:
    return re.findall(r"^\s*(?:process|workflow)\s+([A-Z][A-Z0-9_]*)\s*\{", src, re.M)


def script_lines(src: str) -> int:
    m = re.search(r"^\s*script:\s*\n(.*?)(?=^\s*(?:stub:|\}\s*$))", src, re.S | re.M)
    return len(m.group(1).strip().splitlines()) if m else 0


def read_meta(path: Path) -> dict:
    text = path.read_text()
    try:
        import yaml
        return yaml.safe_load(text) or {}
    except ImportError:  # top-level keys only
        return {m.group(1): m.group(2).strip() or True for m in re.finditer(r"^(\w+):(.*)$", text, re.M)}


def check(module: Path) -> list[tuple[str, str]]:
    found: list[tuple[str, str]] = []
    main = module / "main.nf"
    if not main.exists():
        return [("no-main", "")]
    src = main.read_text()
    code = "\n".join(line.split("//")[0] for line in src.splitlines())
    if not (module / "README.md").exists():
        found.append(("no-readme", ""))
    meta_path = module / "meta.yml"
    if not meta_path.exists():
        found.append(("no-meta", ""))
    else:
        meta = read_meta(meta_path)
        missing = [k for k in META_FIELDS if not meta.get(k)]
        if missing:
            found.append(("meta-field", ", ".join(missing)))
        if meta.get("name") and str(meta["name"]).strip('"') != module.name:
            found.append(("meta-name", str(meta["name"])))
    names = processes(code)
    if len(names) != 1:
        found.append(("processes", ", ".join(names) or "none"))
    utils = sorted(set(re.findall(r"\bUtils\.(\w+)", code)))
    if utils:
        found.append(("utils", ", ".join(utils)))
    params = sorted(set(re.findall(r"\bparams\.(\w+)", code)))
    if params:
        found.append(("params", ", ".join(params)))
    if not re.search(r"^\s*container\s+[\"']", code, re.M) and not re.search(r"^\s*container\s*\(?.*[\"'][\w.\-/]+:[\w.\-]+[\"']", code, re.M):
        found.append(("no-container", ""))
    if not (module / "environment.yml").exists():
        found.append(("no-conda", ""))
    if not re.search(r"^\s*stub:", code, re.M):
        found.append(("no-stub", ""))
    if "versions.yml" not in code:
        found.append(("no-versions", ""))
    if re.search(r"^\s*include\s*\{.*\}\s*from\s*['\"]\.\.?/", code, re.M):
        found.append(("include-local", ""))
    keys = sorted(set(re.findall(r"\bmeta\.(\w+)", code)) - NF_CORE_META_KEYS)
    if keys:
        found.append(("meta-keys", f"{len(keys)}: " + ", ".join(keys[:6]) + (" ..." if len(keys) > 6 else "")))
    if "task.ext.args" not in code:
        found.append(("no-ext-args", ""))
    if script_lines(code) > 20 and not (module / "templates").exists():
        found.append(("long-script", f"{script_lines(code)} lines"))
    return found


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("modules", nargs="*", help="module folder names (default: every module)")
    ap.add_argument("--summary", action="store_true", help="counts per finding only")
    ap.add_argument("--blockers", action="store_true", help="only the blockers")
    args = ap.parse_args()
    folders = [MODULES / m for m in args.modules] if args.modules else sorted(p for p in MODULES.iterdir() if p.is_dir())
    counts: Counter = Counter()
    ready = []
    for folder in folders:
        findings = [(c, d) for c, d in check(folder) if not args.blockers or CHECKS[c][0] == "blocker"]
        if not any(CHECKS[c][0] == "blocker" for c, _ in findings):
            ready.append(folder.name)
        for code, detail in findings:
            counts[code] += 1
            if not args.summary:
                sev, text = CHECKS[code]
                print(f"{folder.name}: [{sev}] {code}: {text}" + (f" ({detail})" if detail else ""))
    print(f"\n{len(folders)} module(s); without blockers: {len(ready)}" + (f" ({', '.join(ready)})" if ready else ""))
    for code, n in counts.most_common():
        print(f"  {n:3d}  [{CHECKS[code][0]}] {code}: {CHECKS[code][1]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
