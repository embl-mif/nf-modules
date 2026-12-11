#!/usr/bin/env python3
"""Pin the ZarrSmith version of every conda environment of the modules.

    python scripts/pin_zarrsmith.py <commit>            a commit pushed to github.com/embl-mif/zarrsmith
    python scripts/pin_zarrsmith.py --release 0.7.1     back to a release from PyPI
    python scripts/pin_zarrsmith.py --show              what each environment installs now

A commit is installed with pip from GitHub (`zarrsmith[...] @ git+https://...@<commit>`), so it must
be pushed first, and `git` is added to the environment for pip. Give the full commit, or a short one
that the zarrsmith clone next to this repository (--zarrsmith-repo) can expand. Each module keeps its
extras (`readers` for ZARRSMITH_CONVERSION). Nextflow builds a new environment when a file changes, so
a new commit gives new environments and the old ones stay in the conda cache.

Only modules/*/environment.yml files with a `- zarrsmith...` pip line are changed. The images are
switched separately, with --zarrsmith_commit (conf/modules.config).
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
URL = "https://github.com/embl-mif/zarrsmith.git"
# `- zarrsmith[extras]==1.2.3 ...` or `- zarrsmith[extras] @ git+...@<sha> ...`, with its indentation.
PIN = re.compile(r"^(?P<indent>\s*- )zarrsmith(?P<extras>\[[^\]]*\])?\s*(==|@)\s*\S+.*$", re.M)
GIT_LINE = "  - git   # for pip to install ZarrSmith from a commit (scripts/pin_zarrsmith.py)\n"
PIP_LINE = re.compile(r"^  - pip\n", re.M)


def env_files() -> list[Path]:
    return sorted(p for p in (REPO / "modules").glob("*/*/environment.yml") if PIN.search(p.read_text()))


def full_commit(commit: str, zarrsmith_repo: Path) -> str:
    if not re.fullmatch(r"[0-9a-f]{7,40}", commit):
        sys.exit(f"{commit} is not a commit hash (7 to 40 hex digits).")
    if not (zarrsmith_repo / ".git").exists():
        if len(commit) < 40:
            sys.exit(f"No zarrsmith clone at {zarrsmith_repo} to expand {commit}: give the full commit.")
        print(f"No zarrsmith clone at {zarrsmith_repo}: not checking that {commit} is pushed.")
        return commit

    def git(*args: str) -> str:
        return subprocess.run(["git", "-C", str(zarrsmith_repo), *args], capture_output=True, text=True).stdout.strip()

    sha = git("rev-parse", "--verify", "--quiet", f"{commit}^{{commit}}")
    if not sha:
        sys.exit(f"{commit} is not a commit of {zarrsmith_repo} (git fetch there first?).")
    if not git("branch", "-r", "--contains", sha):
        sys.exit(f"{sha[:7]} is not on any branch of origin: push it first (pip installs it from GitHub).")
    return sha


def pin(text: str, spec: str, comment: str, with_git: bool) -> str:
    text = PIN.sub(lambda m: f"{m['indent']}zarrsmith{m['extras'] or ''}{spec}   # {comment}", text)
    text = text.replace(GIT_LINE, "")
    if with_git:
        text = PIP_LINE.sub(lambda m: GIT_LINE + m[0], text, count=1)
    return text


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("commit", nargs="?", help="a ZarrSmith commit pushed to GitHub")
    group.add_argument("--release", help="a ZarrSmith release on PyPI, e.g. 0.7.1")
    group.add_argument("--show", action="store_true", help="print what each environment installs")
    parser.add_argument("--zarrsmith-repo", type=Path, default=REPO.parent / "zarrsmith",
                        help="zarrsmith clone, to expand and check the commit (default: %(default)s)")
    args = parser.parse_args()

    files = env_files()
    if args.show:
        for path in files:
            print(f"{path.relative_to(REPO)}: {PIN.search(path.read_text())[0].strip()}")
        return
    if args.release:
        if not re.fullmatch(r"\d+\.\d+\.\d+\S*", args.release):
            sys.exit(f"{args.release} is not a release version, e.g. 0.7.1.")
        spec, comment, with_git = f"=={args.release}", "release from PyPI", False
    else:
        sha = full_commit(args.commit, args.zarrsmith_repo)
        spec, comment, with_git = f" @ git+{URL}@{sha}", f"commit {sha[:7]}, not a release", True

    changed = 0
    for path in files:
        old = path.read_text()
        new = pin(old, spec, comment, with_git)
        if new != old:
            path.write_text(new)
            changed += 1
    print(f"{changed} of {len(files)} environment files changed: zarrsmith{spec}")


if __name__ == "__main__":
    main()
