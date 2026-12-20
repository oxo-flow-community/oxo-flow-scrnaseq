#!/usr/bin/env python3
"""Validate and resolve a destructive reference-output path under a dedicated root.

Some rules rm -rf their configured reference output before rebuilding it (Cell
Ranger mkref / cellranger-arc mkref). A config value such as '/', '', 'refs',
'refs/..', or an absolute path outside the workflow would delete unrelated
data. This helper fails closed unless the resolved target is a strict child of
<workdir>/refs (the dedicated reference output root) and prints its absolute
resolved path for the rule shell to use.
"""
import argparse
import os
import sys
from pathlib import Path


def resolve_safe_ref_path(raw_path, root_name="refs"):
    if raw_path is None or not raw_path.strip():
        raise ValueError("output path is empty")
    if "\x00" in raw_path:
        raise ValueError("output path contains NUL")
    workdir = Path.cwd().resolve()
    root = (workdir / root_name).resolve()
    if root == workdir or workdir not in root.parents:
        raise ValueError("dedicated output root %r is not under workdir %s" % (root_name, workdir))
    candidate = Path(raw_path)
    if not candidate.is_absolute():
        candidate = workdir / candidate
    resolved = candidate.resolve()
    if resolved == root:
        raise ValueError("output path must name a child of %s, not the root itself" % root_name)
    try:
        rel = resolved.relative_to(root)
    except ValueError:
        raise ValueError(
            "output path %r resolves to %s, outside the dedicated output root %s"
            % (raw_path, resolved, root)
        )
    if not rel.parts:
        raise ValueError("output path has no component under %s" % root_name)
    return resolved


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path", required=True, help="configured output path")
    parser.add_argument("--root", default="refs", help="dedicated output root (default: refs)")
    args = parser.parse_args(argv)
    try:
        resolved = resolve_safe_ref_path(args.path, args.root)
    except Exception as exc:
        print("ERROR: unsafe reference output path: %s" % exc, file=sys.stderr)
        return 1
    print(str(resolved))
    return 0


if __name__ == "__main__":
    sys.exit(main())
