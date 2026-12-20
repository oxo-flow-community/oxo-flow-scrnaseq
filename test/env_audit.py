#!/usr/bin/env python3
"""Offline environment audit for oxo-flow-scrnaseq.

Checks:
  * every rule declares exactly one conda env spec under envs/ and it exists;
  * every envs/*.yaml is referenced by at least one rule (no dead specs);
  * every dependency is an exact conda pin (no ranges, no pip subsections);
  * no rule or workflow text carries a container backend directive;
  * every repo-local helper used by a rule is covered by its env's
    helper-bundle-sha256 comment, and each embedded hash is current.
"""
import glob
import hashlib
import os
import re
import sys
import tomllib

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORKFLOW = os.path.join(ROOT, "main.oxoflow")

HELPER_BUNDLES = {
    "envs/python.yaml": [
        "assets/methods_description_template.yml",
        "scripts/filter_gtf_for_genes_in_genome.py",
    ],
    "envs/scanpy.yaml": [
        "scripts/concat_h5ad.py",
        "scripts/mtx_to_h5ad_cellranger.py",
        "scripts/mtx_to_h5ad_kallisto.py",
        "scripts/mtx_to_h5ad_simpleaf.py",
        "scripts/mtx_to_h5ad_star.py",
    ],
    "envs/anndata.yaml": ["scripts/barcodes.py"],
    "envs/anndatar.yaml": ["scripts/anndatar_convert.R"],
    "envs/multiqc.yaml": ["assets/multiqc_config.yml", "scripts/cleanup_scratch.sh"],
    "envs/proprietary.yaml": [
        "scripts/cellranger_multi_barcodes.py",
        "scripts/cleanup_scratch.sh",
        "scripts/safe_ref_path.py",
    ],
    "envs/simpleaf.yaml": ["scripts/cleanup_scratch.sh"],
    "envs/qcatch.yaml": ["scripts/cleanup_scratch.sh"],
    "envs/star_align.yaml": ["scripts/cleanup_scratch.sh"],
    "envs/cellbender.yaml": ["scripts/cleanup_scratch.sh"],
}

# Shell utilities used by rule shells must be provided by the env, not assumed
# from the host PATH (realpath/mktemp/readlink are coreutils; find is findutils).
REQUIRED_PACKAGES = {
    "envs/fastqc.yaml": ["coreutils"],
    "envs/gawk.yaml": ["coreutils"],
    "envs/gzip.yaml": ["coreutils"],
    "envs/kb-python.yaml": ["coreutils"],
    "envs/multiqc.yaml": ["coreutils"],
    "envs/proprietary.yaml": ["coreutils"],
    "envs/python.yaml": ["coreutils"],
    "envs/qcatch.yaml": ["coreutils"],
    "envs/simpleaf.yaml": ["coreutils"],
    "envs/star_align.yaml": ["coreutils", "findutils"],
    "envs/star_genomegenerate.yaml": ["coreutils"],
    "envs/cellbender.yaml": ["coreutils"],
}

# Exact conda pins only: [channel::]name=version[=build]. Version/build must be
# literal (no * wildcard, no comparator/range, no whitespace/pip).
PIN_RE = re.compile(
    r"^(?:[A-Za-z0-9_.-]+::)?"
    r"[A-Za-z0-9_.-]+="
    r"[0-9][A-Za-z0-9_.+-]*"
    r"(?:=[A-Za-z0-9_.+-]+)?$"
)
errors = []


def fail(msg):
    errors.append(msg)


def parse_env(path):
    channels, deps = [], []
    section = None
    for raw in open(path, encoding="utf-8"):
        line = raw.split("#", 1)[0].rstrip()
        if not line.strip():
            continue
        if not line.startswith(" "):
            if line.startswith("channels:"):
                section = "channels"
            elif line.startswith("dependencies:"):
                section = "dependencies"
            else:
                section = None
            continue
        stripped = line.strip()
        if stripped.startswith("- ") and section in ("channels", "dependencies"):
            item = stripped[2:].strip()
            if section == "channels":
                channels.append(item)
            else:
                deps.append(item)
        elif stripped.startswith("pip:"):
            deps.append("pip:")
    return channels, deps


def bundle_hash(paths):
    digest = hashlib.sha256()
    for rel in sorted(paths):
        data = open(os.path.join(ROOT, rel), "rb").read()
        digest.update(rel.encode("utf-8") + b"\0")
        digest.update(len(data).to_bytes(8, "big"))
        digest.update(data)
    return digest.hexdigest()


if not hasattr(tomllib, "load"):
    sys.exit("env_audit requires Python 3.11+ (tomllib)")

with open(WORKFLOW, "rb") as fh:
    data = tomllib.load(fh)
rules = data.get("rules", [])
if not rules:
    fail("main.oxoflow has no rules")

used_envs = set()
for rule in rules:
    name = rule.get("name", "<unnamed>")
    env = rule.get("environment") or {}
    extra = set(env) - {"conda"}
    if extra:
        fail(f"rule {name}: non-conda environment backend(s): {sorted(extra)}")
    conda = env.get("conda")
    if not conda:
        fail(f"rule {name}: missing conda environment spec")
        continue
    if not isinstance(conda, str) or not conda.startswith("envs/"):
        fail(f"rule {name}: env spec must live under envs/: {conda!r}")
        continue
    spec = os.path.normpath(os.path.join(ROOT, conda))
    if not os.path.isfile(spec):
        fail(f"rule {name}: env spec missing: {conda}")
        continue
    used_envs.add(os.path.relpath(spec, ROOT))

# Container directive sweep (ignore comments and shell comment lines).
for lineno, raw in enumerate(open(WORKFLOW, encoding="utf-8"), 1):
    line = raw.split("#", 1)[0]
    if re.search(r"\b(container|docker|singularity|apptainer)\b", line, re.I):
        fail(f"main.oxoflow:{lineno}: container backend directive remains: {raw.strip()[:120]}")
    if re.search(r"\b(docker|singularity)\s*=", line):
        fail(f"main.oxoflow:{lineno}: container assignment remains: {raw.strip()[:120]}")

env_files = sorted(glob.glob(os.path.join(ROOT, "envs", "*.yaml")))
seen_envs = set()
for path in env_files:
    rel = os.path.relpath(path, ROOT)
    seen_envs.add(rel)
    if rel not in used_envs:
        fail(f"{rel}: env spec is not referenced by any rule")
    channels, deps = parse_env(path)
    if not channels:
        fail(f"{rel}: no conda channels declared")
    if not deps:
        fail(f"{rel}: no dependencies declared")
    for dep in deps:
        if dep == "pip:":
            fail(f"{rel}: pip subsection present; all deps must be exact conda pins")
        elif not PIN_RE.match(dep):
            fail(f"{rel}: dependency is not an exact conda pin: {dep!r}")
    dep_names = {d.split("::")[-1].split("=")[0] for d in deps}
    for pkg in REQUIRED_PACKAGES.get(rel, []):
        if pkg not in dep_names:
            fail(f"{rel}: missing required shell utility package {pkg!r}")
for rel in sorted(used_envs - seen_envs):
    fail(f"{rel}: referenced env spec not found")

# Helper-bundle hash checks: embedded hash must match the current helpers.
covered = set()
for env_rel, helpers in sorted(HELPER_BUNDLES.items()):
    covered.update(helpers)
    for rel in helpers:
        if not os.path.isfile(os.path.join(ROOT, rel)):
            fail(f"{env_rel}: helper file missing: {rel}")
    if not os.path.isfile(os.path.join(ROOT, env_rel)):
        fail(f"{env_rel}: helper-bundle env spec missing")
        continue
    actual = bundle_hash(helpers)
    text = open(os.path.join(ROOT, env_rel), encoding="utf-8").read()
    m = re.search(r"(?m)^# helper-bundle-sha256:\s*([0-9a-f]{64})\s*$", text)
    if not m:
        fail(f"{env_rel}: must embed '# helper-bundle-sha256: <sha256>'")
    elif m.group(1) != actual:
        fail(f"{env_rel}: helper-bundle-sha256 is stale ({m.group(1)} != {actual})")
    if env_rel not in seen_envs:
        fail(f"{env_rel}: helper-bundle mapping references a missing env spec")

all_helpers = set()
for p in glob.glob(os.path.join(ROOT, "scripts", "*")):
    if os.path.isfile(p) and not p.endswith((".pyc",)):
        all_helpers.add(os.path.relpath(p, ROOT))
for p in ("assets/multiqc_config.yml", "assets/methods_description_template.yml"):
    if os.path.isfile(os.path.join(ROOT, p)):
        all_helpers.add(p)
uncovered = all_helpers - covered
if uncovered:
    fail(f"repo helper file(s) not covered by any helper-bundle-sha256 mapping: {sorted(uncovered)}")

if errors:
    for e in errors:
        print(f"FAIL [env_audit]: {e}", file=sys.stderr)
    sys.exit(1)

print(
    f"  env audit: {len(rules)} rules -> {len(env_files)} pinned conda specs; "
    f"{len(HELPER_BUNDLES)} helper-bundle hashes current; no container directives PASS"
)
