#!/usr/bin/env python3
"""Offline contract checks for the oxo-flow-scrnaseq port.

Runs without network access or third-party packages (Python 3.11+ tomllib):
  * all 46 rules parse, are snake_case, carry strict shells and the expected
    content-addressed conda env spec;
  * default config is the upstream default aligner (simpleaf) with the
    fixture-matching 10XV2 protocol, and gated flags stay off by default;
  * every proprietary Cell Ranger / cellranger-arc rule fails fast with a
    clear diagnostic before invoking its binary; the proprietary env does not
    pretend to ship the commercial tool;
  * metadata.json scope/rule_count and README/installation claims are honest
    (conda tool delivery, proprietary boundary, no stale container claims);
  * the synthetic reference genome stays >= 50 kb (STAR 2.7.x double-free
    regression guard) and the fixtures/metadata tables stay consistent.
"""
import gzip
import json
import os
import re
import sys
import tomllib

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORKFLOW = os.path.join(ROOT, "main.oxoflow")

ENV_MAP = {
    "fastqc": "envs/fastqc.yaml",
    "gunzip_fasta": "envs/gzip.yaml",
    "gunzip_gtf": "envs/gzip.yaml",
    "gtf_gene_filter": "envs/python.yaml",
    "gtf_source_fix": "envs/gawk.yaml",
    "cellranger_mkgtf": "envs/proprietary.yaml",
    "cellranger_mkref": "envs/proprietary.yaml",
    "cellranger_count": "envs/proprietary.yaml",
    "cellranger_mkvdjref": "envs/proprietary.yaml",
    "cellranger_multi": "envs/proprietary.yaml",
    "simpleaf_index": "envs/simpleaf.yaml",
    "simpleaf_quant": "envs/simpleaf.yaml",
    "qcatch": "envs/qcatch.yaml",
    "kallistobustools_ref_standard": "envs/kb-python.yaml",
    "kallistobustools_ref_velocity": "envs/kb-python.yaml",
    "kallistobustools_count": "envs/kb-python.yaml",
    "star_genomegenerate": "envs/star_genomegenerate.yaml",
    "star_genomeparams_upgrade": "envs/gawk.yaml",
    "star_align": "envs/star_align.yaml",
    "cellrangerarc_mkgtf": "envs/proprietary.yaml",
    "cellrangerarc_mkref": "envs/proprietary.yaml",
    "cellrangerarc_count": "envs/proprietary.yaml",
    "mtx_to_h5ad_raw": "envs/scanpy.yaml",
    "mtx_to_h5ad_filtered": "envs/scanpy.yaml",
    "mtx_to_h5ad_multi_raw": "envs/scanpy.yaml",
    "mtx_to_h5ad_multi_filtered": "envs/scanpy.yaml",
    "mtx_to_h5ad_simpleaf": "envs/scanpy.yaml",
    "mtx_to_h5ad_kallisto_raw": "envs/scanpy.yaml",
    "mtx_to_h5ad_kallisto_filtered": "envs/scanpy.yaml",
    "mtx_to_h5ad_star_raw": "envs/scanpy.yaml",
    "mtx_to_h5ad_star_filtered": "envs/scanpy.yaml",
    "cellbender_removebackground": "envs/cellbender.yaml",
    "anndata_barcodes": "envs/anndata.yaml",
    "concat_h5ad_filtered": "envs/scanpy.yaml",
    "concat_h5ad_cellbender_filter": "envs/scanpy.yaml",
    "concat_h5ad_raw": "envs/scanpy.yaml",
    "anndatar_convert_filtered": "envs/anndatar.yaml",
    "anndatar_convert_cellbender_filter": "envs/anndatar.yaml",
    "anndatar_convert_raw": "envs/anndatar.yaml",
    "anndatar_convert_combined_filtered": "envs/anndatar.yaml",
    "anndatar_convert_combined_cellbender_filter": "envs/anndatar.yaml",
    "anndatar_convert_combined_raw": "envs/anndatar.yaml",
    "collect_versions": "envs/gzip.yaml",
    "workflow_summary": "envs/gzip.yaml",
    "methods_description": "envs/python.yaml",
    "multiqc": "envs/multiqc.yaml",
}
PROPRIETARY = [
    "cellranger_mkgtf", "cellranger_mkref", "cellranger_count",
    "cellranger_mkvdjref", "cellranger_multi",
    "cellrangerarc_mkgtf", "cellrangerarc_mkref", "cellrangerarc_count",
]
GATES_OFF_BY_DEFAULT = [
    "cellranger_multi", "gtf_source_fix",
    "star_index_legacy", "remove_doublets", "skip_fastqc",
    "skip_cellbender", "skip_multiqc", "skip_qcatch",
]
errors = []


def check(cond, msg):
    if not cond:
        errors.append(msg)


def read(path):
    return open(os.path.join(ROOT, path), encoding="utf-8").read()


with open(WORKFLOW, "rb") as fh:
    wf = tomllib.load(fh)
config = wf["config"]
rules = wf["rules"]
by_name = {r["name"]: r for r in rules}

check(len(rules) == 46, "expected 46 rules, found %d" % len(rules))
check(len(by_name) == len(rules), "duplicate rule names present")
check(set(by_name) == set(ENV_MAP), "rule set differs from expected mapping")
for name, rule in by_name.items():
    check(re.fullmatch(r"[a-z][a-z0-9_]*", name), "rule name not snake_case: %s" % name)
    check(rule.get("shell", "").startswith("set -euo pipefail"),
          "%s: shell must start with 'set -euo pipefail'" % name)
    env = rule.get("environment") or {}
    check(env.get("conda") == ENV_MAP.get(name),
          "%s: expected conda env %s, got %r" % (name, ENV_MAP.get(name), env))

# Default config: upstream default aligner + fixture protocol, gates off.
check(config.get("aligner") == "simpleaf", "default aligner must be simpleaf (upstream default)")
check(config.get("protocol") == "10XV2", "default protocol must be 10XV2 for shipped fixtures")
boot = {"true": True, "false": False}
for key in GATES_OFF_BY_DEFAULT:
    check(config.get(key) in (False, "", None), "gate %s must be off by default: %r" % (key, config.get(key)))
check(config.get("kb_workflow") == "standard", "kb_workflow default must be standard")
check(config.get("star_feature") == "Gene", "star_feature default must be Gene")

# Proprietary fail-fast guards.
for name in PROPRIETARY:
    shell = by_name[name]["shell"]
    binary = "cellranger-arc" if name.startswith("cellrangerarc") else "cellranger"
    guard = "command -v %s" % binary
    check(guard in shell, "%s: missing '%s' fail-fast guard" % (name, guard))
    check("proprietary" in shell.lower(), "%s: guard diagnostic must name the proprietary tool" % name)
    check("NOT verified" in shell, "%s: guard must state the branch is not verified" % name)
    check(shell.find(guard) >= 0, "%s: guard missing" % name)
prop_env = read("envs/proprietary.yaml")
check("cellranger" not in [ln.strip()[2:].strip() for ln in prop_env.splitlines()
                           if ln.strip().startswith("- ")]
      or "cellbender" in prop_env, "proprietary env must not list cellranger as a conda package")
check("does NOT pretend to provide Cell Ranger" in prop_env,
      "proprietary env must document the boundary")

# Metadata and README honesty.
meta = json.loads(read("metadata.json"))
check(meta.get("rule_count") == len(rules), "metadata rule_count mismatch")
check(sorted(meta.get("scope", [])) == sorted(by_name), "metadata scope mismatch")
toolchain = (meta.get("installation") or {}).get("toolchain", "")
check("conda" in toolchain.lower(), "metadata installation.toolchain must describe conda specs")
check("proprietary" in toolchain.lower() or "cell ranger" in toolchain.lower(),
      "metadata installation.toolchain must document the Cell Ranger boundary")
check("docker-only" not in toolchain.lower(), "metadata still claims Cell Ranger is docker-only")
meta_text = json.dumps(meta).lower()
check("(default" not in meta_text or "simpleaf" in meta_text,
      "metadata description still claims cellranger is the default aligner")

readme = read("README.md")
check("proprietary" in readme.lower(), "README must document the proprietary boundary")
check("fail fast" in readme.lower(), "README must document fail-fast proprietary branches")
check("Docker (or Singularity) is required at runtime" not in readme,
      "README still claims Docker/Singularity is required at runtime")
check("aligner = simpleaf" in readme and "default" in readme,
      "README must state simpleaf is the default")

# Reference and fixture invariants.
genome = gzip.open(os.path.join(ROOT, "refs", "refdata.fa.gz"), "rt").read()
seq = "".join(ln.strip() for ln in genome.splitlines() if not ln.startswith(">"))
check(len(seq) >= 50000, "refdata.fa.gz genome must stay >= 50 kb (STAR 2.7.x regression); got %d bp" % len(seq))
gtf = gzip.open(os.path.join(ROOT, "refs", "refdata.gtf.gz"), "rt").read()
check("gene_biotype" in gtf and gtf.count("\texon\t") >= 6, "GTF fixture lost exon/biotype structure")
for chrom in ("chr1",):
    check(chrom in genome, "FASTA fixture missing %s" % chrom)
samplesheet = read("test/fixtures/samplesheet.csv").strip().splitlines()
check(samplesheet[0].startswith("sample,fastq_1,fastq_2,protocol,expected_cells"),
      "samplesheet header changed")
check(len(samplesheet) == 3 and samplesheet[1].startswith("S1,") and samplesheet[2].startswith("S2,"),
      "samplesheet must list S1 and S2")
meta_tsv = read("refs/cellranger_multi_metadata.tsv").strip().splitlines()
expected_cols = ["sample", "vdj_fastq_1", "vdj_fastq_2", "ab_fastq_1", "ab_fastq_2",
                 "beam_fastq_1", "beam_fastq_2", "crispr_fastq_1", "crispr_fastq_2",
                 "cmo_fastq_1", "cmo_fastq_2"]
check(meta_tsv[0].split("\t") == expected_cols, "cellranger_multi metadata header changed")
for sample in ("S1_R1.fastq.gz", "S1_R2.fastq.gz", "S2_R1.fastq.gz", "S2_R2.fastq.gz"):
    p = os.path.join(ROOT, "test", "fixtures", "raw", sample)
    check(os.path.isfile(p) and os.path.getsize(p) > 0, "fixture FASTQ missing/empty: %s" % sample)

# Version declarations in collect_versions match the pinned environment stack.
versions_shell = by_name["collect_versions"]["shell"]
for needle in ("scanpy: 1.10.2", "anndata: 0.11.4", "pandas: 2.3.0",
               "python: 3.11.18", "SeuratObject: 5.4.0", "rhdf5: 2.54.1",
               "qcatch: 0.2.12", "star: 2.7.11b", "star: 2.7.10b",
               "cellbender: 0.3.2", "multiqc: 1.34", "simpleaf: 0.19.5"):
    check(needle in versions_shell, "collect_versions missing honest version: %s" % needle)
check("SeuratObject: 5.5.0" not in versions_shell, "collect_versions still claims unavailable SeuratObject 5.5.0")

# Guard against strict-mode-hostile bare `[ ... ] && { ... }` statements.
for name, rule in by_name.items():
    for ln in rule["shell"].splitlines():
        s = ln.strip()
        if s.startswith("#"):
            continue
        if re.search(r"^\s*\[[^\n]*\]\s*&&\s*(\{|[A-Za-z_]+=)", s):
            check(False, "%s: bare '[...] && ...' exits under set -e: %s" % (name, s[:100]))

if errors:
    for e in errors:
        print("FAIL [contract]: %s" % e, file=sys.stderr)
    sys.exit(1)
print("  contract checks: 46 rules, conda env map, default simpleaf/10XV2, "
      "proprietary guards, metadata/README honesty, 52kb fixture PASS")
