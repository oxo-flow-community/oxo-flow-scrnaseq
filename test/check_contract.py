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
import glob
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
    check(re.search(r"(?m)^command -v %s" % re.escape(binary), shell),
          "%s: guard must be before tool invocation (command -v %s)" % (name, binary))
prop_env = read("envs/proprietary.yaml")
prop_deps = [ln.strip()[2:].strip() for ln in prop_env.splitlines()
             if ln.strip().startswith("- ")]
prop_bad = [d for d in prop_deps
            if re.match(r"^(?:[^:]+::)?(cellranger|cellranger-arc)(?:[=<>]|$)", d)]
check(not prop_bad, "proprietary env must not list cellranger/cellranger-arc as conda packages: %r" % prop_bad)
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
for needle in ('"CELLRANGER_MULTI":', '"CELLRANGER_MKVDJREF":', '"GTF_SOURCE_FIX":',
               'if [ "{config.skip_qcatch}" != "true" ]', "STAR_DETAILS_SKIP"):
    check(needle in versions_shell,
          "collect_versions missing conditional/accurate block: %s" % needle)
check('if [ "{config.aligner}" = "simpleaf" ] || [ "{config.protocol}" = "smartseq" ]' not in versions_shell,
      "collect_versions still suppresses CONCAT_H5AD for simpleaf/smartseq")
check("CONCAT_RAN=0" in versions_shell and 'if [ "{config.gtf_source_fix}" = "true" ]' in versions_shell,
      "collect_versions CONCAT_RAN / GTF_SOURCE_FIX gating missing")

# Blocking review fixes are encoded in the workflow/helpers/docs.
scratch_rules = [
    "simpleaf_quant", "qcatch", "cellranger_multi", "cellranger_count",
    "cellrangerarc_count", "cellrangerarc_mkref", "cellranger_mkvdjref",
    "star_align", "cellbender_removebackground", "multiqc",
]
for name in scratch_rules:
    shell = by_name[name]["shell"]
    check('WORK=$(mktemp -d "$SCRATCH_ROOT/' in shell,
          "%s: missing per-instance mktemp -d under SCRATCH_ROOT" % name)
    check("TMPDIR must be an absolute path" in shell
          and '[ -d "$SCRATCH_ROOT" ]' in shell,
          "%s: missing absolute-TMPDIR fail-closed guard" % name)
    check("trap 'bash \"$CLEANUP_SCRIPT\" \"$WORK\"' EXIT" in shell,
          "%s: missing EXIT trap to cleanup_scratch.sh" % name)
check("--chemistry {config.protocol}" not in by_name["cellranger_count"]["shell"],
      "cellranger_count still passes raw protocol as chemistry")
for proto, chem in (("10XV1", "SC3Pv1"), ("10XV2", "SC3Pv2"),
                    ("10XV3", "SC3Pv3"), ("10XV4", "SC3Pv4")):
    check('%s) CHEM="%s"' % (proto, chem) in by_name["cellranger_count"]["shell"],
          "cellranger_count missing protocol mapping %s -> %s" % (proto, chem))
check('--chemistry "$CHEM"' in by_name["cellranger_count"]["shell"],
      "cellranger_count does not pass mapped $CHEM")
mkgtf_when = by_name["cellranger_mkgtf"].get("when", "")
check("config.build_cellranger_index ||" in mkgtf_when
      and "config.cellranger_multi" in mkgtf_when
      and "config.cellranger_multi_vdj_reference == ''" in mkgtf_when
      and "!config.skip_cellrangermulti_vdjref" in mkgtf_when,
      "cellranger_mkgtf when gate does not cover VDJ reference build: %r" % mkgtf_when)
check("\nexport ALEVIN_FRY_HOME=." not in by_name["simpleaf_quant"]["shell"],
      "simpleaf_quant still uses shared ALEVIN_FRY_HOME=.")
check('export ALEVIN_FRY_HOME="$WORK"' in by_name["simpleaf_quant"]["shell"],
      "simpleaf_quant does not set ALEVIN_FRY_HOME to its per-instance scratch")
check('--output "$WORK/simpleaf_quant"' in by_name["simpleaf_quant"]["shell"],
      "simpleaf_quant output is not inside per-instance scratch")
check('--output "$WORK/qcatch"' in by_name["qcatch"]["shell"],
      "qcatch output is not inside per-instance scratch")
check("cleanup_scratch.sh" in readme and "cleaned explicitly at the end" not in readme,
      "README scratch/trap claim does not match helper-trap implementation")
check("-o simpleaf_index" not in readme and "-o refs/simpleaf_index" in readme,
      "README simpleaf_index -o path does not match the rule")
check("select the whitelist" in readme or "selects the whitelist" in readme,
      "README whitelist wording must describe automatic protocol selection")

cm_shell = by_name["cellranger_multi"]["shell"]
check("{config.transcriptome}" not in by_name["cellranger_multi"]["input"],
      "cellranger_multi still has a static transcriptome input (breaks prebuilt GEX override)")
check('$WORK/fastq_all/gex' in cm_shell and '$WORK/cellranger_multi_config.csv' in cm_shell,
      "cellranger_multi staging/config is not in per-instance scratch")
check("scripts/cellranger_multi_barcodes.py" in cm_shell,
      "cellranger_multi does not use the documented barcode helper")
check("gawk -F," not in cm_shell, "cellranger_multi still uses old gawk barcode parser")
check('if [ -n "{meta.beam_fastq_1}" ] || [ -n "{meta.beam_fastq_2}" ]; then' in cm_shell
      and "BEAM" in cm_shell and "not implemented" in cm_shell,
      "cellranger_multi BEAM/Antigen Capture is not fail-closed")
check("./fastq_all/beam,,Antigen Capture" not in cm_shell,
      "cellranger_multi still emits an Antigen Capture library row")
check("\n        echo\n" not in cm_shell,
      "cellranger_multi config still writes blank separator lines")
count_shell = by_name["cellranger_count"]["shell"]
check('$WORK/fastq_all' in count_shell and '--fastqs "$WORK/fastq_all"' in count_shell
      and '--transcriptome "$TRANS_ABS"' in count_shell,
      "cellranger_count staging/transcriptome is not scratch-scoped/absolute")
check("cleaned explicitly at the end" not in readme and "TMPDIR" in readme
      and "absolute `TMPDIR`" in readme,
      "README does not document the absolute-TMPDIR scratch guard")
check("qcetch" not in readme, "README still has the qcetch typo")
check("glibc 2.28" not in readme and "glibc 2.17" in readme,
      "README glibc version disagrees with envs/README-envs.txt (2.17)")
check("VDJ FASTQs without an override still build" in readme
      and "prebuilt GEX + VDJ FASTQs + `skip=false`" in readme,
      "README does not document the prebuilt-GEX + VDJ build path")
bc_helper = read("scripts/cellranger_multi_barcodes.py")
for needle in ("sample,multiplexed_sample_id,", "description[,cmo_ids]", "sample_id", "cmo_ids", "--require-cmo"):
    check(needle in bc_helper, "barcode helper missing documented schema element: %s" % needle)

kb_shell = by_name["kallistobustools_count"]["shell"]
for needle in ("spliced.mtx", "spliced.barcodes.txt", "spliced.genes.txt",
               "unspliced.mtx", "unspliced.barcodes.txt", "unspliced.genes.txt",
               "cells_x_genes.mature.mtx", "cells_x_genes.nascent.mtx",
               "cells_x_genes.ambiguous.mtx", "cells_x_genes.barcodes.txt",
               "cells_x_genes.genes.txt"):
    check(needle in kb_shell, "kallistobustools_count missing real kb output check: %s" % needle)
check("counts_unfiltered/cells_x_genes.mtx" not in kb_shell
      and "counts_filtered/cells_x_genes.mtx" not in kb_shell,
      "kallistobustools_count still requires fabricated cells_x_genes.mtx")
check("spliced.{mtx,barcodes.txt,genes.txt}" in readme
      and "cells_x_genes.{mature,nascent,ambiguous}.mtx" in readme,
      "README kallisto workflow-specific output names are stale")

star_shell = by_name["star_align"]["shell"]
star_active = "\n".join(ln for ln in star_shell.splitlines()
                        if not ln.lstrip().startswith("#"))
check("'SM:" not in star_active and "'CN:" not in star_active,
      "star_align embeds single quotes inside RG_LINE")
check('run_star --outSAMattrRGline "ID:{sample}" "SM:{sample}"' in star_shell,
      "star_align RG tags are not separate argv tokens")
check('{config.star_index_legacy}' in star_shell,
      "star_align index selection does not gate upgraded index on star_index_legacy")
check("refs/star_index_upgraded" in by_name["star_genomegenerate"]["shell"],
      "star_genomegenerate does not clear stale refs/star_index_upgraded")

arc_mkref = by_name["cellrangerarc_mkref"]["shell"]
check('GENOME_NAME="${DEST##*/}"' in arc_mkref
      and 'genome: ["{}"]' in arc_mkref
      and 'genome: ["refs/' not in arc_mkref
      and "safe_ref_path.py" in arc_mkref,
      "cellrangerarc_mkref genome/safe-path guard wrong")
check("basename" in readme,
      "README does not document plain-name cellrangerarc mkref genome")
check(".oxo-flow-built-reference" in arc_mkref
      and "reusing it as a prebuilt reference" in arc_mkref
      and "refusing to overwrite existing cellrangerarc_reference" in arc_mkref
      and "OLD_DEST=" in arc_mkref
      and 'rm -rf "$DEST"' not in arc_mkref,
      "cellrangerarc_mkref lacks prebuilt-reference reuse/safe replacement")
check("cellrangerarc_mkref-stage" in arc_mkref
      and 'mv -- "$WORK/$GENOME_NAME" "$DEST"' not in arc_mkref
      and "is not marked as workflow-built" in arc_mkref,
      "cellrangerarc_mkref publishes TMPDIR scratch directly or skips the publish-time built-marker re-check")
vdj_shell = by_name["cellranger_mkvdjref"]["shell"]
check('GENOME_NAME="cellranger_vdj_reference"' in vdj_shell
      and '--genome="$GENOME_NAME"' in vdj_shell
      and "--genome=refs/" not in vdj_shell,
      "cellranger_mkvdjref does not pass a plain --genome folder name")


# Scientific-audit contract checks (metadata, STAR Velocyto, reference prep,
# deterministic ordering, destructive-path guards, quoting, effective resources).
concat_src = read("scripts/concat_h5ad.py")
check('replace("_matrix.h5ad", "")' not in concat_src,
      "concat_h5ad still strips only _matrix.h5ad (input_type suffix remains)")
check("sample_from_path" in concat_src and "missing from samplesheet" in concat_src
      and "sorted({" in concat_src,
      "concat_h5ad missing clean sample-id derivation / missing-sample fail-closed / sorted metadata")
kal_src = read("scripts/mtx_to_h5ad_kallisto.py")
check("list(set(" not in kal_src and "sorted(set(" in kal_src,
      "mtx_to_h5ad_kallisto still has nondeterministic list(set(...)) ordering")
star_script = read("scripts/mtx_to_h5ad_star.py")
check('f"velocyto_{input}"' not in star_script and "Velocyto" in star_script
      and "velocyto_%s" in star_script and 'layers[matrix]' in star_script,
      "mtx_to_h5ad_star Velocyto path mapping/layer attachment missing")
check("state_genes = set(adata_state.var_names.astype(str))" in star_script
      and "missing_genes = [g for g in gene_ids if g not in state_genes]" in star_script
      and "if g not in set(adata_state.var_names" not in star_script,
      "mtx_to_h5ad_star rebuilds the feature set per gene (O(G^2) regression)")
filter_src = read("scripts/filter_gtf_for_genes_in_genome.py")
check('"All sequence IDs from GTF: " + ", ".join(sorted(seq_names_in_gtf))' in filter_src
      and 'sorted(seq_names_in_gtf)' in filter_src,
      "filter_gtf logging does not report all sorted GTF sequence IDs")
check("no GTF feature lines matched" in filter_src and "empty" in filter_src.lower()
      and "malformed GTF" in filter_src,
      "filter_gtf does not fail closed on zero-match/empty/malformed inputs")
check('--soloFeatures "{config.star_feature}"' not in star_shell
      and 'read -r -a SOLO_FEATURES <<< "{config.star_feature}"' in star_shell
      and '--soloFeatures "${SOLO_FEATURES[@]}"' in star_shell,
      "star_align does not pass --soloFeatures as separate argv tokens")
check('case "{config.star_feature}" in' in star_shell
      and '"Gene") NEEDS_VELOCYTO=0' in star_shell
      and '"Gene Velocyto") NEEDS_VELOCYTO=1' in star_shell
      and '"Velocyto")' in star_shell
      and "unsupported star_feature value" in star_shell
      and "Gene|GeneFull|Velocyto" not in star_shell,
      "star_align does not restrict star_feature to Gene/Gene Velocyto with fail-closed errors")
check("for f in barcodes.tsv features.tsv ambiguous.mtx spliced.mtx unspliced.mtx" in star_shell
      and '[ -s "$SOLO/Velocyto/$sub/$f" ]' in star_shell
      and "Velocyto output file missing or empty" in star_shell,
      "star_align Velocyto check does not require non-empty output files")
check('"--soloFeatures was split"' not in read("test/run_branches.py")
      and '"GeneFull"' in read("test/run_branches.py")
      and '"Velocyto", "GeneFull", "SJ"' in read("test/run_branches.py")
      and "empty-velocyto" in read("test/stub_tools.py"),
      "STAR unsupported-feature / empty-Velocyto branch tests missing")
check('"--soloFeatures was split"' not in read("test/run_branches.py"),
      "run_branches still asserts the wrong one-token --soloFeatures form")
for g in ("gunzip_fasta", "gunzip_gtf"):
    sh = by_name[g]["shell"]
    check("gzip -t" in sh and '[ -s "$IN" ]' in sh and '[ -s "$TMP_OUT" ]' in sh,
          "%s lacks gzip -t / nonempty input/output fail-closed checks" % g)
check('[ -s "$IN" ]' in by_name["gtf_source_fix"]["shell"]
      and '[ -s "$TMP_OUT" ]' in by_name["gtf_source_fix"]["shell"],
      "gtf_source_fix lacks input/output nonempty guard")
mkr_shell = by_name["cellranger_mkref"]["shell"]
check("safe_ref_path.py" in mkr_shell and '"$TRANS_DEST"' in mkr_shell
      and "rm -rf mkref_cellranger_reference cellranger_reference {config.transcriptome}" not in mkr_shell,
      "cellranger_mkref deletes an unvalidated config.transcriptome path")
check("{config.transcriptome}" not in mkr_shell.split("rm -rf", 1)[1].splitlines()[0],
      "cellranger_mkref rm -rf line still interpolates raw config.transcriptome")
check("SAFE_REF_HELPER" in arc_mkref and ".oxo-flow-built-reference" in arc_mkref
      and 'rm -rf "$DEST"' not in arc_mkref,
      "cellrangerarc_mkref does not safely guard/reuse DEST")
fastqc_shell = by_name["fastqc"]["shell"]
check("{memory}" not in fastqc_shell and "{threads}" not in fastqc_shell
      and "{effective_memory_mb}" in fastqc_shell and "{effective_threads}" in fastqc_shell,
      "fastqc still uses declared resources instead of effective_threads/effective_memory_mb")
check("--nthreads {threads}" not in arc_mkref
      and "--nthreads {effective_threads}" in arc_mkref,
      "cellrangerarc_mkref still uses declared threads")
check("real_scripts_test.py" in read("test/run.sh")
      and "requirements-real.txt" in read(".github/workflows/ci.yml"),
      "real h5ad semantic tests are not wired into run.sh/CI")
check("test_star_velocyto_scale" in read("test/real_scripts_test.py")
      and "n_features = 25000" in read("test/real_scripts_test.py"),
      "25k-feature STAR Velocyto performance regression test missing")
# No bare unquoted placeholder in shell code (workflow_summary is an HTML heredoc).
for name, rule in by_name.items():
    if name == "workflow_summary":
        continue
    for lineno, ln in enumerate(rule.get("shell", "").splitlines(), 1):
        if ln.lstrip().startswith("#"):
            continue
        for m in re.finditer(r"\{(?:config\.[A-Za-z0-9_]+(?:\[[0-9]+\])?|input(?:\[[0-9]+\])?|meta\.[A-Za-z0-9_]+)\}", ln):
            before = ln[:m.start()]
            if len(re.findall(r'(?<!\\)"', before)) % 2 == 0:
                check(False, "%s:%d: unquoted placeholder %s: %s" % (name, lineno, m.group(0), ln.strip()[:120]))
                break

check(meta.get("rating") != "live-verified",
      "metadata.json claims live-verified despite no post-conversion live run")
check("transitive" in toolchain.lower(),
      "metadata installation.toolchain must document full transitive closure pinning")
check("sample,multiplexed_sample_id,description" in readme,
      "README does not document the cellranger multi barcode schema")
check("BEAM" in readme and "not implemented" in readme,
      "README does not document the BEAM fail-closed boundary")

env_files = sorted(glob.glob(os.path.join(ROOT, "envs", "*.yaml")))
for path in env_files:
    text = open(path, encoding="utf-8").read()
    check("# Full transitive closure:" in text,
          "%s: missing full-closure marker" % os.path.basename(path))
    n_pins = sum(1 for ln in text.splitlines()
                 if ln.startswith("  - ") and "::" in ln and "=" in ln)
    check(n_pins >= 10,
          "%s: suspiciously small dependency list (%d pins; not full closure?)" % (
              os.path.basename(path), n_pins))

# Guard against strict-mode-hostile bare `[ ... ] && { ... }` statements.
for name, rule in by_name.items():
    for ln in rule["shell"].splitlines():
        s = ln.strip()
        if s.startswith("#"):
            continue
        if re.search(r"^\s*\[[^\n]*\]\s*&&\s*(\{|[A-Za-z_]+=)", s):
            check(False, "%s: bare '[...] && ...' exits under set -e: %s" % (name, s[:100]))

# Usability/readability + safety guards (PR #23 review).
wf_source = read("main.oxoflow")
readme_flat = " ".join(readme.split())
out_rows = [ln for ln in readme.splitlines() if ln.startswith("| `out_dir` |")]
check(len(out_rows) == 1 and ("ignored" in out_rows[0].lower()
                              or "not ported" in out_rows[0].lower()),
      "README out_dir config row must mark the key ignored/not ported")
check("--arg out_dir=" not in readme,
      "README recipe still passes unwired out_dir")
check("NOT wired" in wf_source and "no-op" in wf_source,
      "main.oxoflow out_dir key must be documented as not wired/no-op")
check("samplesheet column is CONCAT_H5AD metadata only" in wf_source
      and "global --expect-cells" in wf_source,
      "main.oxoflow expected_cells comment contradicts README/metadata")
check("build_cellranger_index=false` + `cellrangerarc_reference=<prebuilt dir>`" in readme_flat
      and "does **not** skip the builder rules" in readme_flat
      and "reuses an existing unmarked reference directory" in readme_flat,
      "README cellrangerarc prebuilt-reference requirements are inaccurate")
check("build_cellranger_index=false" in readme_flat
      and "cellrangerarc_reference" in readme_flat,
      "README omits cellrangerarc prebuilt flag")
check("<sample>.Solo.out/" in readme and "STARsolo `Solo.out/`" not in readme,
      "README star_align outputs row must name <sample>.Solo.out/ per sample")
check("`--expect-cells` (simpleaf, Cell Ranger and cellranger-arc)" in readme
      and "--soloCellFilter" in readme,
      "README expected_cells row must list cellrangerarc among --expect-cells consumers")
check("default-on" in readme_flat.lower()
      and "default-on" in meta.get("description", "").lower(),
      "Seurat/SingleCellExperiment export wording must say default-on")
check("### Outputs and QC" in readme
      and "results/multiqc/multiqc_report.html" in readme
      and "`refs/`" in readme and "`logs/`" in readme,
      "README missing consolidated Outputs and QC map")
check("`[--ref-seq <transcript_fasta> | --fasta" not in readme
      and "[--ref-seq <transcript_fasta> or --fasta" in readme,
      "README SIMPLEAF_INDEX table row still contains a raw pipe")
test_section = readme[readme.index("## Test"):]
check("test/preserve_outputs_test.sh" in test_section
      and test_section.index("test/preserve_outputs_test.sh")
      < test_section.index("test/check_contract.py"),
      "README test section must list the preservation test first")
run_sh = read("test/run.sh")
check("restore_outputs || true" not in run_sh and "restore_rc" in run_sh,
      "test/run.sh masks restore failures or lacks nonzero propagation")
lib_src = read("test/lib_preserve.sh")
check('[ "${#OXO_PRESERVE_PATHS[@]}" -eq 0 ]' in lib_src
      and ".oxo-restore." in lib_src,
      "test/lib_preserve.sh lacks bash-3.2 empty-array guard / staged restore")
check("optional export to Seurat" not in readme
      and "optionally export Seurat/SingleCellExperiment" not in meta.get("description", ""),
      "README/metadata still describe Seurat export as optional")
preserve_test = read("test/preserve_outputs_test.sh")
check("bash test/run.sh" in preserve_test
      and "sub/results" in preserve_test
      and "injected restore mktemp failure" in preserve_test,
      "preservation tests must cover nested paths and actual run.sh restore-failure injection")

if errors:
    for e in errors:
        print("FAIL [contract]: %s" % e, file=sys.stderr)
    sys.exit(1)
print("  contract checks: 46 rules, conda env map, default simpleaf/10XV2, "
      "proprietary guards, metadata/README honesty, 52kb fixture PASS")
