#!/usr/bin/env python3
"""Executed branch tests for oxo-flow-scrnaseq using the real engine + stubs.

Each test copies the repository into a temp sandbox, puts deterministic
boundary stubs on PATH (via a fake `conda` wrapper so the real rule shells
and DAG run with --skip-env-setup), executes oxo-flow, and asserts declared
outputs, selected inputs, numeric/format semantics, failure injection, reruns
and stale-artifact handling. Static checks live in test/env_audit.py and
test/check_contract.py; this file is the executed evidence layer.

Stubs replace bioinformatics binaries and heavy Python/R helpers; the stdlib
GTF filter, gawk-based rewrites and inline methods renderer execute for real.
"""
import gzip
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OXO = os.environ.get("OXO", "oxo-flow")
TOOLS = [
    "fastqc", "simpleaf", "qcatch", "kb", "STAR", "samtools", "cellbender",
    "cellranger", "cellranger-arc", "Rscript", "python3", "python",
    "multiqc", "gawk",
]
failures = []


def check(cond, msg):
    if not cond:
        failures.append(msg)
        print("FAIL: %s" % msg)


class Sandbox:
    def __init__(self, name, tools=None, with_proprietary=True):
        self.name = name
        self.dir = Path(tempfile.mkdtemp(prefix="scrnaseq-%s-" % name))
        self.repo = self.dir / "repo"
        shutil.copytree(
            ROOT, self.repo,
            ignore=shutil.ignore_patterns(
                ".git", ".oxo-flow", "results", "logs", "__pycache__",
                ".test-venv", "*.pyc", ".*-tmp.oxoflow"),
        )
        self.bin = self.dir / "bin"
        self.bin.mkdir()
        (self.dir / "control").mkdir()
        (self.dir / "tmp").mkdir()
        shutil.copy(ROOT / "test" / "stub_tools.py", self.bin / "_stub_tools.py")
        py = sys.executable
        tool_list = list(TOOLS if tools is None else tools)
        if not with_proprietary:
            tool_list = [t for t in tool_list if t not in ("cellranger", "cellranger-arc")]
        for tool in tool_list:
            wrapper = self.bin / tool
            wrapper.write_text(
                '#!/bin/sh\nexec "%s" "%s" "%s" "$@"\n'
                % (py, self.bin / "_stub_tools.py", tool))
            wrapper.chmod(0o755)
        # portable realpath for hosts missing GNU coreutils
        (self.bin / "realpath").write_text(
            "#!%s\nimport os, sys\nfor a in sys.argv[1:]:\n    print(os.path.realpath(a))\n" % py)
        (self.bin / "realpath").chmod(0o755)
        (self.bin / "conda").write_text(
            '#!/usr/bin/env bash\n'
            'if [ "${1:-}" = "--version" ]; then echo "conda 26.3.2"; exit 0; fi\n'
            'if [ "${1:-}" = "env" ] && [ "${2:-}" = "list" ]; then exit 0; fi\n'
            'if [ "${1:-}" = "run" ]; then\n'
            '  shift\n'
            '  while [ $# -gt 0 ] && [ "$1" != "bash" ]; do shift; done\n'
            '  [ "${1:-}" = "bash" ] && shift\n'
            '  [ "${1:-}" = "-c" ] && shift\n'
            '  cmd="$1"\n'
            '  export CONDA_PREFIX="%s/.fake-conda-env"\n'
            '  mkdir -p "$CONDA_PREFIX/bin"\n'
            '  exec bash -c "$cmd"\n'
            'fi\n'
            'echo "fake conda: unsupported $*" >&2; exit 2\n'
            % self.dir)
        (self.bin / "conda").chmod(0o755)

    def env(self, env_extra=None):
        e = dict(os.environ)
        e["PATH"] = "%s:%s" % (self.bin, e.get("PATH", ""))
        e["TMPDIR"] = str(self.dir / "tmp")
        # Rule shells do not inherit ambient TMPDIR (engine allowlist); route
        # an absolute scratch dir into them via the engine's tmp_dir knob so
        # scratch/cleanup tests observe the sandbox TMPDIR.
        e["OXO_FLOW_TMPDIR"] = str(self.dir / "tmp")
        e["OXO_FLOW_STRICT_PLACEHOLDERS"] = "1"
        if env_extra:
            for key, value in env_extra.items():
                if value is None:
                    e.pop(key, None)
                else:
                    e[key] = value
        return e

    def engine(self, *args, expect=0, timeout=180, env_extra=None):
        cmd = [OXO] + list(args)
        p = subprocess.run(cmd, cwd=self.repo, env=self.env(env_extra),
                           capture_output=True, text=True, timeout=timeout)
        if expect is not None and p.returncode != expect:
            print("COMMAND FAILED (%s): %s" % (p.returncode, " ".join(cmd)))
            print("--- stderr tail ---")
            print(p.stderr[-4000:])
            print("--- stdout tail ---")
            print(p.stdout[-2000:])
            failures.append("%s: expected exit %s, got %s" % (
                self.name, expect, p.returncode))
        return p

    def run(self, *extra, expect=0, timeout=180, samples="first:1", j=2, env_extra=None):
        args = ["run", "main.oxoflow", "-j", str(j), "--skip-env-setup"]
        if samples:
            args += ["--samples", samples]
        args += list(extra)
        return self.engine(*args, expect=expect, timeout=timeout, env_extra=env_extra)

    def dry_run(self, *extra, expect=0, samples="first:1", json_out=False):
        args = ["dry-run", "main.oxoflow"]
        if json_out:
            args.append("--json")
        if samples:
            args += ["--samples", samples]
        args += list(extra)
        return self.engine(*args, expect=expect)

    def calls(self, tool=None, sub=None):
        path = self.dir / ".stub-calls.log"
        if not path.exists():
            return []
        rows = [json.loads(x) for x in path.read_text().splitlines() if x.strip()]
        if tool:
            rows = [r for r in rows if r["tool"] == tool]
        if sub:
            rows = [r for r in rows if ("sub=" + sub) in r["extra"]]
        return rows

    def clear_calls(self):
        p = self.dir / ".stub-calls.log"
        if p.exists():
            p.unlink()

    def control(self, key):
        (self.dir / "control" / key).write_text("1\n")

    def clear_control(self):
        for p in (self.dir / "control").glob("*"):
            p.unlink()

    def out(self, *parts):
        return self.repo.joinpath("results", *parts)

    def text(self, rel):
        return (self.repo / rel).read_text()

    def cleanup(self):
        if os.environ.get("KEEP_SANDBOX"):
            print("kept sandbox: %s" % self.dir)
        else:
            shutil.rmtree(self.dir, ignore_errors=True)


def plan_has(plan_text, rule, state="run"):
    return any(rule in ln and ("[%s" % state) in ln for ln in plan_text.splitlines())


def flag_tokens(args, flag):
    """Tokens following a multi-value flag up to the next `--` option."""
    if flag not in args:
        return []
    out = []
    for tok in args[args.index(flag) + 1:]:
        if tok.startswith("--"):
            break
        out.append(tok)
    return out


def flag_value(args, flag):
    if flag in args and args.index(flag) + 1 < len(args):
        return args[args.index(flag) + 1]
    for tok in args:
        if tok.startswith(flag + "="):
            return tok.split("=", 1)[1]
    return None


def tmp_leaks(sb, prefixes):
    leaked = []
    for p in (sb.dir / "tmp").iterdir():
        if any(p.name.startswith(pre) for pre in prefixes):
            leaked.append(p.name)
    return sorted(leaked)


def test_default_simpleaf():
    sb = Sandbox("default")
    try:
        p = sb.run(samples=None, timeout=240)  # both samples
        if p.returncode != 0:
            return
        for s in ("S1", "S2"):
            check(sb.out("simpleaf", s, "simpleaf_quant", "af_quant", "alevin", "quants.h5ad").is_file(),
                  "default: missing simpleaf quants for %s" % s)
            check(("r1=%s_R1.fastq.gz" % s) in sb.out(
                "simpleaf", s, "simpleaf_quant", "af_quant", "alevin", "quants.h5ad").read_text(),
                "default: simpleaf quants for %s not sample-correct" % s)
            check(sb.out("simpleaf", s, "qcatch", "%s_qcatch_report.html" % s).is_file(),
                  "default: missing qcatch report for %s" % s)
            check(("results/simpleaf/%s/simpleaf_quant/af_quant" % s) in sb.out(
                "simpleaf", s, "qcatch", "%s_qcatch_report.html" % s).read_text(),
                "default: qcatch report for %s came from another sample" % s)
            check(sb.out("simpleaf", s, "qcatch", "%s_filtered_quants.h5ad" % s).is_file(),
                  "default: missing qcatch h5ad for %s" % s)
            check(sb.out("simpleaf", s, "qcatch", "%s_metrics_summary.csv" % s).is_file(),
                  "default: missing qcatch summary for %s" % s)
            check(sb.out("simpleaf", "mtx_conversions", s, "%s_raw_matrix.h5ad" % s).is_file(),
                  "default: missing simpleaf raw h5ad for %s" % s)
            cb = sb.out("simpleaf", s, "cellbender_removebackground")
            for f in ("%s_filtered.h5" % s, "%s_cell_barcodes.csv" % s, "%s_posterior.h5" % s,
                      "%s_metrics.csv" % s, "%s.pdf" % s, "%s.log" % s):
                check((cb / f).is_file(), "default: missing cellbender output %s/%s" % (s, f))
            check(sb.out("simpleaf", "mtx_conversions", s, "%s_cellbender_filter_matrix.h5ad" % s).is_file(),
                  "default: missing barcode-filtered h5ad for %s" % s)
            check(sb.out("simpleaf", "mtx_conversions", s, "%s_cellbender_filter_matrix.seurat.rds" % s).is_file(),
                  "default: missing anndatar seurat rds for %s" % s)
            check(sb.out("simpleaf", "mtx_conversions", s, "%s_cellbender_filter_matrix.sce.rds" % s).is_file(),
                  "default: missing anndatar sce rds for %s" % s)
            check(sb.out("fastqc", "%s_1_fastqc.html" % s).is_file(), "default: missing fastqc html")
        check(sb.out("simpleaf", "mtx_conversions", "combined_cellbender_filter_matrix.h5ad").is_file(),
              "default: missing combined cellbender h5ad")
        check(sb.out("simpleaf", "mtx_conversions", "combined_cellbender_filter_matrix.seurat.rds").is_file(),
              "default: missing combined anndatar seurat rds")
        check(sb.out("simpleaf", "mtx_conversions", "combined_cellbender_filter_matrix.sce.rds").is_file(),
              "default: missing combined anndatar sce rds")
        check(sb.out("multiqc", "multiqc_report.html").is_file(), "default: missing multiqc report")
        check(sb.out("multiqc", "multiqc_data").is_dir(), "default: missing multiqc_data")
        check(sb.out("multiqc", "multiqc_plots").is_dir(), "default: missing multiqc_plots")
        check((sb.repo / "results/pipeline_info/nf_core_scrnaseq_software_mqc_versions.yml").is_file(),
              "default: missing versions yml")
        vtext = sb.text("results/pipeline_info/nf_core_scrnaseq_software_mqc_versions.yml")
        check('"CONCAT_H5AD":' in vtext and '"QCATCH":' in vtext,
              "collect_versions: default simpleaf missing CONCAT_H5AD/QCATCH: %s" % vtext[:400])
        check((sb.repo / "results/pipeline_info/methods_description_mqc.yaml").is_file(),
              "default: missing methods description yml")
        methods = sb.text("results/pipeline_info/methods_description_mqc.yaml")
        check("${workflow.manifest.version}" not in methods and "1.0.0" in methods,
              "default: methods template placeholders not rendered")
        check("oxo-flow v0.36.1" in methods, "default: methods description engine version not rendered")
        # GTF filter real execution (comment line dropped; 12 feature lines kept)
        gtf = (sb.repo / "refs/refdata_genes.gtf").read_text()
        check(gtf.count("\n") == 12, "default: GTF filter output changed (got %d lines)" % gtf.count("\n"))
        check(gtf.count("\tgene\t") == 3 and gtf.count("\texon\t") == 6,
              "default: GTF filter output lost genes/exons")
        # Stub call assertions: protocol/chemistry/whitelist/threads.
        sf = sb.calls("simpleaf")
        idx_calls = [c for c in sf if "sub=index" in c["extra"]]
        q_calls = [c for c in sf if "sub=quant" in c["extra"]]
        check(len(idx_calls) == 1 and "mode=genome" in idx_calls[0]["extra"],
              "default: simpleaf index not built in genome mode")
        check(len(q_calls) == 2, "default: expected 2 simpleaf quant calls, got %d" % len(q_calls))
        for c in q_calls:
            ex = c["extra"]
            check("chemistry=10xv2 " in ex, "default: simpleaf quant chemistry != 10xv2: %s" % ex)
            check("10x_V2_barcode_whitelist.txt.gz" in ex, "default: simpleaf quant wrong whitelist: %s" % ex)
            check("resolution=cr-like" in ex, "default: simpleaf resolution != cr-like")
            check("t2g=" in ex and ex.split("t2g=", 1)[1].split()[0].endswith(
                "refs/simpleaf_index/ref/t2g_3col.tsv"),
                  "default: simpleaf index t2g not wired: %s" % ex)
            check("index=" in ex and ex.split("index=", 1)[1].split()[0].endswith(
                "refs/simpleaf_index/index"),
                  "default: simpleaf index not wired: %s" % ex)
        qc = sb.calls("qcatch")
        check(len(qc) == 2 and all("chemistry=10X_3p_v2" in c["extra"] for c in qc),
              "default: qcatch chemistry mapping wrong: %r" % [c["extra"] for c in qc])
        check(all("doublets=0" in c["extra"] and "n_partitions=" in c["extra"] for c in qc),
              "default: qcatch defaults wrong: %r" % [c["extra"] for c in qc])
        fq = sb.calls("fastqc")
        check(len(fq) == 2 and all("threads=2 memory=6144" in c["extra"] for c in fq),
              "default: fastqc threads/memory wrong: %r" % [c["extra"] for c in fq])
        cb = sb.calls("cellbender")
        check(len(cb) == 2 and all(c["extra"].startswith("threads=") for c in cb),
              "default: cellbender calls wrong")
        for c in cb:
            thr = int(c["extra"].split("threads=", 1)[1].split()[0])
            check(1 <= thr <= 6, "default: cellbender cpu threads out of range: %d" % thr)
        concat_calls = [c for c in sb.calls("python3") if "script=concat_h5ad.py" in c["extra"]]
        check(len(concat_calls) == 1 and "input_type=cellbender_filter" in concat_calls[0]["extra"],
              "default: expected one cellbender_filter concat call, got %r" %
              [c["extra"] for c in concat_calls])
        check("S1_cellbender_filter_matrix.h5ad" in concat_calls[0]["extra"]
              and "S2_cellbender_filter_matrix.h5ad" in concat_calls[0]["extra"],
              "default: concat inputs do not include both samples")
        rs = sb.calls("Rscript")
        check(len(rs) == 3, "default: expected 3 anndatar conversions (2 samples + combined), got %d" % len(rs))
        mq = sb.calls("multiqc")
        check(len(mq) == 1 and "meta=3" in mq[0]["extra"], "default: multiqc metadata staging wrong")
        staged = int(mq[0]["extra"].split("staged=")[1].split()[0])
        check(staged >= 10, "default: multiqc staged too few inputs: %d" % staged)
        leaks = tmp_leaks(sb, ("simpleaf_quant.", "qcatch.", "star_align.", "cellbender.", "multiqc."))
        check(not leaks, "default: scratch directories leaked after success: %r" % leaks)
        # Rerun with --rerun: idempotent publish, no nested output directories.
        sb.clear_calls()
        p2 = sb.run("--rerun", samples=None, timeout=240)
        if p2.returncode == 0:
            check(sb.out("simpleaf", "S1", "simpleaf_quant", "af_quant", "alevin", "quants.h5ad").is_file(),
                  "rerun: simpleaf output nested/missing")
            check(not sb.out("simpleaf", "S1", "simpleaf_quant", "af_quant", "af_quant").exists(),
                  "rerun: simpleaf quant nested into itself")
            check(sb.out("multiqc", "multiqc_report.html").is_file(), "rerun: multiqc report missing")
            check(not sb.out("multiqc", "multiqc_data", "multiqc_data").exists(),
                  "rerun: multiqc data nested")
            check(len(sb.calls()) > 0, "rerun: --rerun did not execute rules")
            leaks = tmp_leaks(sb, ("simpleaf_quant.", "qcatch.", "star_align.", "cellbender.", "multiqc."))
            check(not leaks, "default rerun: scratch directories leaked: %r" % leaks)
    finally:
        sb.cleanup()


def test_scratch_concurrency():
    # Slow boundary stubs make concurrent instances overlap. A fixed shared
    # scratch/output/config directory races; per-instance mktemp dirs stay
    # isolated and produce sample-correct outputs.
    sb = Sandbox("scratch-conc")
    try:
        (sb.dir / "control" / "slow-simpleaf_quant").write_text("1.0\n")
        (sb.dir / "control" / "slow-qcatch").write_text("1.0\n")
        p = sb.run(samples=None, j=2, timeout=300)
        if p.returncode != 0:
            return
        sfq = [c for c in sb.calls("simpleaf") if "sub=quant" in c["extra"]]
        check(len(sfq) == 2, "concurrency: expected 2 simpleaf quant calls, got %d" % len(sfq))
        sf_outs = [c["args"][c["args"].index("--output") + 1] for c in sfq
                   if "--output" in c["args"]]
        check(len(set(sf_outs)) == 2 and len(set(c["cwd"] for c in sfq)) == 2,
              "concurrency: simpleaf quant instances shared cwd/output: %r" % sf_outs)
        for s in ("S1", "S2"):
            d = sb.out("simpleaf", s, "simpleaf_quant", "af_quant", "alevin", "quants.h5ad")
            check(d.is_file() and ("r1=%s_R1.fastq.gz" % s) in d.read_text(),
                  "concurrency: simpleaf quant for %s wrong/missing" % s)
            check(any(("simpleaf_quant.%s." % s) in o for o in sf_outs),
                  "concurrency: simpleaf quant scratch for %s not per-instance: %r" % (s, sf_outs))
        qc = sb.calls("qcatch")
        check(len(qc) == 2, "concurrency: expected 2 qcatch calls, got %d" % len(qc))
        qc_outs = [c["args"][c["args"].index("--output") + 1] for c in qc
                   if "--output" in c["args"]]
        check(len(set(qc_outs)) == 2 and len(set(c["cwd"] for c in qc)) == 2,
              "concurrency: qcatch instances shared cwd/output: %r" % qc_outs)
        for s in ("S1", "S2"):
            rep = sb.out("simpleaf", s, "qcatch", "%s_qcatch_report.html" % s)
            check(rep.is_file() and ("/results/simpleaf/%s/simpleaf_quant/af_quant" % s) in rep.read_text(),
                  "concurrency: qcatch report for %s came from another sample" % s)
            check(any(("qcatch.%s." % s) in o for o in qc_outs),
                  "concurrency: qcatch scratch for %s not per-instance: %r" % (s, qc_outs))
        leaks = tmp_leaks(sb, ("simpleaf_quant.", "qcatch.", "star_align.", "cellbender.", "multiqc."))
        check(not leaks, "concurrency: scratch leaked: %r" % leaks)
    finally:
        sb.cleanup()

    # cellranger_multi concurrent samples: per-instance config.csv and staging.
    sb = Sandbox("scratch-conc-multi")
    try:
        (sb.dir / "control" / "slow-cellranger_multi").write_text("1.0\n")
        p = sb.run("--arg", "aligner=cellranger", "--arg", "cellranger_multi=true",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true", samples=None, j=2, timeout=300)
        if p.returncode != 0:
            return
        multis = [c for c in sb.calls("cellranger") if "sub=multi" in c["extra"]]
        check(len(multis) == 2, "concurrency: expected 2 cellranger multi calls, got %d" % len(multis))
        csvs = [flag_value(c["args"], "--csv") for c in multis]
        check(len(set(csvs)) == 2 and len(set(c["cwd"] for c in multis)) == 2,
              "concurrency: cellranger multi instances shared cwd/config: %r" % csvs)
        for c in multis:
            ident = c["args"][c["args"].index("--id") + 1]
            check(("%s,./fastq_all/gex,,Gene Expression" % ident) in c["extra"],
                  "concurrency: cellranger multi %s read another sample's config" % ident)
            check(any(("cellranger_multi.%s." % ident) in x for x in csvs),
                  "concurrency: cellranger multi config for %s not per-instance: %r" % (ident, csvs))
        leaks = tmp_leaks(sb, ("cellranger_multi.",))
        check(not leaks, "concurrency: cellranger_multi scratch leaked: %r" % leaks)
    finally:
        sb.cleanup()

    # Failure-path cleanup: EXIT traps must remove scratch when a rule fails.
    sb = Sandbox("scratch-fail-cleanup")
    try:
        sb.control("fail-simpleaf_quant")
        p = sb.run(samples=None, j=2, expect=1)
        check("injected failure" in (p.stdout + p.stderr),
              "failure cleanup: simpleaf failure not surfaced")
        leaks = tmp_leaks(sb, ("simpleaf_quant.", "qcatch.", "star_align.",
                               "cellbender.", "multiqc."))
        check(not leaks, "failure cleanup: simpleaf scratch leaked after failure: %r" % leaks)
    finally:
        sb.cleanup()

    sb = Sandbox("scratch-fail-cleanup-qc")
    try:
        sb.control("fail-qcatch")
        p = sb.run("--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                   "--arg", "skip_cellbender=true", expect=1)
        check("injected failure" in (p.stdout + p.stderr),
              "failure cleanup: qcatch failure not surfaced")
        leaks = tmp_leaks(sb, ("simpleaf_quant.", "qcatch.", "star_align.",
                               "cellbender.", "multiqc."))
        check(not leaks, "failure cleanup: qcatch scratch leaked after failure: %r" % leaks)
    finally:
        sb.cleanup()

    sb = Sandbox("scratch-fail-cleanup-cb")
    try:
        sb.control("fail-cellbender")
        p = sb.run("--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                   "--arg", "skip_qcatch=true", expect=1)
        check("injected failure" in (p.stdout + p.stderr),
              "failure cleanup: cellbender failure not surfaced")
        leaks = tmp_leaks(sb, ("simpleaf_quant.", "qcatch.", "star_align.",
                               "cellbender.", "multiqc."))
        check(not leaks, "failure cleanup: cellbender scratch leaked after failure: %r" % leaks)
    finally:
        sb.cleanup()


def test_scratch_failure_cleanup():
    # Failure-path EXIT-trap cleanup for the remaining scratch rules.
    sb = Sandbox("fail-clean-star")
    try:
        pre = sb.repo / "refs" / "prebuilt_star"
        pre.mkdir(parents=True)
        (pre / "Genome").write_text("STUB\n")
        (sb.repo / "refs" / "refdata_genes.gtf").write_text(
            "chr1\ttest\texon\t1\t4\t.\t+\t.\tgene_id \"g1\";\n")
        sb.control("fail-STAR")
        p = sb.run("--arg", "aligner=star", "--arg", "protocol=10XV2",
                   "--arg", "star_index=refs/prebuilt_star",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true", "-t", "star_align", j=1, expect=1)
        check("injected failure" in (p.stdout + p.stderr),
              "failure cleanup: star_align failure not surfaced")
        leaks = tmp_leaks(sb, ("star_align.",))
        check(not leaks, "failure cleanup: star_align scratch leaked: %r" % leaks)
    finally:
        sb.cleanup()

    sb = Sandbox("fail-clean-arc-mkref")
    try:
        gtf = "chr1\ttest\tgene\t1\t4\t.\t+\t.\tgene_id \"g1\";\n"
        (sb.repo / "refs" / "refdata.fa").write_text(">chr1\nACGTACGT\n")
        (sb.repo / "refs" / "cellrangerarc.filtered.gtf").write_text(gtf)
        sb.control("fail-cellranger-arc")
        p = sb.run("--arg", "aligner=cellrangerarc", "--arg", "protocol=auto",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true", "-t", "cellrangerarc_mkref",
                   j=1, expect=1)
        check("injected failure" in (p.stdout + p.stderr),
              "failure cleanup: cellrangerarc_mkref failure not surfaced")
        leaks = tmp_leaks(sb, ("cellrangerarc_mkref.",))
        check(not leaks, "failure cleanup: cellrangerarc_mkref scratch leaked: %r" % leaks)
    finally:
        sb.cleanup()

    sb = Sandbox("fail-clean-arc-count")
    try:
        raw = sb.repo / "raw"
        for assay, mates in (("gex", ("R1", "R2")), ("atac", ("R1", "R2", "R3"))):
            for mate in mates:
                (raw / ("S1_%s_S1_L001_%s_001.fastq.gz" % (assay, mate))).write_bytes(
                    gzip.compress(b"@r\nACGT\n+\nIIII\n"))
        (sb.repo / "refs" / "cellrangerarc_reference").mkdir(parents=True)
        sb.control("fail-cellranger-arc")
        p = sb.run("--arg", "aligner=cellrangerarc", "--arg", "protocol=auto",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true", "-t", "cellrangerarc_count",
                   j=1, expect=1)
        check("injected failure" in (p.stdout + p.stderr),
              "failure cleanup: cellrangerarc_count failure not surfaced")
        leaks = tmp_leaks(sb, ("cellrangerarc_count.",))
        check(not leaks, "failure cleanup: cellrangerarc_count scratch leaked: %r" % leaks)
    finally:
        sb.cleanup()

    sb = Sandbox("fail-clean-mkvdjref")
    try:
        gtf = "chr1\ttest\tgene\t1\t4\t.\t+\t.\tgene_id \"g1\";\n"
        (sb.repo / "refs" / "refdata.fa").write_text(">chr1\nACGTACGT\n")
        (sb.repo / "refs" / "refdata_genes.filtered.gtf").write_text(gtf)
        sb.control("fail-cellranger")
        p = sb.run("--arg", "aligner=cellranger", "--arg", "cellranger_multi=true",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true", "-t", "cellranger_mkvdjref",
                   j=1, expect=1)
        check("injected failure" in (p.stdout + p.stderr),
              "failure cleanup: cellranger_mkvdjref failure not surfaced")
        leaks = tmp_leaks(sb, ("cellranger_mkvdjref.",))
        check(not leaks, "failure cleanup: cellranger_mkvdjref scratch leaked: %r" % leaks)
    finally:
        sb.cleanup()

    sb = Sandbox("fail-clean-multiqc")
    try:
        d = sb.repo / "results" / "fastqc"
        d.mkdir(parents=True)
        (d / "S1_1_fastqc.html").write_text("<html>stub</html>\n")
        info = sb.repo / "results" / "pipeline_info"
        info.mkdir(parents=True)
        for f in ("nf_core_scrnaseq_software_mqc_versions.yml",
                  "workflow_summary_mqc.yaml", "methods_description_mqc.yaml"):
            (info / f).write_text("stub: 1\n")
        sb.control("fail-multiqc")
        p = sb.run("--arg", "skip_fastqc=true", "--arg", "skip_qcatch=true",
                   "--arg", "skip_cellbender=true", "-t", "multiqc",
                   samples="first:1", j=1, expect=1)
        check("injected failure" in (p.stdout + p.stderr),
              "failure cleanup: multiqc failure not surfaced")
        leaks = tmp_leaks(sb, ("multiqc.",))
        check(not leaks, "failure cleanup: multiqc scratch leaked: %r" % leaks)
    finally:
        sb.cleanup()

    sb = Sandbox("fail-clean-cr-count")
    try:
        (sb.repo / "refs" / "cellranger_reference").mkdir(parents=True)
        sb.control("fail-cellranger")
        p = sb.run("--arg", "aligner=cellranger", "--arg", "protocol=10XV2",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true", "-t", "cellranger_count",
                   j=1, expect=1)
        check("injected failure" in (p.stdout + p.stderr),
              "failure cleanup: cellranger_count failure not surfaced")
        leaks = tmp_leaks(sb, ("cellranger_count.",))
        check(not leaks, "failure cleanup: cellranger_count scratch leaked: %r" % leaks)
    finally:
        sb.cleanup()

    # Relative TMPDIR is rejected fail-closed by every scratch rule before
    # mktemp; no scratch is created and nothing leaks.
    sb = Sandbox("tmpdir-relative")
    try:
        (sb.repo / "rel_tmp").mkdir()
        p = sb.run("--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                   "--arg", "skip_cellbender=true", "--arg", "skip_qcatch=true",
                   samples="first:1", expect=1,
                   env_extra={"TMPDIR": "rel_tmp", "OXO_FLOW_TMPDIR": None,
                              "OXO_FLOW_ENV_PASSTHROUGH": "TMPDIR"})
        out = p.stdout + p.stderr
        check("TMPDIR must be an absolute path" in out,
              "relative TMPDIR: expected fail-closed diagnostic: %s" % out[-800:])
        check(not any((sb.repo / "rel_tmp").iterdir()),
              "relative TMPDIR: scratch created despite guard")
        leaks = tmp_leaks(sb, ("simpleaf_quant.", "qcatch."))
        check(not leaks, "relative TMPDIR: scratch leaked: %r" % leaks)
    finally:
        sb.cleanup()


def test_simpleaf_gates():
    # (a) skip_cellbender=true -> raw chain, 10XV4 mappings, multiqc title
    sb = Sandbox("sf-gates")
    try:
        p = sb.run("--arg", "skip_cellbender=true", "--arg", "multiqc_title=MyReport",
                   "--arg", "expected_cells=500", "--arg", "protocol=10XV4")
        if p.returncode != 0:
            return
        sf = [c for c in sb.calls("simpleaf") if "sub=quant" in c["extra"]]
        check(len(sf) == 1 and "chemistry=10xv4-3p" in sf[0]["extra"],
              "sf10XV4: simpleaf chemistry mapping wrong: %r" % [c["extra"] for c in sf])
        check("10x_V4_barcode_whitelist.txt.gz" in sf[0]["extra"],
              "sf10XV4: wrong whitelist: %s" % sf[0]["extra"])
        qc = sb.calls("qcatch")
        check(len(qc) == 1 and "chemistry=10X_3p_v4" in qc[0]["extra"],
              "sf10XV4: qcatch chemistry wrong: %r" % [c["extra"] for c in qc])
        check(len(sb.calls("cellbender")) == 0, "skip_cellbender: cellbender ran")
        check(sb.out("simpleaf", "mtx_conversions", "combined_raw_matrix.h5ad").is_file(),
              "skip_cellbender: missing combined_raw_matrix.h5ad")
        check(sb.out("simpleaf", "mtx_conversions", "S1", "S1_raw_matrix.seurat.rds").is_file(),
              "skip_cellbender: missing raw anndatar rds")
        check(not sb.out("simpleaf", "mtx_conversions", "combined_cellbender_filter_matrix.h5ad").exists(),
              "skip_cellbender: cellbender combined output unexpectedly present")
        check(not sb.out("simpleaf", "mtx_conversions", "combined_filtered_matrix.h5ad").exists(),
              "simpleaf: filtered concat should not run")
        mq = sb.calls("multiqc")
        check(len(mq) == 1 and "title=MyReport" in mq[0]["extra"],
              "multiqc title not passed: %r" % [c["extra"] for c in mq])
    finally:
        sb.cleanup()

    # (b) qcatch flags, 10XV1 (no qcatch chemistry), skip_fastqc, skip_multiqc
    sb = Sandbox("sf-qcatch-flags")
    try:
        p = sb.run("--arg", "remove_doublets=true", "--arg", "qcatch_n_partitions=4",
                   "--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                   "--arg", "skip_cellbender=true", "--arg", "protocol=10XV1")
        if p.returncode != 0:
            return
        qc = sb.calls("qcatch")
        check(len(qc) == 1 and "chemistry= " in qc[0]["extra"] + " "
              and "n_partitions=4" in qc[0]["extra"] and "doublets=1" in qc[0]["extra"],
              "qcatch flags wrong: %r" % [c["extra"] for c in qc])
        sf = [c for c in sb.calls("simpleaf") if "sub=quant" in c["extra"]]
        check(len(sf) == 1 and "chemistry=10xv1" in sf[0]["extra"]
              and "10x_V1_barcode_whitelist.txt.gz" in sf[0]["extra"],
              "10XV1 simpleaf mapping wrong: %r" % [c["extra"] for c in sf])
        check(len(sb.calls("fastqc")) == 0, "skip_fastqc: fastqc ran")
        check(len(sb.calls("multiqc")) == 0 and not sb.out("multiqc", "multiqc_report.html").exists(),
              "skip_multiqc: multiqc ran")
    finally:
        sb.cleanup()

    # (c) simpleaf dropseq: no whitelist, raw-only conversion chain
    sb = Sandbox("sf-dropseq")
    try:
        p = sb.run("--arg", "protocol=dropseq", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true", "--arg", "skip_cellbender=true")
        if p.returncode != 0:
            return
        sf = [c for c in sb.calls("simpleaf") if "sub=quant" in c["extra"]]
        check(len(sf) == 1 and "chemistry=dropseq" in sf[0]["extra"]
              and "pl= " in sf[0]["extra"] + " ",
              "dropseq simpleaf quant wrong: %r" % [c["extra"] for c in sf])
        qc = sb.calls("qcatch")
        check(len(qc) == 1 and "chemistry= " in qc[0]["extra"] + " ",
              "dropseq qcatch chemistry should be empty: %r" % [c["extra"] for c in qc])
        check(sb.out("simpleaf", "mtx_conversions", "S1", "S1_raw_matrix.h5ad").is_file(),
              "dropseq: raw h5ad missing")
        check(not sb.out("simpleaf", "mtx_conversions", "combined_filtered_matrix.h5ad").exists(),
              "dropseq: filtered concat should not run")
    finally:
        sb.cleanup()

    # (d) simpleaf protocol=auto fails fast
    sb = Sandbox("sf-auto")
    try:
        p = sb.run("--arg", "protocol=auto", expect=1)
        out = p.stdout + p.stderr
        check("Only cellranger supports protocol = 'auto'" in out,
              "protocol=auto: expected upstream guard diagnostic")
        check(not sb.out("simpleaf", "S1", "simpleaf_quant", "af_quant").exists(),
              "protocol=auto: produced quant output despite failure")
    finally:
        sb.cleanup()

    # (e) prebuilt simpleaf index skips build; missing index fails fast
    sb = Sandbox("sf-prebuilt")
    try:
        pre = sb.repo / "refs" / "prebuilt_index"
        (pre / "index").mkdir(parents=True)
        (pre / "ref").mkdir(parents=True)
        (pre / "index" / "piscem_idx.ectab").write_text("x\n")
        (pre / "ref" / "t2g_3col.tsv").write_text("gene1.1\tgene1\tgene1\n")
        p = sb.run("--arg", "simpleaf_index=refs/prebuilt_index", "--arg", "skip_cellbender=true",
                   "--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                   "--arg", "skip_qcatch=true")
        if p.returncode != 0:
            return
        sf = sb.calls("simpleaf")
        check(not any("sub=index" in c["extra"] for c in sf),
              "prebuilt simpleaf: index build rule ran")
        sfq = [c for c in sf if "sub=quant" in c["extra"]]
        check(len(sfq) == 1 and "index=" in sfq[0]["extra"]
              and sfq[0]["extra"].split("index=", 1)[1].split()[0].endswith("refs/prebuilt_index"),
              "prebuilt simpleaf: quant did not use prebuilt index: %r" % [c["extra"] for c in sfq])
        vtext = sb.text("results/pipeline_info/nf_core_scrnaseq_software_mqc_versions.yml")
        check('"SIMPLEAF_INDEX":' not in vtext and '"SIMPLEAF_QUANT":' in vtext,
              "collect_versions: prebuilt simpleaf index still reported")
        check('"QCATCH":' not in vtext,
              "collect_versions: QCATCH reported despite skip_qcatch=true")
    finally:
        sb.cleanup()

    sb = Sandbox("sf-missing-index")
    try:
        p = sb.run("--arg", "simpleaf_index=refs/missing_index", "--arg", "skip_cellbender=true",
                   "--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                   "--arg", "skip_qcatch=true", "-t", "simpleaf_quant", expect=1)
        check("simpleaf index not found: refs/missing_index" in (p.stdout + p.stderr),
              "missing simpleaf index: expected fail-fast diagnostic")
    finally:
        sb.cleanup()

    # (f) transcript_fasta + txp2gene index branch and missing-txp2gene guard
    sb = Sandbox("sf-transcript")
    try:
        (sb.repo / "refs" / "transcripts.fa").write_text(">gene1.1\nACGTACGT\n")
        (sb.repo / "refs" / "txp2gene.tsv").write_text("gene1.1\tgene1\tgene1\n")
        p = sb.run("--arg", "transcript_fasta=refs/transcripts.fa",
                   "--arg", "txp2gene=refs/txp2gene.tsv", "--arg", "skip_cellbender=true",
                   "--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                   "--arg", "skip_qcatch=true")
        if p.returncode != 0:
            return
        idx = [c for c in sb.calls("simpleaf") if "sub=index" in c["extra"]]
        check(len(idx) == 1 and "mode=transcript" in idx[0]["extra"],
              "transcript_fasta: index not built in transcript mode: %r" % [c["extra"] for c in idx])
        sfq = [c for c in sb.calls("simpleaf") if "sub=quant" in c["extra"]]
        check(len(sfq) == 1 and "t2g=" in sfq[0]["extra"]
              and sfq[0]["extra"].split("t2g=", 1)[1].split()[0].endswith("refs/txp2gene.tsv"),
              "transcript_fasta: txp2gene override not passed: %r" % [c["extra"] for c in sfq])
    finally:
        sb.cleanup()

    sb = Sandbox("sf-transcript-missing-t2g")
    try:
        (sb.repo / "refs" / "transcripts.fa").write_text(">gene1.1\nACGTACGT\n")
        p = sb.run("--arg", "transcript_fasta=refs/transcripts.fa",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true", "--arg", "skip_qcatch=true",
                   "-t", "simpleaf_index", expect=1)
        check("txp2gene file is required when using transcript_fasta" in (p.stdout + p.stderr),
              "transcript_fasta without txp2gene: expected fail-fast diagnostic")
    finally:
        sb.cleanup()

    # (g) gtf_source_fix gated branch rewrites source-field spaces with gawk
    sb = Sandbox("gtf-source-fix")
    try:
        src = gzip.open(sb.repo / "refs" / "refdata.gtf.gz", "rt").read().replace("\ttest\t", "\tmy source\t")
        (sb.repo / "refs" / "refdata.gtf.gz").write_bytes(gzip.compress(src.encode()))
        p = sb.run("--arg", "gtf_source_fix=true",
                   "--arg", "gtf_mkgtf_input=refs/refdata_genes.source_fixed.gtf",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true", "--arg", "skip_qcatch=true")
        if p.returncode != 0:
            return
        fixed = sb.text("refs/refdata_genes.source_fixed.gtf")
        check("my_source" in fixed and "my source" not in fixed,
              "gtf_source_fix: source field spaces not rewritten")
        check(len(sb.calls("gawk")) >= 1, "gtf_source_fix: gawk not invoked")
        vtext = sb.text("results/pipeline_info/nf_core_scrnaseq_software_mqc_versions.yml")
        check('"GTF_SOURCE_FIX":' in vtext and "gawk: 5.3.1" in vtext,
              "collect_versions: gtf_source_fix=true did not emit GTF_SOURCE_FIX")
    finally:
        sb.cleanup()


def test_kallisto_branches():
    common = ["--arg", "aligner=kallisto", "--arg", "skip_fastqc=true",
              "--arg", "skip_multiqc=true"]
    # standard workflow: ref + count + both filtered/raw conversions
    sb = Sandbox("kb-standard")
    try:
        p = sb.run(*common, "--arg", "protocol=10XV2", "--arg", "skip_cellbender=true")
        if p.returncode != 0:
            return
        refs = sb.calls("kb", sub="ref")
        counts = sb.calls("kb", sub="count")
        check(len(refs) == 1 and "workflow=standard" in refs[0]["extra"]
              and "kb_ref_out.idx" in refs[0]["extra"] and "intron" not in refs[0]["extra"],
              "kb standard: ref call wrong: %r" % [c["extra"] for c in refs])
        check(len(counts) == 1 and all(x in counts[0]["extra"] for x in
              ("workflow=standard", "tech=10XV2", "reads=S1_R1.fastq.gz,S1_R2.fastq.gz")),
              "kb standard: count call wrong: %r" % [c["extra"] for c in counts])
        import re
        m = re.search(r"mem=(\d+)G", counts[0]["extra"])
        check(bool(m) and int(m.group(1)) >= 1, "kb standard: memory flag missing/invalid")
        check("c1= c2=" in counts[0]["extra"], "kb standard: unexpected t2c maps")
        kb_mtx = [c for c in sb.calls("python3") if "script=mtx_to_h5ad_kallisto.py" in c["extra"]]
        check(len(kb_mtx) == 2 and all("workflow=standard" in c["extra"] for c in kb_mtx),
              "kb standard: expected raw+filtered kallisto conversions, got %r" %
              [c["extra"] for c in kb_mtx])
        check(any("counts_unfiltered" in c["extra"] for c in kb_mtx)
              and any("counts_filtered" in c["extra"] for c in kb_mtx),
              "kb standard: conversion inputs wrong")
        check(sb.out("kallisto", "S1.count", "counts_unfiltered", "cells_x_genes.mtx").is_file(),
              "kb standard: count output missing")
        vtext = sb.text("results/pipeline_info/nf_core_scrnaseq_software_mqc_versions.yml")
        check('"CONCAT_H5AD":' in vtext,
              "collect_versions: kallisto standard omitted CONCAT_H5AD")
        check(sb.out("kallisto", "mtx_conversions", "S1", "S1_filtered_matrix.h5ad").is_file(),
              "kb standard: filtered h5ad missing")
        check(sb.out("kallisto", "mtx_conversions", "S1", "S1_filtered_matrix.seurat.rds").is_file(),
              "kb standard: filtered anndatar rds missing")
        check(sb.out("kallisto", "mtx_conversions", "combined_raw_matrix.h5ad").is_file()
              and sb.out("kallisto", "mtx_conversions", "combined_filtered_matrix.h5ad").is_file(),
              "kb standard: combined raw/filtered h5ads missing")
        sb.clear_calls()
        p2 = sb.run(*common, "--arg", "protocol=10XV2", "--arg", "skip_cellbender=true", "--rerun")
        if p2.returncode == 0:
            check(sb.out("kallisto", "S1.count", "counts_unfiltered", "cells_x_genes.mtx").is_file(),
                  "kb rerun: output missing")
            check(not sb.out("kallisto", "S1.count", "S1.count").exists(),
                  "kb rerun: count dir nested into itself")
            check(len(sb.calls("kb", sub="count")) == 1, "kb rerun: --rerun did not execute kb count")
    finally:
        sb.cleanup()

    # lamanno workflow
    sb = Sandbox("kb-lamanno")
    try:
        p = sb.run(*common, "--arg", "protocol=10XV2", "--arg", "skip_cellbender=true",
                   "--arg", "kb_workflow=lamanno")
        if p.returncode != 0:
            return
        refs = sb.calls("kb", sub="ref")
        counts = sb.calls("kb", sub="count")
        check(len(refs) == 1 and "workflow=lamanno" in refs[0]["extra"]
              and "intron.fa" in refs[0]["extra"] and "cdna_t2c.txt" in refs[0]["extra"]
              and "intron_t2c.txt" in refs[0]["extra"],
              "kb lamanno: velocity ref call wrong: %r" % [c["extra"] for c in refs])
        check(len(counts) == 1 and "workflow=lamanno" in counts[0]["extra"]
              and "c1=refs/kallisto/cdna_t2c.txt" in counts[0]["extra"]
              and "c2=refs/kallisto/intron_t2c.txt" in counts[0]["extra"],
              "kb lamanno: count t2c wiring wrong: %r" % [c["extra"] for c in counts])
        kb_mtx = [c for c in sb.calls("python3") if "script=mtx_to_h5ad_kallisto.py" in c["extra"]]
        check(len(kb_mtx) == 2 and all("workflow=lamanno" in c["extra"] for c in kb_mtx),
              "kb lamanno: conversion workflow wrong")
        for kind in ("counts_unfiltered", "counts_filtered"):
            d = sb.out("kallisto", "S1.count", kind)
            check((d / "spliced.mtx").is_file() and (d / "unspliced.mtx").is_file(),
                  "kb lamanno: real spliced/unspliced matrices missing in %s" % kind)
            check(not (d / "cells_x_genes.mtx").exists(),
                  "kb lamanno: fabricated cells_x_genes.mtx present in %s" % kind)
    finally:
        sb.cleanup()

    # nac workflow with t1c/t2c overrides
    sb = Sandbox("kb-nac")
    try:
        (sb.repo / "refs" / "custom_t1c.txt").write_text("tx1\tspliced\n")
        (sb.repo / "refs" / "custom_t2c.txt").write_text("tx1\tintron\n")
        p = sb.run(*common, "--arg", "protocol=10XV2", "--arg", "skip_cellbender=true",
                   "--arg", "kb_workflow=nac", "--arg", "kb_t1c=refs/custom_t1c.txt",
                   "--arg", "kb_t2c=refs/custom_t2c.txt")
        if p.returncode != 0:
            return
        counts = sb.calls("kb", sub="count")
        check(len(counts) == 1 and "workflow=nac" in counts[0]["extra"]
              and "c1=refs/custom_t1c.txt" in counts[0]["extra"]
              and "c2=refs/custom_t2c.txt" in counts[0]["extra"],
              "kb nac overrides wrong: %r" % [c["extra"] for c in counts])
        kb_mtx = [c for c in sb.calls("python3") if "script=mtx_to_h5ad_kallisto.py" in c["extra"]]
        check(len(kb_mtx) == 2 and all("workflow=nac" in c["extra"] for c in kb_mtx),
              "kb nac: conversion workflow wrong")
        for kind in ("counts_unfiltered", "counts_filtered"):
            d = sb.out("kallisto", "S1.count", kind)
            for part in ("mature", "nascent", "ambiguous"):
                check((d / ("cells_x_genes.%s.mtx" % part)).is_file(),
                      "kb nac: cells_x_genes.%s.mtx missing in %s" % (part, kind))
            check((d / "cells_x_genes.barcodes.txt").is_file()
                  and (d / "cells_x_genes.genes.txt").is_file(),
                  "kb nac: barcodes/genes missing in %s" % kind)
            check(not (d / "cells_x_genes.mtx").exists(),
                  "kb nac: fabricated plain cells_x_genes.mtx present in %s" % kind)
    finally:
        sb.cleanup()

    # smartseq protocol gating: no filtered conversion chain
    sb = Sandbox("kb-smartseq")
    try:
        p = sb.run(*common, "--arg", "protocol=smartseq", "--arg", "skip_cellbender=true")
        if p.returncode != 0:
            return
        counts = sb.calls("kb", sub="count")
        check(len(counts) == 1 and "tech=SMARTSEQ" in counts[0]["extra"],
              "kb smartseq: tech mapping wrong")
        kb_mtx = [c for c in sb.calls("python3") if "script=mtx_to_h5ad_kallisto.py" in c["extra"]]
        check(len(kb_mtx) == 1 and "counts_unfiltered" in kb_mtx[0]["extra"],
              "kb smartseq: expected only raw conversion, got %r" % [c["extra"] for c in kb_mtx])
        check(sb.out("kallisto", "mtx_conversions", "combined_raw_matrix.h5ad").is_file(),
              "kb smartseq: combined raw missing")
        check(not sb.out("kallisto", "mtx_conversions", "combined_filtered_matrix.h5ad").exists(),
              "kb smartseq: filtered concat should not run")
    finally:
        sb.cleanup()

    # protocol=auto guard
    sb = Sandbox("kb-auto")
    try:
        p = sb.run(*common, "--arg", "protocol=auto", "--arg", "skip_cellbender=true", expect=1)
        check("Only cellranger supports protocol = 'auto'" in (p.stdout + p.stderr),
              "kb auto: expected upstream guard diagnostic")
    finally:
        sb.cleanup()

    # fresh sandbox failure injection + recovery rerun
    sb = Sandbox("kb-fail")
    try:
        sb.control("fail-kb_count")
        p = sb.run(*common, "--arg", "protocol=10XV2", "--arg", "skip_cellbender=true", expect=1)
        check("injected failure" in (p.stdout + p.stderr), "kb failure: injected failure not surfaced")
        check(not sb.out("kallisto", "S1.count", "counts_unfiltered", "cells_x_genes.mtx").exists(),
              "kb failure: output present after failed run")
        sb.clear_control()
        p2 = sb.run(*common, "--arg", "protocol=10XV2", "--arg", "skip_cellbender=true")
        if p2.returncode == 0:
            check(sb.out("kallisto", "S1.count", "counts_unfiltered", "cells_x_genes.mtx").is_file(),
                  "kb failure recovery: output missing")
    finally:
        sb.cleanup()


def test_star_branches():
    common = ["--arg", "aligner=star", "--arg", "skip_cellbender=true",
              "--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true"]
    # default STARsolo 10XV2 branch
    sb = Sandbox("star-default")
    try:
        p = sb.run(*common, "--arg", "protocol=10XV2")
        if p.returncode != 0:
            return
        sam = sb.calls("samtools")
        check(len(sam) == 1 and "sub=faidx" in sam[0]["extra"], "star: samtools faidx not called")
        stars = sb.calls("STAR")
        gg = [c for c in stars if "sub=genomeGenerate" in c["extra"]]
        al = [c for c in stars if "sub=align" in c["extra"]]
        check(len(gg) == 1 and "sa_nbases=6" in gg[0]["extra"]
              and "gtf=refs/refdata_genes.gtf" in gg[0]["extra"],
              "star: genomeGenerate args wrong: %r" % [c["extra"] for c in gg])
        if not al:
            check(False, "star: STAR align not called")
            return
        ex = al[0]["extra"]
        rg_tokens = flag_tokens(al[0]["args"], "--outSAMattrRGline")
        check(rg_tokens == ["ID:S1", "SM:S1"],
              "star RG: expected exact argv tokens ['ID:S1','SM:S1'], got %r" % rg_tokens)
        feat_tokens = flag_tokens(al[0]["args"], "--soloFeatures")
        check(feat_tokens == ["Gene"],
              "star default: expected --soloFeatures token ['Gene'], got %r" % feat_tokens)
        check(not any(("'" in a or '"' in a) for a in al[0]["args"]),
              "star RG: literal quote reached STAR argv: %r" % al[0]["args"])
        for needle in ("sub=align", "refs/star_index/star",
                       "soloType=CB_UMI_Simple", "soloFeatures=Gene", "UMIlen=10",
                       "whitelist=", "whitelist_10XV2.txt", "refs/refdata_genes.gtf",
                       "SM:S1", "threads="):
            check(needle in ex, "star align: missing %r in %s" % (needle, ex))
        check("S1_R2.fastq.gz" in ex and "S1_R1.fastq.gz" in ex
              and ex.index("S1_R2.fastq.gz") < ex.index("S1_R1.fastq.gz"),
              "star align: reverse-first read order wrong: %s" % ex)
        check("CN:" not in ex, "star align: unexpected CN tag without seq_center")
        check("cellFilter= " in ex, "star align: unexpected cell filter without expected_cells")
        check(not ex.split("whitelist=", 1)[1].startswith("None"),
              "star align: whitelist unexpectedly None for 10XV2")
        check(sb.out("star", "S1", "S1.Solo.out", "Gene", "raw", "matrix.mtx.gz").is_file(),
              "star: Solo.out Gene/raw matrix not gzipped/published")
        check(not sb.out("star", "S1", "S1.Solo.out", "Velocyto").exists(),
              "star default: stub fabricated a Velocyto directory")
        check(sb.out("star", "S1", "S1.Solo.out", "Gene", "raw", "barcodes.tsv.gz").is_file(),
              "star: Solo.out barcodes not gzipped")
        check(sb.out("star", "S1", "S1.Log.final.out").is_file(), "star: Log.final.out missing")
        check(sb.out("star", "S1", "S1.Aligned.sortedByCoord.out.bam").is_file(),
              "star: BAM should be published when save_align_intermeds=true")
        st_mtx = [c for c in sb.calls("python3") if "script=mtx_to_h5ad_star.py" in c["extra"]]
        check(len(st_mtx) == 2, "star: expected raw+filtered STAR conversions, got %d" % len(st_mtx))
        check(any(c["extra"].endswith("input=" + str(sb.repo / "results/star/S1/S1.Solo.out/Gene/raw"))
                  or "Gene/raw" in c["extra"] for c in st_mtx),
              "star: raw conversion input not Gene/raw: %r" % [c["extra"] for c in st_mtx])
        check(sb.out("star", "mtx_conversions", "S1", "S1_raw_matrix.h5ad").is_file(),
              "star: raw h5ad missing")
        check(sb.out("star", "mtx_conversions", "S1", "S1_filtered_matrix.seurat.rds").is_file(),
              "star: filtered anndatar rds missing")
        # rerun: no nested Solo.out / stale logs
        sb.clear_calls()
        p2 = sb.run(*common, "--arg", "protocol=10XV2", "--rerun")
        if p2.returncode == 0:
            check(sb.out("star", "S1", "S1.Solo.out", "Gene", "raw", "matrix.mtx.gz").is_file(),
                  "star rerun: output missing")
            check(not sb.out("star", "S1", "S1.Solo.out", "S1.Solo.out").exists(),
                  "star rerun: Solo.out nested into itself")
            check(len(sb.calls("STAR")) == 2, "star rerun: --rerun did not re-execute STAR")
    finally:
        sb.cleanup()

    # gated option run: dropseq (no whitelist), seq_center, expected_cells,
    # star_ignore_sjdbgtf, save_align_intermeds=false
    sb = Sandbox("star-options")
    try:
        p = sb.run(*common, "--arg", "protocol=dropseq", "--arg", "seq_center=MyCenter",
                   "--arg", "expected_cells=500", "--arg", "star_ignore_sjdbgtf=true",
                   "--arg", "save_align_intermeds=false")
        if p.returncode != 0:
            return
        al = [c for c in sb.calls("STAR") if "sub=align" in c["extra"]]
        if not al:
            check(False, "star options: STAR align not called")
            return
        ex = al[0]["extra"]
        check("whitelist=None" in ex, "star dropseq: expected --soloCBwhitelist None")
        check("UMIlen= " in ex, "star dropseq: unexpected --soloUMIlen")
        check("cellFilter=CellRanger2.2 500 0.99 10" in ex,
              "star expected_cells: cell filter wrong: %s" % ex)
        check("gtf= " in ex, "star_ignore_sjdbgtf: --sjdbGTFfile still passed")
        check("CN:MyCenter" in ex and "SM:S1" in ex, "seq_center: RG line wrong: %s" % ex)
        rg_tokens = flag_tokens(al[0]["args"], "--outSAMattrRGline")
        check(rg_tokens == ["ID:S1", "CN:MyCenter", "SM:S1"],
              "seq_center: expected exact RG tokens without literal quotes, got %r" % rg_tokens)
        check(not any(("'" in a or '"' in a) for a in al[0]["args"]),
              "seq_center: literal quote reached STAR argv: %r" % al[0]["args"])
        vtext = sb.text("results/pipeline_info/nf_core_scrnaseq_software_mqc_versions.yml")
        check('"CONCAT_H5AD":' in vtext,
              "collect_versions: star dropseq (raw concat runs) omitted CONCAT_H5AD")
        check(not sb.out("star", "S1", "S1.Aligned.sortedByCoord.out.bam").exists(),
              "star save_align_intermeds=false: BAM should not be published")
        st_mtx = [c for c in sb.calls("python3") if "script=mtx_to_h5ad_star.py" in c["extra"]]
        check(len(st_mtx) == 1 and "Gene/raw" in st_mtx[0]["extra"],
              "star dropseq: expected only raw conversion, got %r" % [c["extra"] for c in st_mtx])
        check(not sb.out("star", "mtx_conversions", "combined_filtered_matrix.h5ad").exists(),
              "star dropseq: filtered concat should not run")
    finally:
        sb.cleanup()

    # 10XV3 (UMIlen 12 / V3 whitelist) and smartseq (SmartSeq, no whitelist)
    sb = Sandbox("star-10xv3")
    try:
        p = sb.run(*common, "--arg", "protocol=10XV3")
        if p.returncode == 0:
            al = [c for c in sb.calls("STAR") if "sub=align" in c["extra"]]
            check(len(al) == 1 and "UMIlen=12" in al[0]["extra"]
                  and "whitelist_10XV3.txt" in al[0]["extra"],
                  "star 10XV3: UMIlen/whitelist wrong: %r" % [c["extra"] for c in al])
    finally:
        sb.cleanup()

    sb = Sandbox("star-smartseq")
    try:
        p = sb.run(*common, "--arg", "protocol=smartseq")
        if p.returncode == 0:
            al = [c for c in sb.calls("STAR") if "sub=align" in c["extra"]]
            check(len(al) == 1 and "soloType=SmartSeq" in al[0]["extra"]
                  and "whitelist=None" in al[0]["extra"] and "UMIlen= " in al[0]["extra"],
                  "star smartseq: args wrong: %r" % [c["extra"] for c in al])
            st_mtx = [c for c in sb.calls("python3") if "script=mtx_to_h5ad_star.py" in c["extra"]]
            check(len(st_mtx) == 0, "star smartseq: h5ad conversions should be gated off")
            check(len(sb.calls("cellbender")) == 0, "star smartseq: cellbender should be gated off")
            vtext = sb.text("results/pipeline_info/nf_core_scrnaseq_software_mqc_versions.yml")
            check('"CELLBENDER_REMOVEBACKGROUND":' not in vtext
                  and '"ANNDATA_BARCODES":' not in vtext and '"STAR_ALIGN":' in vtext,
                  "collect_versions: star smartseq cellbender block reported despite skip")
            check('"CONCAT_H5AD":' not in vtext,
                  "collect_versions: star smartseq reported CONCAT_H5AD despite all concat rules skipped")
    finally:
        sb.cleanup()

    # legacy index upgrade branch (star_index + star_index_legacy=true)
    sb = Sandbox("star-legacy")
    try:
        legacy = sb.repo / "refs" / "legacy_star"
        legacy.mkdir(parents=True)
        (legacy / "Genome").write_text("OLD_GENOME\n")
        (legacy / "SA").write_text("OLD_SA\n")
        (legacy / "SAindex").write_text("OLD_SAINDEX\n")
        (legacy / "genomeParameters.txt").write_text("versionGenome\t20201\nother\tvalue\n")
        p = sb.run(*common, "--arg", "protocol=10XV2", "--arg", "star_index=refs/legacy_star",
                   "--arg", "star_index_legacy=true")
        if p.returncode != 0:
            return
        check(not any("sub=genomeGenerate" in c["extra"] for c in sb.calls("STAR")),
              "star legacy: genomeGenerate ran despite prebuilt index")
        params = sb.text("refs/star_index_upgraded/star/genomeParameters.txt")
        for needle in ("versionGenome\t2.7.4a", "genomeType\tFull",
                       "genomeTransformType\tNone", "genomeTransformVCF\t-"):
            check(needle in params, "star legacy: upgraded genomeParameters missing %r" % needle)
        check((sb.repo / "refs/star_index_upgraded/star/Genome").exists(),
              "star legacy: Genome symlink missing")
        al = [c for c in sb.calls("STAR") if "sub=align" in c["extra"]]
        check(len(al) == 1 and "star_index_upgraded/star" in al[0]["extra"],
              "star legacy: alignment did not use upgraded index: %r" % [c["extra"] for c in al])
        check(len(sb.calls("gawk")) >= 1, "star legacy: gawk upgrade did not execute")
        # Stale upgraded dir must not override an explicit non-legacy star_index.
        sb.clear_calls()
        p2 = sb.run(*common, "--arg", "protocol=10XV2", "--arg", "star_index=refs/legacy_star",
                    "--rerun")
        if p2.returncode == 0:
            al = [c for c in sb.calls("STAR") if "sub=align" in c["extra"]]
            check(len(al) == 1 and al[0]["extra"].split("genomeDir=", 1)[1].split()[0].endswith(
                "refs/legacy_star"),
                  "star explicit index: stale upgraded dir shadowed explicit star_index: %r" %
                  [c["extra"] for c in al])
            check(not any("star_index_upgraded/star" in c["extra"] for c in al),
                  "star explicit index: alignment used stale upgraded dir")
        # A fresh genomeGenerate must clear the stale upgraded directory too.
        sb.clear_calls()
        p3 = sb.run(*common, "--arg", "protocol=10XV2", "--rerun")
        if p3.returncode == 0:
            check(not (sb.repo / "refs" / "star_index_upgraded").exists(),
                  "star built index: stale refs/star_index_upgraded was not cleared")
            al = [c for c in sb.calls("STAR") if "sub=align" in c["extra"]]
            check(len(al) == 1 and al[0]["extra"].split("genomeDir=", 1)[1].split()[0].endswith(
                "refs/star_index/star"),
                  "star built index: alignment did not use fresh built index: %r" %
                  [c["extra"] for c in al])
    finally:
        sb.cleanup()

    # Unsupported STARsolo feature values are rejected before STAR runs. This
    # includes standalone Velocyto (STAR 2.7 requires Gene for cell filtering)
    # and features whose Solo.out/<Feature> dirs the port does not convert.
    for feat in ("Velocyto", "GeneFull", "SJ", "GeneFull_ExonOverIntron", "GeneFull_Ex50pAS"):
        sb = Sandbox("star-unsupported-%s" % feat.replace("_", "-"))
        try:
            idx = sb.repo / "refs" / "pre_idx"
            idx.mkdir(parents=True)
            (idx / "Genome").write_text("STUB_GENOME\n")
            p = sb.run(*common, "--arg", "protocol=10XV2",
                       "--arg", "star_index=refs/pre_idx",
                       "--arg", "star_feature=%s" % feat,
                       "-t", "star_align", j=1, expect=1)
            out = p.stdout + p.stderr
            check("unsupported star_feature value" in out,
                  "star unsupported feature %s: missing explicit fail-fast diagnostic: %s" %
                  (feat, out[-600:]))
            if feat == "Velocyto":
                check("requires Gene" in out and "Gene Velocyto" in out,
                      "star Velocyto-only: error must explain the Gene requirement: %s" % out[-600:])
            check(len(sb.calls("STAR")) == 0,
                  "star unsupported feature %s: STAR ran despite validation: %r" %
                  (feat, [c["extra"] for c in sb.calls("STAR")]))
            check(not (sb.repo / "results" / "star" / "S1" / "S1.Solo.out").exists()
                  and not (sb.repo / "results" / "star" / "S1" / "S1.Log.final.out").exists(),
                  "star unsupported feature %s: STAR output published" % feat)
        finally:
            sb.cleanup()

    # Gene Velocyto feature: separate --soloFeatures argv tokens, Gene conversion runs
    sb = Sandbox("star-gene-velocyto")
    try:
        p = sb.run(*common, "--arg", "protocol=10XV2", "--arg", "star_feature=Gene Velocyto")
        if p.returncode != 0:
            return
        al = [c for c in sb.calls("STAR") if "sub=align" in c["extra"]]
        check(len(al) == 1, "star Gene Velocyto: STAR align not called")
        if al:
            toks = flag_tokens(al[0]["args"], "--soloFeatures")
            check(toks == ["Gene", "Velocyto"],
                  "star Gene Velocyto: expected separate --soloFeatures tokens "
                  "['Gene','Velocyto'], got %r" % toks)
            check("soloFeatures=Gene Velocyto" in al[0]["extra"],
                  "star Gene Velocyto: extra missing feature list: %r" % [c["extra"] for c in al])
        for sub in ("velocyto_raw", "velocyto_filtered"):
            for fn in ("barcodes.tsv.gz", "features.tsv.gz", "ambiguous.mtx.gz",
                       "spliced.mtx.gz", "unspliced.mtx.gz"):
                vf = sb.out("star", "S1", "S1.Solo.out", "Velocyto", sub, fn)
                check(vf.is_file() and vf.stat().st_size > 0,
                      "star Gene Velocyto: missing/nonempty file %s/%s" % (sub, fn))
        check(sb.out("star", "mtx_conversions", "S1", "S1_raw_matrix.h5ad").is_file(),
              "star Gene Velocyto: Gene conversion missing")
    finally:
        sb.cleanup()

    # Empty Velocyto directories must fail the non-empty file check (the old
    # directory-only check would have accepted these and published empty output).
    sb = Sandbox("star-velocyto-empty")
    try:
        (sb.dir / "control" / "empty-velocyto").write_text("1\n")
        idx = sb.repo / "refs" / "pre_idx"
        idx.mkdir(parents=True)
        (idx / "Genome").write_text("STUB_GENOME\n")
        p = sb.run(*common, "--arg", "protocol=10XV2",
                   "--arg", "star_index=refs/pre_idx",
                   "--arg", "star_feature=Gene Velocyto",
                   "-t", "star_align", j=1, expect=1)
        out = p.stdout + p.stderr
        check("Velocyto output file missing or empty" in out,
              "star empty Velocyto: expected non-empty check diagnostic: %s" % out[-600:])
        check(not (sb.repo / "results" / "star" / "S1" / "S1.Solo.out").exists()
              and not (sb.repo / "results" / "star" / "S1" / "S1.Log.final.out").exists(),
              "star empty Velocyto: empty dirs were published as success")
    finally:
        sb.cleanup()

    # incomplete prebuilt index fails fast in the shell guard
    sb = Sandbox("star-missing-index")
    try:
        (sb.repo / "refs" / "empty_index").mkdir(parents=True)
        p = sb.run(*common, "--arg", "protocol=10XV2", "--arg", "star_index=refs/empty_index",
                   "-t", "star_align", expect=1)
        check("STAR index not found or incomplete" in (p.stdout + p.stderr),
              "star missing index: expected fail-fast diagnostic")
    finally:
        sb.cleanup()


def test_proprietary_boundary():
    # Fail fast without licensed 10x binaries on PATH for ALL EIGHT proprietary
    # rules (no fake outputs).
    prop_cases = [
        ("cellranger_mkgtf", "cellranger", ["--arg", "aligner=cellranger"],
         ["refs/refdata_genes.filtered.gtf"]),
        ("cellranger_mkref", "cellranger", ["--arg", "aligner=cellranger"],
         ["refs/cellranger_reference"]),
        ("cellranger_count", "cellranger", ["--arg", "aligner=cellranger"],
         ["results/cellranger/count/S1/outs/web_summary.html",
          "results/cellranger/count/S1/outs/filtered_feature_bc_matrix.h5"]),
        ("cellranger_mkvdjref", "cellranger",
         ["--arg", "aligner=cellranger", "--arg", "cellranger_multi=true"],
         ["refs/cellranger_vdj_reference"]),
        ("cellranger_multi", "cellranger",
         ["--arg", "aligner=cellranger", "--arg", "cellranger_multi=true"],
         ["results/cellranger/multi/S1/outs/web_summary.html"]),
        ("cellrangerarc_mkgtf", "cellranger-arc", ["--arg", "aligner=cellrangerarc"],
         ["refs/cellrangerarc.filtered.gtf"]),
        ("cellrangerarc_mkref", "cellranger-arc", ["--arg", "aligner=cellrangerarc"],
         ["refs/cellrangerarc_reference/reference.json"]),
        ("cellrangerarc_count", "cellranger-arc",
         ["--arg", "aligner=cellrangerarc", "--arg", "protocol=auto"],
         ["results/cellrangerarc/count/S1/outs/web_summary.html"]),
    ]
    for target, binary, extra, outputs in prop_cases:
        sb = Sandbox("prop-absent-" + target, with_proprietary=False)
        try:
            # Minimal deterministic inputs so each target reaches its shell guard.
            raw = sb.repo / "raw"
            (sb.repo / "refs" / "refdata.fa").write_text(">chr1\nACGTACGT\n")
            gtf = "chr1\ttest\tgene\t1\t4\t.\t+\t.\tgene_id \"g1\";\n"
            (sb.repo / "refs" / "refdata_genes.gtf").write_text(gtf)
            (sb.repo / "refs" / "refdata_genes.filtered.gtf").write_text(gtf)
            (sb.repo / "refs" / "cellrangerarc.filtered.gtf").write_text(gtf)
            if target in ("cellranger_count", "cellranger_multi"):
                (sb.repo / "refs" / "cellranger_reference").mkdir(parents=True, exist_ok=True)
            if target == "cellrangerarc_count":
                (sb.repo / "refs" / "cellrangerarc_reference").mkdir(parents=True, exist_ok=True)
                for assay, mates in (("gex", ("R1", "R2")), ("atac", ("R1", "R2", "R3"))):
                    for mate in mates:
                        dst = raw / ("S1_%s_S1_L001_%s_001.fastq.gz" % (assay, mate))
                        dst.write_bytes(gzip.compress(b"@r\nACGT\n+\nIIII\n"))
            if target == "cellranger_count":
                for mate in ("R1", "R2"):
                    dst = raw / ("S1_%s.fastq.gz" % mate)
                    if not dst.exists():
                        dst.write_bytes(gzip.compress(b"@r\nACGT\n+\nIIII\n"))
            p = sb.run(*extra, "--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                       "--arg", "skip_cellbender=true", "-t", target, j=1, expect=1)
            out = p.stdout + p.stderr
            check("proprietary" in out and "NOT verified" in out,
                  "%s: fail-fast diagnostic missing proprietary/not-verified wording" % target)
            check(binary in out, "%s: diagnostic does not name %s" % (target, binary))
            for rel in outputs:
                check(not (sb.repo / rel).exists(),
                      "%s: published output %s despite missing binary" % (target, rel))
        finally:
            sb.cleanup()

    # Cell Ranger count branch executes end-to-end with a boundary stub.
    sb = Sandbox("cr-count")
    try:
        p = sb.run("--arg", "aligner=cellranger", "--arg", "protocol=10XV2",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true")
        if p.returncode != 0:
            return
        cr = sb.calls("cellranger")
        mkgtf = [c for c in cr if "sub=mkgtf" in c["extra"]]
        mkref = [c for c in cr if "sub=mkref" in c["extra"]]
        count = [c for c in cr if "sub=count" in c["extra"]]
        check(len(mkgtf) == 1 and "protein_coding" in mkgtf[0]["extra"]
              and "lncRNA" in mkgtf[0]["extra"] and "pseudogene" in mkgtf[0]["extra"],
              "cellranger count: mkgtf attributes wrong")
        check(len(mkref) == 1 and "genome=cellranger_reference" in mkref[0]["extra"],
              "cellranger count: mkref args wrong: %r" % [c["extra"] for c in mkref])
        check(len(count) == 1 and "chem=SC3Pv2" in count[0]["extra"]
              and flag_value(count[0]["args"], "--chemistry") == "SC3Pv2"
              and "bam=true" in count[0]["extra"] and "expect= " in count[0]["extra"],
              "cellranger count: args wrong: %r" % [c["extra"] for c in count])
        import re
        m = re.search(r"cores=(\d+) lmem=(\d+)", count[0]["extra"])
        check(bool(m) and int(m.group(1)) >= 1 and int(m.group(2)) >= 1,
              "cellranger count: cores/localmem not positive integers")
        check(sb.out("cellranger", "count", "S1", "outs", "web_summary.html").is_file()
              and sb.out("cellranger", "count", "S1", "outs", "filtered_feature_bc_matrix.h5").is_file(),
              "cellranger count: outputs missing")
        cr_mtx = [c for c in sb.calls("python3") if "script=mtx_to_h5ad_cellranger.py" in c["extra"]]
        check(len(cr_mtx) == 2, "cellranger count: expected raw+filtered h5ad conversions")
        check(sb.out("cellranger", "mtx_conversions", "S1", "S1_raw_matrix.h5ad").is_file(),
              "cellranger count: raw h5ad missing")
        check(sb.out("cellranger", "mtx_conversions", "combined_filtered_matrix.h5ad").is_file(),
              "cellranger count: filtered concat missing")
        vtext = sb.text("results/pipeline_info/nf_core_scrnaseq_software_mqc_versions.yml")
        check('"CELLRANGER_COUNT":' in vtext and '"CELLRANGER_MULTI":' not in vtext
              and '"CELLRANGER_MKGTF":' in vtext and '"CELLRANGER_MKREF":' in vtext,
              "collect_versions: cellranger count block wrong")
    finally:
        sb.cleanup()

    # Prebuilt transcriptome branch (build_cellranger_index=false)
    sb = Sandbox("cr-prebuilt")
    try:
        pre = sb.repo / "refs" / "prebuilt_cr"
        (pre / "fasta").mkdir(parents=True)
        (pre / "fasta" / "genome.fa").write_text(">chr1\nACGT\n")
        (pre / "reference.json").write_text("{}\n")
        p = sb.run("--arg", "aligner=cellranger", "--arg", "protocol=10XV2",
                   "--arg", "build_cellranger_index=false",
                   "--arg", "transcriptome=refs/prebuilt_cr",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true")
        if p.returncode != 0:
            return
        cr = sb.calls("cellranger")
        check(not any("sub=mkgtf" in c["extra"] or "sub=mkref" in c["extra"] for c in cr),
              "cellranger prebuilt: index build rules ran")
        check(any("sub=count" in c["extra"] for c in cr),
              "cellranger prebuilt: count did not run")
    finally:
        sb.cleanup()

    # cellranger_multi branch: S1 with VDJ/AB/CRISPR/CMO + CMO barcodes, S2 GEX only
    sb = Sandbox("cr-multi")
    try:
        extra = sb.repo / "test" / "fixtures" / "multi"
        extra.mkdir(parents=True)
        for mod in ("vdj", "ab", "crispr", "cmo"):
            for mate, src in (("R1", "S1_R1.fastq.gz"), ("R2", "S1_R2.fastq.gz")):
                shutil.copy(sb.repo / "test" / "fixtures" / "raw" / src,
                            extra / ("S1_%s_%s.fastq.gz" % (mod, mate)))
        cols = ["sample", "vdj_fastq_1", "vdj_fastq_2", "ab_fastq_1", "ab_fastq_2",
                "beam_fastq_1", "beam_fastq_2", "crispr_fastq_1", "crispr_fastq_2",
                "cmo_fastq_1", "cmo_fastq_2"]
        s1 = {"sample": "S1"}
        for mod in ("vdj", "ab", "crispr", "cmo"):
            for mate in ("R1", "R2"):
                s1["%s_fastq_%s" % (mod, mate[-1])] = "test/fixtures/multi/S1_%s_%s.fastq.gz" % (mod, mate)
        rows = ["\t".join(cols),
                "\t".join(s1.get(c, "") for c in cols),
                "S2" + "\t" * (len(cols) - 1)]
        (sb.repo / "refs" / "cellranger_multi_metadata.tsv").write_text("\n".join(rows) + "\n")
        (sb.repo / "test" / "fixtures" / "fb_reference.csv").write_text(
            "id,name,sequence,feature_type\nAB1,CD3,ACGT,Antibody Capture\n")
        (sb.repo / "test" / "fixtures" / "cmo_barcodes.csv").write_text(
            "sample,multiplexed_sample_id,description,cmo_ids\n"
            "S1,S1_CMO,CellLineA,CMO1\n")
        p = sb.run("--arg", "aligner=cellranger", "--arg", "cellranger_multi=true",
                   "--arg", "cellranger_multi_fb_reference=test/fixtures/fb_reference.csv",
                   "--arg", "cellranger_multi_barcodes=test/fixtures/cmo_barcodes.csv",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true", samples=None, timeout=240)
        if p.returncode != 0:
            return
        cr = sb.calls("cellranger")
        mkv = [c for c in cr if "sub=mkvdjref" in c["extra"]]
        check(len(mkv) == 1 and "genome=cellranger_vdj_reference" in mkv[0]["extra"]
              and "genome=refs/" not in mkv[0]["extra"],
              "cellranger multi: mkvdjref did not use plain genome folder name: %r" %
              [c["extra"] for c in mkv])
        multis = [c for c in cr if "sub=multi" in c["extra"]]
        check(len(multis) == 2, "cellranger multi: expected 2 multi calls, got %d" % len(multis))
        by_id = {}
        for c in multis:
            ident = c["extra"].split("id=", 1)[1].split()[0]
            by_id[ident] = c["extra"]
        s1cfg = by_id.get("S1", "")
        s2cfg = by_id.get("S2", "")
        for needle in ("[gene-expression]", "[vdj]", "[feature]", "[libraries]", "[samples]",
                       "S1,./fastq_all/gex,,Gene Expression", "S1,./fastq_all/vdj,,VDJ",
                       "S1,./fastq_all/ab,,Antibody Capture",
                       "S1,./fastq_all/crispr,,CRISPR Guide Capture",
                       "S1,./fastq_all/cmo,,Multiplexing Capture",
                       "sample_id,cmo_ids,description", "S1_CMO,CMO1,CellLineA"):
            check(needle in s1cfg, "cellranger multi S1 config missing %r: %s" % (needle, s1cfg[:500]))
        check("Antigen Capture" not in s1cfg and "./fastq_all/beam" not in s1cfg,
              "cellranger multi S1 config must not carry a BEAM/Antigen row: %s" % s1cfg[:500])
        for bad in ("[vdj]", "[feature]", "[samples]", "Antibody Capture", "VDJ"):
            check(bad not in s2cfg, "cellranger multi S2 GEX-only config unexpectedly has %r" % bad)
        check("S2,./fastq_all/gex,,Gene Expression" in s2cfg,
              "cellranger multi S2 GEX library row missing")
        check(sb.out("cellranger", "multi", "S1", "outs", "web_summary.html").is_file()
              and sb.out("cellranger", "multi", "S1", "outs", "per_sample_outs", "S1",
                         "count", "sample_filtered_feature_bc_matrix.h5").is_file(),
              "cellranger multi: S1 outputs missing")
        mmtx = [c for c in sb.calls("python3")
                if "script=mtx_to_h5ad_cellranger.py" in c["extra"]]
        check(len(mmtx) == 4, "cellranger multi: expected 4 h5ad conversions (2 samples x raw/filtered), got %d" % len(mmtx))
        check(sb.out("cellranger", "mtx_conversions", "combined_filtered_matrix.h5ad").is_file(),
              "cellranger multi: combined filtered h5ad missing")
        vtext = sb.text("results/pipeline_info/nf_core_scrnaseq_software_mqc_versions.yml")
        check('"CELLRANGER_MULTI":' in vtext and '"CELLRANGER_COUNT":' not in vtext
              and '"CELLRANGER_MKVDJREF":' in vtext,
              "collect_versions: cellranger multi block missing MULTI/MKVDJREF or still reports COUNT")
        leaks = tmp_leaks(sb, ("cellranger_multi.",))
        check(not leaks, "cellranger multi: scratch leaked: %r" % leaks)
    finally:
        sb.cleanup()

    # cellranger_multi VDJ guard: FASTQs present, reference build skipped, no override
    sb = Sandbox("cr-multi-vdj-guard")
    try:
        extra = sb.repo / "test" / "fixtures" / "multi"
        extra.mkdir(parents=True)
        for mate, src in (("R1", "S1_R1.fastq.gz"), ("R2", "S1_R2.fastq.gz")):
            shutil.copy(sb.repo / "test" / "fixtures" / "raw" / src,
                        extra / ("S1_vdj_%s.fastq.gz" % mate))
        rows = ["sample\tvdj_fastq_1\tvdj_fastq_2\tab_fastq_1\tab_fastq_2\tbeam_fastq_1\tbeam_fastq_2\tcrispr_fastq_1\tcrispr_fastq_2\tcmo_fastq_1\tcmo_fastq_2",
                "S1\ttest/fixtures/multi/S1_vdj_R1.fastq.gz\ttest/fixtures/multi/S1_vdj_R2.fastq.gz\t\t\t\t\t\t\t\t",
                "S2" + "\t" * 10]
        (sb.repo / "refs" / "cellranger_multi_metadata.tsv").write_text("\n".join(rows) + "\n")
        p = sb.run("--arg", "aligner=cellranger", "--arg", "cellranger_multi=true",
                   "--arg", "skip_cellrangermulti_vdjref=true",
                   "--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                   "--arg", "skip_cellbender=true", expect=1)
        check("has VDJ FASTQs but no VDJ reference" in (p.stdout + p.stderr),
              "cellranger multi guard: expected fail-fast VDJ reference diagnostic")
    finally:
        sb.cleanup()

    # cellranger_multi BEAM/Antigen Capture fails closed (upstream not implemented)
    sb = Sandbox("cr-multi-beam-guard")
    try:
        extra = sb.repo / "test" / "fixtures" / "multi"
        extra.mkdir(parents=True)
        for mate, src in (("R1", "S1_R1.fastq.gz"), ("R2", "S1_R2.fastq.gz")):
            shutil.copy(sb.repo / "test" / "fixtures" / "raw" / src,
                        extra / ("S1_beam_%s.fastq.gz" % mate))
        cols = ["sample", "vdj_fastq_1", "vdj_fastq_2", "ab_fastq_1", "ab_fastq_2",
                "beam_fastq_1", "beam_fastq_2", "crispr_fastq_1", "crispr_fastq_2",
                "cmo_fastq_1", "cmo_fastq_2"]
        s1 = {"sample": "S1", "beam_fastq_1": "test/fixtures/multi/S1_beam_R1.fastq.gz",
              "beam_fastq_2": "test/fixtures/multi/S1_beam_R2.fastq.gz"}
        rows = ["\t".join(cols), "\t".join(s1.get(c, "") for c in cols),
                "S2" + "\t" * (len(cols) - 1)]
        (sb.repo / "refs" / "cellranger_multi_metadata.tsv").write_text("\n".join(rows) + "\n")
        (sb.repo / "refs" / "cellranger_reference").mkdir(parents=True, exist_ok=True)
        p = sb.run("--arg", "aligner=cellranger", "--arg", "cellranger_multi=true",
                   "-t", "cellranger_multi", j=1, expect=1)
        out = p.stdout + p.stderr
        check("BEAM" in out and "not implemented" in out,
              "cellranger multi BEAM guard: expected fail-closed diagnostic: %s" % out[-800:])
        check(len([c for c in sb.calls("cellranger") if "sub=multi" in c["extra"]]) == 0,
              "cellranger multi BEAM guard: cellranger multi was invoked")
        check(not sb.out("cellranger", "multi", "S1", "outs", "web_summary.html").exists()
              and not sb.out("cellranger", "multi", "S1", "outs", "per_sample_outs", "S1",
                             "count", "sample_filtered_feature_bc_matrix.h5").exists(),
              "cellranger multi BEAM guard: published multi output")
        check(not tmp_leaks(sb, ("cellranger_multi.",)),
              "cellranger multi BEAM guard: scratch leaked on failure: %r" %
              tmp_leaks(sb, ("cellranger_multi.",)))
    finally:
        sb.cleanup()

    # cellranger_multi barcode schema: old header / missing row fail closed;
    # documented schema maps multiplexed_sample_id -> sample_id column.
    sb = Sandbox("cr-multi-barcode-schema")
    try:
        extra = sb.repo / "test" / "fixtures" / "multi"
        extra.mkdir(parents=True)
        for mate, src in (("R1", "S1_R1.fastq.gz"), ("R2", "S1_R2.fastq.gz")):
            shutil.copy(sb.repo / "test" / "fixtures" / "raw" / src,
                        extra / ("S1_cmo_%s.fastq.gz" % mate))
        cols = ["sample", "vdj_fastq_1", "vdj_fastq_2", "ab_fastq_1", "ab_fastq_2",
                "beam_fastq_1", "beam_fastq_2", "crispr_fastq_1", "crispr_fastq_2",
                "cmo_fastq_1", "cmo_fastq_2"]
        s1 = {"sample": "S1", "cmo_fastq_1": "test/fixtures/multi/S1_cmo_R1.fastq.gz",
              "cmo_fastq_2": "test/fixtures/multi/S1_cmo_R2.fastq.gz"}
        rows = ["\t".join(cols), "\t".join(s1.get(c, "") for c in cols),
                "S2" + "\t" * (len(cols) - 1)]
        (sb.repo / "refs" / "cellranger_multi_metadata.tsv").write_text("\n".join(rows) + "\n")
        (sb.repo / "refs" / "cellranger_reference").mkdir(parents=True, exist_ok=True)
        tbl = sb.repo / "test" / "fixtures" / "cmo_barcodes.csv"
        tbl.write_text("sample,cmo_ids,description\nS1,CMO1,CellLineA\n")
        p = sb.run("--arg", "aligner=cellranger", "--arg", "cellranger_multi=true",
                   "--arg", "cellranger_multi_barcodes=test/fixtures/cmo_barcodes.csv",
                   "-t", "cellranger_multi", j=1, expect=1)
        out = p.stdout + p.stderr
        check("missing required column" in out and "multiplexed_sample_id" in out,
              "cellranger multi barcode schema: old header was not rejected: %s" % out[-800:])
        tbl.write_text("sample,multiplexed_sample_id,description,cmo_ids\n"
                       "S2,S2_CMO,CellLineB,CMO2\n")
        p2 = sb.run("--arg", "aligner=cellranger", "--arg", "cellranger_multi=true",
                    "--arg", "cellranger_multi_barcodes=test/fixtures/cmo_barcodes.csv",
                    "-t", "cellranger_multi", j=1, expect=1)
        out2 = p2.stdout + p2.stderr
        check("no CMO row for sample S1" in out2,
              "cellranger multi barcode schema: missing sample row not rejected: %s" % out2[-800:])
        check(not sb.out("cellranger", "multi", "S1", "outs", "web_summary.html").exists()
              and not sb.out("cellranger", "multi", "S1", "outs", "per_sample_outs", "S1",
                             "count", "sample_filtered_feature_bc_matrix.h5").exists(),
              "cellranger multi barcode schema: output published on failure")
        # half-filled modality pair (empty R1, non-empty R2) fails closed too
        s1_half = dict(s1)
        s1_half.pop("cmo_fastq_1", None)
        rows_half = ["\t".join(cols), "\t".join(s1_half.get(c, "") for c in cols),
                     "S2" + "\t" * (len(cols) - 1)]
        (sb.repo / "refs" / "cellranger_multi_metadata.tsv").write_text("\n".join(rows_half) + "\n")
        tbl.write_text("sample,multiplexed_sample_id,description,cmo_ids\n"
                       "S1,S1_CMO,CellLineA,CMO1\n")
        p3 = sb.run("--arg", "aligner=cellranger", "--arg", "cellranger_multi=true",
                    "--arg", "cellranger_multi_barcodes=test/fixtures/cmo_barcodes.csv",
                    "-t", "cellranger_multi", j=1, expect=1)
        check("must both be set or both be empty" in (p3.stdout + p3.stderr),
              "cellranger multi half-filled pair: expected fail-fast diagnostic: %s" %
              (p3.stdout + p3.stderr)[-600:])
        leaks = tmp_leaks(sb, ("cellranger_multi.",))
        check(not leaks, "cellranger multi failure paths leaked scratch: %r" % leaks)
    finally:
        sb.cleanup()

    # cellranger_multi with a prebuilt GEX reference and build_cellranger_index=false
    # (no mkref output to resolve: the static transcriptome input was removed).
    sb = Sandbox("cr-multi-gex-prebuilt")
    try:
        pre = sb.repo / "refs" / "prebuilt_cr"
        (pre / "fasta").mkdir(parents=True)
        (pre / "fasta" / "genome.fa").write_text(">chr1\nACGT\n")
        (pre / "reference.json").write_text("{}\n")
        p = sb.run("--arg", "aligner=cellranger", "--arg", "cellranger_multi=true",
                   "--arg", "build_cellranger_index=false",
                   "--arg", "cellranger_multi_gex_reference=refs/prebuilt_cr",
                   "--arg", "skip_cellrangermulti_vdjref=true",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true", timeout=240)
        if p.returncode != 0:
            return
        cr = sb.calls("cellranger")
        check(not any(("sub=mkgtf" in c["extra"] or "sub=mkref" in c["extra"]
                       or "sub=mkvdjref" in c["extra"]) for c in cr),
              "cellranger multi prebuilt GEX: index build rule ran: %r" %
              [c["extra"] for c in cr])
        multis = [c for c in cr if "sub=multi" in c["extra"]]
        check(len(multis) == 1 and "prebuilt_cr" in multis[0]["extra"],
              "cellranger multi prebuilt GEX: did not use prebuilt reference: %r" %
              [c["extra"] for c in multis])
        check(sb.out("cellranger", "multi", "S1", "outs", "web_summary.html").is_file(),
              "cellranger multi prebuilt GEX: output missing")
        vtext = sb.text("results/pipeline_info/nf_core_scrnaseq_software_mqc_versions.yml")
        check('"CELLRANGER_MULTI":' in vtext and '"CELLRANGER_MKREF":' not in vtext
              and '"CELLRANGER_MKGTF":' not in vtext and '"CELLRANGER_MKVDJREF":' not in vtext,
              "collect_versions: prebuilt multi GEX reported skipped index builders")
    finally:
        sb.cleanup()

    # cellranger-arc branch (stub) with five multiome FASTQs per sample
    sb = Sandbox("cr-arc")
    try:
        for s in ("S1", "S2"):
            for assay, mates in (("gex", ("R1", "R2")), ("atac", ("R1", "R2", "R3"))):
                for mate in mates:
                    src = sb.repo / "test" / "fixtures" / "raw" / ("%s_%s.fastq.gz" % (s, "R1" if mate == "R3" else mate))
                    dst = sb.repo / "raw" / ("%s_%s_S1_L001_%s_001.fastq.gz" % (s, assay, mate))
                    if dst.exists() or dst.is_symlink():
                        dst.unlink()
                    dst.symlink_to(os.path.relpath(src, dst.parent))
        p = sb.run("--arg", "aligner=cellrangerarc", "--arg", "protocol=auto",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true")
        if p.returncode != 0:
            return
        arc = sb.calls("cellranger-arc")
        check(any("sub=mkgtf" in c["extra"] for c in arc), "cellranger-arc: mkgtf not called")
        mkr = [c for c in arc if "sub=mkref" in c["extra"]]
        check(len(mkr) == 1 and "genome=cellrangerarc_reference" in mkr[0]["extra"]
              and "genome=refs/" not in mkr[0]["extra"],
              "cellranger-arc: mkref did not use plain genome folder name: %r" %
              [c["extra"] for c in mkr])
        counts = [c for c in arc if "sub=count" in c["extra"]]
        check(len(counts) == 1 and "Gene Expression" in counts[0]["extra"]
              and "Chromatin Accessibility" in counts[0]["extra"],
              "cellranger-arc: count lib.csv wrong: %r" % [c["extra"] for c in counts])
        check(len(sb.calls("fastqc")) == 0, "cellranger-arc: fastqc should be skipped")
        check(len(sb.calls("cellbender")) == 0, "cellranger-arc: cellbender should be skipped")
        check(sb.out("cellrangerarc", "count", "S1", "outs", "web_summary.html").is_file(),
              "cellranger-arc: count outputs missing")
        check(sb.out("cellrangerarc", "mtx_conversions", "combined_raw_matrix.h5ad").is_file(),
              "cellranger-arc: combined raw h5ad missing")
        check(len([c for c in sb.calls("python3")
                   if "script=mtx_to_h5ad_cellranger.py" in c["extra"]]) == 2,
              "cellranger-arc: expected raw+filtered h5ad conversions")
    finally:
        sb.cleanup()

    # non-default cellrangerarc_reference: genome is its plain basename and the
    # built reference is published at the configured path (not the default).
    sb = Sandbox("cr-arc-mkref-custom")
    try:
        gtf = "chr1\ttest\tgene\t1\t4\t.\t+\t.\tgene_id \"g1\";\n"
        (sb.repo / "refs" / "refdata.fa").write_text(">chr1\nACGTACGT\n")
        (sb.repo / "refs" / "refdata_genes.gtf").write_text(gtf)
        (sb.repo / "refs" / "cellrangerarc.filtered.gtf").write_text(gtf)
        p = sb.run("--arg", "aligner=cellrangerarc", "--arg", "protocol=auto",
                   "--arg", "cellrangerarc_reference=refs/my_arc_ref",
                   "--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                   "--arg", "skip_cellbender=true",
                   "-t", "cellrangerarc_mkref", j=1, expect=0)
        if p.returncode == 0:
            mkr = [c for c in sb.calls("cellranger-arc") if "sub=mkref" in c["extra"]]
            check(len(mkr) == 1 and "genome=my_arc_ref" in mkr[0]["extra"]
                  and "genome=refs/" not in mkr[0]["extra"],
                  "cellranger-arc custom ref: mkref genome not plain basename: %r" %
                  [c["extra"] for c in mkr])
            check((sb.repo / "refs" / "my_arc_ref" / "reference.json").is_file(),
                  "cellranger-arc custom ref: reference not published at configured path")
            check(not (sb.repo / "refs" / "cellrangerarc_reference").exists(),
                  "cellranger-arc custom ref: default reference path unexpectedly created")
    finally:
        sb.cleanup()


def test_cellranger_prebuilt_vdj():
    cols = ["sample", "vdj_fastq_1", "vdj_fastq_2", "ab_fastq_1", "ab_fastq_2",
            "beam_fastq_1", "beam_fastq_2", "crispr_fastq_1", "crispr_fastq_2",
            "cmo_fastq_1", "cmo_fastq_2"]

    def setup(sb):
        pre = sb.repo / "refs" / "prebuilt_cr"
        (pre / "fasta").mkdir(parents=True)
        (pre / "fasta" / "genome.fa").write_text(">chr1\nACGT\n")
        (pre / "reference.json").write_text("{}\n")
        extra = sb.repo / "test" / "fixtures" / "multi"
        extra.mkdir(parents=True)
        for mate, src in (("R1", "S1_R1.fastq.gz"), ("R2", "S1_R2.fastq.gz")):
            shutil.copy(sb.repo / "test" / "fixtures" / "raw" / src,
                        extra / ("S1_vdj_%s.fastq.gz" % mate))
        s1 = {"sample": "S1",
              "vdj_fastq_1": "test/fixtures/multi/S1_vdj_R1.fastq.gz",
              "vdj_fastq_2": "test/fixtures/multi/S1_vdj_R2.fastq.gz"}
        rows = ["\t".join(cols), "\t".join(s1.get(c, "") for c in cols),
                "S2" + "\t" * (len(cols) - 1)]
        (sb.repo / "refs" / "cellranger_multi_metadata.tsv").write_text("\n".join(rows) + "\n")

    common = ["--arg", "aligner=cellranger", "--arg", "cellranger_multi=true",
              "--arg", "build_cellranger_index=false",
              "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
              "--arg", "skip_multiqc=true"]

    # Prebuilt GEX + VDJ FASTQs + skip=false: mkgtf and mkvdjref must run even
    # with build_cellranger_index=false; mkref stays skipped.
    sb = Sandbox("cr-multi-prebuilt-vdj")
    try:
        setup(sb)
        p = sb.run(*common,
                   "--arg", "cellranger_multi_gex_reference=refs/prebuilt_cr",
                   timeout=240)
        if p.returncode != 0:
            return
        cr = sb.calls("cellranger")
        mkgtf = [c for c in cr if "sub=mkgtf" in c["extra"]]
        mkref = [c for c in cr if "sub=mkref" in c["extra"]]
        mkv = [c for c in cr if "sub=mkvdjref" in c["extra"]]
        multis = [c for c in cr if "sub=multi" in c["extra"]]
        check(len(mkgtf) == 1,
              "prebuilt GEX+VDJ: cellranger_mkgtf did not run with build=false: %r" %
              [c["extra"] for c in cr])
        check(len(mkref) == 0, "prebuilt GEX+VDJ: mkref should stay skipped")
        check(len(mkv) == 1 and "genome=cellranger_vdj_reference" in mkv[0]["extra"],
              "prebuilt GEX+VDJ: mkvdjref did not run/build plain genome: %r" %
              [c["extra"] for c in mkv])
        check(len(multis) == 1 and "prebuilt_cr" in multis[0]["extra"]
              and "cellranger_vdj_reference" in multis[0]["extra"]
              and "[vdj]" in multis[0]["extra"],
              "prebuilt GEX+VDJ: multi config/references wrong: %r" %
              [c["extra"] for c in multis])
        check(sb.out("cellranger", "multi", "S1", "outs", "web_summary.html").is_file(),
              "prebuilt GEX+VDJ: multi output missing")
        vtext = sb.text("results/pipeline_info/nf_core_scrnaseq_software_mqc_versions.yml")
        check('"CELLRANGER_MKGTF":' in vtext and '"CELLRANGER_MKVDJREF":' in vtext
              and '"CELLRANGER_MULTI":' in vtext,
              "collect_versions: prebuilt GEX+VDJ missing MKGTF/MKVDJREF/MULTI")
        check('"CELLRANGER_MKREF":' not in vtext and '"CELLRANGER_COUNT":' not in vtext,
              "collect_versions: prebuilt GEX+VDJ wrongly reports MKREF/COUNT")
    finally:
        sb.cleanup()

    # Missing GEX override in build=false mode fails closed (no multi output).
    sb = Sandbox("cr-multi-prebuilt-vdj-missing-gex")
    try:
        setup(sb)
        p = sb.run(*common, expect=1, timeout=240)
        out = p.stdout + p.stderr
        check("cellranger multi GEX reference not found" in out,
              "prebuilt GEX missing override: expected fail-closed GEX diagnostic: %s" % out[-800:])
        check(not sb.out("cellranger", "multi", "S1", "outs", "web_summary.html").exists(),
              "prebuilt GEX missing override: published multi output")
    finally:
        sb.cleanup()

    # skip_vdj=true with VDJ FASTQs + prebuilt GEX: mkgtf/mkvdjref skipped;
    # missing VDJ reference fails closed before any multi output.
    sb = Sandbox("cr-multi-prebuilt-vdj-skip-guard")
    try:
        setup(sb)
        p = sb.run(*common,
                   "--arg", "cellranger_multi_gex_reference=refs/prebuilt_cr",
                   "--arg", "skip_cellrangermulti_vdjref=true",
                   expect=1, timeout=240)
        out = p.stdout + p.stderr
        check("has VDJ FASTQs but no VDJ reference" in out,
              "prebuilt GEX + skip_vdj: expected VDJ guard diagnostic: %s" % out[-800:])
        checks = [c for c in sb.calls("cellranger")
                  if any(s in c["extra"] for s in ("sub=mkgtf", "sub=mkref", "sub=mkvdjref", "sub=multi"))]
        check(not checks, "prebuilt GEX + skip_vdj: builder/multi invoked: %r" %
              [c["extra"] for c in checks])
        check(not sb.out("cellranger", "multi", "S1", "outs", "web_summary.html").exists(),
              "prebuilt GEX + skip_vdj: published multi output")
    finally:
        sb.cleanup()


def test_cellbender_fail_closed():
    # Tool exits 0 without writing -> rule must fail, not fake a green.
    sb = Sandbox("cb-empty")
    try:
        sb.control("empty-cellbender")
        p = sb.run("--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                   "--arg", "skip_qcatch=true", expect=1)
        out = p.stdout + p.stderr
        check("cellbender did not produce" in out or "failed" in out.lower(),
              "empty cellbender: expected fail-closed failure")
        check(len(sb.calls("cellbender")) == 1, "empty cellbender: stub was not invoked")
        check(not sb.out("simpleaf", "S1", "cellbender_removebackground", "S1_filtered.h5").exists(),
              "empty cellbender: declared output unexpectedly present")
    finally:
        sb.cleanup()

    # Failure injection then recovery rerun.
    sb = Sandbox("cb-fail")
    try:
        sb.control("fail-cellbender")
        p = sb.run("--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                   "--arg", "skip_qcatch=true", expect=1)
        check("injected failure" in (p.stdout + p.stderr),
              "cellbender failure: injected failure not surfaced")
        sb.clear_control()
        p2 = sb.run("--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                    "--arg", "skip_qcatch=true")
        if p2.returncode == 0:
            check(sb.out("simpleaf", "S1", "cellbender_removebackground", "S1_filtered.h5").is_file(),
                  "cellbender recovery: filtered h5 missing")
            check(sb.out("simpleaf", "mtx_conversions", "S1", "S1_cellbender_filter_matrix.h5ad").is_file(),
                  "cellbender recovery: filtered h5ad missing")
    finally:
        sb.cleanup()

    # FastQC stale declared results are cleared before a run (failed rerun
    # cannot leave old green reports behind).
    sb = Sandbox("fastqc-stale-clear")
    try:
        d = sb.repo / "results" / "fastqc"
        d.mkdir(parents=True)
        for f in ("S1_1_fastqc.html", "S1_1_fastqc.zip", "S1_2_fastqc.html", "S1_2_fastqc.zip"):
            (d / f).write_text("STALE\n")
        sb.control("fail-fastqc")
        p = sb.run("--arg", "skip_multiqc=true", "--arg", "skip_qcatch=true",
                   "--arg", "skip_cellbender=true", "--rerun", "-t", "fastqc", j=1, expect=1)
        check("injected failure" in (p.stdout + p.stderr),
              "fastqc stale clear: injected failure not surfaced")
        left = [f for f in ("S1_1_fastqc.html", "S1_1_fastqc.zip",
                            "S1_2_fastqc.html", "S1_2_fastqc.zip") if (d / f).exists()]
        check(not left, "fastqc stale clear: declared results survived failed rerun: %r" % left)
    finally:
        sb.cleanup()


def test_reference_prep_fail_closed():
    sb = Sandbox("ref-prep-fail")
    try:
        # corrupt gzip FASTA fails gzip -t; no output published
        (sb.repo / "refs" / "corrupt.fa.gz").write_bytes(b"\x1f\x8b\x08\x00not-a-valid-gzip")
        p = sb.run("--arg", "fasta=refs/corrupt.fa.gz",
                   "--arg", "fasta_prepared=refs/corrupt.fa",
                   "-t", "gunzip_fasta", j=1, expect=1)
        out = p.stdout + p.stderr
        check("ERROR: gzip FASTA input is truncated or corrupt" in out,
              "corrupt gzip FASTA: expected gzip -t failure diagnostic: %s" % out[-500:])
        check(not (sb.repo / "refs" / "corrupt.fa").exists(),
              "corrupt gzip FASTA: output created on failure")

        # valid gzip of empty stream -> decompressed output empty -> fail closed
        (sb.repo / "refs" / "empty.fa.gz").write_bytes(gzip.compress(b""))
        p = sb.run("--arg", "fasta=refs/empty.fa.gz",
                   "--arg", "fasta_prepared=refs/empty.fa",
                   "-t", "gunzip_fasta", j=1, expect=1)
        check("empty" in (p.stdout + p.stderr).lower(),
              "empty gzip FASTA: expected empty-output diagnostic")
        check(not (sb.repo / "refs" / "empty.fa").exists(),
              "empty gzip FASTA: output created on failure")

        # corrupt gzip GTF fails closed too
        (sb.repo / "refs" / "corrupt.gtf.gz").write_bytes(b"\x1f\x8b\x08\x00truncated")
        p = sb.run("--arg", "gtf=refs/corrupt.gtf.gz",
                   "--arg", "gtf_prepared=refs/corrupt.gtf",
                   "-t", "gunzip_gtf", j=1, expect=1)
        check("ERROR: gzip GTF input is truncated or corrupt" in (p.stdout + p.stderr),
              "corrupt gzip GTF: expected gzip -t failure diagnostic")
        check(not (sb.repo / "refs" / "corrupt.gtf").exists(),
              "corrupt gzip GTF: output created on failure")

        # zero matching GTF lines -> nonzero, no empty output, fixed logging
        fa = sb.repo / "refs" / "nomatch.fa"
        gtf = sb.repo / "refs" / "nomatch.gtf"
        fa.write_text(">chr2\nACGTACGT\n")
        gtf.write_text('chr1\ttest\texon\t1\t4\t.\t+\t.\tgene_id "g1";\n')
        zero_out = sb.repo / "refs" / "zero.gtf"
        p = sb.run("--arg", "fasta_prepared=refs/nomatch.fa",
                   "--arg", "gtf_prepared=refs/nomatch.gtf",
                   "--arg", "gtf_filtered=refs/zero.gtf",
                   "--arg", "fasta_gz=false", "--arg", "gtf_gz=false",
                   "-t", "gtf_gene_filter", j=1, expect=1)
        out = p.stdout + p.stderr
        check("no GTF feature lines matched" in out,
              "zero-match GTF filter: expected fail-closed diagnostic: %s" % out[-600:])
        check(not zero_out.exists(), "zero-match GTF filter: empty output created")
        check("GTF sequences: chr1" in out and "1, c, h, r" not in out,
              "GTF filter logging still corrupt (expected sorted 'chr1'): %s" % out[-600:])

        # empty GTF input fails closed in filter and source fix
        (sb.repo / "refs" / "empty.gtf").write_text("")
        p = sb.run("--arg", "fasta_prepared=refs/nomatch.fa",
                   "--arg", "gtf_prepared=refs/empty.gtf",
                   "--arg", "gtf_filtered=refs/empty_out.gtf",
                   "--arg", "fasta_gz=false", "--arg", "gtf_gz=false",
                   "-t", "gtf_gene_filter", j=1, expect=1)
        check("empty" in (p.stdout + p.stderr).lower(),
              "empty input GTF filter: expected fail-closed diagnostic")
        check(not (sb.repo / "refs" / "empty_out.gtf").exists(),
              "empty input GTF filter: output created")

        # empty input GTF source fix fails closed too (executed, not static)
        (sb.repo / "refs" / "empty_source.gtf").write_text("")
        p = sb.run("--arg", "gtf_source_fix=true",
                   "--arg", "gtf_filtered=refs/empty_source.gtf",
                   "--arg", "gtf_source_fixed=refs/fixed_out.gtf",
                   "--arg", "fasta_gz=false", "--arg", "gtf_gz=false",
                   "-t", "gtf_source_fix", j=1, expect=1)
        out = p.stdout + p.stderr
        check("gtf_source_fix input missing or empty" in out,
              "empty input gtf_source_fix: expected fail-closed diagnostic: %s" % out[-600:])
        check(not (sb.repo / "refs" / "fixed_out.gtf").exists(),
              "empty input gtf_source_fix: output created")
    finally:
        sb.cleanup()


def test_spaced_and_metachar_paths():
    sb = Sandbox("spaced-paths")
    try:
        weird = sb.repo / "refs" / "space (v1)'q"
        weird.mkdir(parents=True)
        fa_gz = weird / "ref data.fa.gz"
        gtf_gz = weird / "ref data.gtf.gz"
        shutil.copy(sb.repo / "refs" / "refdata.fa.gz", fa_gz)
        shutil.copy(sb.repo / "refs" / "refdata.gtf.gz", gtf_gz)
        fa = weird / "ref data.fa"
        gtf = weird / "ref data.gtf"
        filt = weird / "genes filtered.gtf"
        fixed = weird / "genes fixed.gtf"
        args = ["--arg", "fasta=refs/space (v1)'q/ref data.fa.gz",
                "--arg", "gtf=refs/space (v1)'q/ref data.gtf.gz",
                "--arg", "fasta_prepared=refs/space (v1)'q/ref data.fa",
                "--arg", "gtf_prepared=refs/space (v1)'q/ref data.gtf",
                "--arg", "gtf_filtered=refs/space (v1)'q/genes filtered.gtf",
                "--arg", "gtf_source_fixed=refs/space (v1)'q/genes fixed.gtf"]
        p = sb.run(*args, "-t", "gunzip_fasta", j=1)
        check(p.returncode == 0, "spaced path: command failed: %s" % (p.stdout + p.stderr)[-600:])
        if p.returncode == 0:
            check(fa.is_file() and fa.stat().st_size > 1000,
                  "spaced path: gunzip_fasta output missing/small")
        p = sb.run(*args, "-t", "gunzip_gtf", j=1)
        check(p.returncode == 0, "spaced path: command failed: %s" % (p.stdout + p.stderr)[-600:])
        if p.returncode == 0:
            check(gtf.is_file() and gtf.stat().st_size > 100,
                  "spaced path: gunzip_gtf output missing/small")
        p = sb.run(*args, "-t", "gtf_gene_filter", j=1)
        check(p.returncode == 0, "spaced path: command failed: %s" % (p.stdout + p.stderr)[-600:])
        if p.returncode == 0:
            check(filt.is_file() and filt.read_text().count("\n") == 12,
                  "spaced path: filtered GTF output wrong")
        p = sb.run(*args, "--arg", "gtf_source_fix=true",
                   "-t", "gtf_source_fix", j=1)
        check(p.returncode == 0, "spaced path: command failed: %s" % (p.stdout + p.stderr)[-600:])
        if p.returncode == 0:
            check(fixed.is_file() and fixed.stat().st_size > 100,
                  "spaced path: source-fixed GTF output missing")

        # simpleaf index + quant with spaced/apostrophe input paths
        p = sb.run(*args, "-t", "simpleaf_index", j=1)
        check(p.returncode == 0, "spaced path: command failed: %s" % (p.stdout + p.stderr)[-600:])
        if p.returncode == 0:
            idx = sb.calls("simpleaf", sub="index")
            check(len(idx) == 1 and "mode=genome" in idx[0]["extra"],
                  "spaced path: simpleaf_index not called correctly")
        pre = weird / "simpleaf index"
        (pre / "index").mkdir(parents=True)
        (pre / "index" / "piscem_idx.ectab").write_text("x\n")
        (pre / "ref").mkdir(parents=True)
        (pre / "ref" / "t2g_3col.tsv").write_text("gene1\tgene1\tgene1\n")
        p = sb.run(*args,
                   "--arg", "simpleaf_index=refs/space (v1)'q/simpleaf index",
                   "--arg", "skip_qcatch=true", "--arg", "skip_cellbender=true",
                   "--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                   "-t", "simpleaf_quant", samples="first:1", j=1)
        check(p.returncode == 0, "spaced path: command failed: %s" % (p.stdout + p.stderr)[-600:])
        if p.returncode == 0:
            check(sb.out("simpleaf", "S1", "simpleaf_quant", "af_quant", "alevin",
                         "quants.h5ad").is_file(),
                  "spaced path: simpleaf_quant output missing")

        # STAR align with spaced GTF and spaced prebuilt index
        star_idx = weird / "star index"
        star_idx.mkdir()
        (star_idx / "Genome").write_text("STUB_GENOME\n")
        p = sb.run("--arg", "aligner=star", "--arg", "protocol=10XV2",
                   "--arg", "star_index=refs/space (v1)'q/star index",
                   "--arg", "gtf_filtered=refs/space (v1)'q/genes filtered.gtf",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true", "-t", "star_align",
                   samples="first:1", j=1)
        check(p.returncode == 0, "spaced path: command failed: %s" % (p.stdout + p.stderr)[-600:])
        if p.returncode == 0:
            al = [c for c in sb.calls("STAR") if "sub=align" in c["extra"]]
            gtf_arg = flag_value(al[0]["args"], "--sjdbGTFfile") if al else None
            check(len(al) == 1 and gtf_arg is not None
                  and "space (v1)'q/genes filtered.gtf" in gtf_arg,
                  "spaced path: STAR --sjdbGTFfile token wrong: %r" %
                  [c["args"] for c in al])

        # kallisto count with spaced index/t2g paths
        k = weird / "kallisto idx"
        k.write_text("STUB_KALLISTO_INDEX\n")
        t2g = weird / "t2g map.txt"
        t2g.write_text("tx1\tgene1\tgene1\n")
        p = sb.run("--arg", "aligner=kallisto", "--arg", "protocol=10XV2",
                   "--arg", "kallisto_index=refs/space (v1)'q/kallisto idx",
                   "--arg", "txp2gene=refs/space (v1)'q/t2g map.txt",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true", "-t", "kallistobustools_count",
                   samples="first:1", j=1)
        check(p.returncode == 0, "spaced path: command failed: %s" % (p.stdout + p.stderr)[-600:])
        if p.returncode == 0:
            kc = sb.calls("kb", sub="count")
            check(len(kc) == 1, "spaced path: kallisto count not called")

        # concat with spaced/apostrophe samplesheet path
        sheet = sb.repo / "test" / "fixtures" / "sample sheet's.csv"
        sheet.write_text("sample,fastq_1,fastq_2,protocol,expected_cells\n"
                         "S1,a,b,10xV2,500\nS2,c,d,10xV2,500\n")
        for s in ("S1", "S2"):
            d = sb.repo / "results" / "simpleaf" / "mtx_conversions" / s
            d.mkdir(parents=True)
            (d / ("%s_raw_matrix.h5ad" % s)).write_text("stub h5ad\n")
        p = sb.run("--arg", "samplesheet=test/fixtures/sample sheet's.csv",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true", "-t", "concat_h5ad_raw",
                   samples="S1,S2", j=1)
        check(p.returncode == 0, "spaced path: command failed: %s" % (p.stdout + p.stderr)[-600:])
        if p.returncode == 0:
            cc = [c for c in sb.calls("python3")
                  if "script=concat_h5ad.py" in c["extra"]]
            check(len(cc) == 1 and "input_type=raw" in cc[0]["extra"],
                  "spaced path: concat_h5ad_raw not called correctly")
    finally:
        sb.cleanup()


def test_malicious_reference_paths():
    sb = Sandbox("malicious-ref-paths")
    try:
        refs = sb.repo / "refs"
        (refs / "refdata.fa").write_text(">chr1\nACGTACGT\n")
        gtf = 'chr1\ttest\tgene\t1\t4\t.\t+\t.\tgene_id "g1";\n'
        (refs / "refdata_genes.gtf").write_text(gtf)
        (refs / "cellrangerarc.filtered.gtf").write_text(gtf)
        (refs / "keep").mkdir()
        keep_marker = refs / "keep" / "marker.txt"
        keep_marker.write_text("safe\n")

        def marker_preserved(marker, content="safe\n"):
            if marker.is_file() and marker.read_text() == content:
                return True
            # oxo-flow may move aside the declared output of a failed rule to
            # <path>.oxo-failed; accept that (not a deletion) too.
            for cand in sb.dir.rglob(marker.name):
                if cand.is_file() and cand.read_text() == content:
                    return True
            return False

        # (tool, config key, bad path template). The "/" case is covered by the
        # real safe_ref_path unit test; never pass "/" to a shell test (a guard
        # regression would execute real rm -rf /). Markers live at the actual
        # path each traversal resolves to relative to the workflow workdir.
        cases = [
            ("cellranger", "transcriptome", "../protected_{i}"),
            ("cellranger", "transcriptome", "refs/../protected_{i}"),
            ("cellranger", "transcriptome", "refs/keep/../../protected_{i}"),
            ("cellranger", "transcriptome", str(sb.dir / "protected_{i}")),
            ("cellrangerarc", "cellrangerarc_reference", "../protected_{i}"),
            ("cellrangerarc", "cellrangerarc_reference", "refs/../protected_{i}"),
            ("cellrangerarc", "cellrangerarc_reference", "refs/keep/../../protected_{i}"),
            ("cellrangerarc", "cellrangerarc_reference", str(sb.dir / "protected_{i}")),
        ]
        for idx, (tool, key, tmpl) in enumerate(cases):
            bad = tmpl.format(i=idx)
            pdir = (sb.repo / bad).resolve()
            pdir.mkdir(parents=True, exist_ok=True)
            marker = pdir / "do-not-delete.txt"
            marker.write_text("safe\n")
            if tool == "cellranger":
                extra = ["--arg", "aligner=cellranger",
                         "--arg", "gtf_mkgtf=refs/refdata_genes.gtf",
                         "--arg", key + "=" + bad, "-t", "cellranger_mkref"]
            else:
                extra = ["--arg", "aligner=cellrangerarc", "--arg", "protocol=auto",
                         "--arg", key + "=" + bad, "-t", "cellrangerarc_mkref"]
            p = sb.run(*extra, "--arg", "skip_cellbender=true",
                       "--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                       j=1, expect=1)
            check(marker_preserved(marker),
                  "%s malicious path %r deleted/damaged protected marker at %s" %
                  (tool, bad, pdir))
            out = p.stdout + p.stderr
            check(any(s in out for s in ("unsafe reference output path", "outside the dedicated output root",
                                         "must be a dedicated path under refs", "TMPDIR")),
                  "%s malicious path %r: no safety diagnostic: %s" % (tool, bad, out[-500:]))
        check(keep_marker.is_file() and keep_marker.read_text() == "safe\n",
              "malicious reference paths damaged refs/keep")

        # valid non-default paths under refs/ still work
        p = sb.run("--arg", "aligner=cellranger",
                   "--arg", "transcriptome=refs/custom_cr_ref",
                   "--arg", "gtf_mkgtf=refs/refdata_genes.gtf",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true", "-t", "cellranger_mkref", j=1)
        if p.returncode == 0:
            check((refs / "custom_cr_ref" / "fasta" / "genome.fa").is_file(),
                  "cellranger_mkref valid custom refs/ path did not publish")
        p = sb.run("--arg", "aligner=cellrangerarc", "--arg", "protocol=auto",
                   "--arg", "cellrangerarc_reference=refs/custom_arc_ref",
                   "--arg", "skip_cellbender=true", "--arg", "skip_fastqc=true",
                   "--arg", "skip_multiqc=true", "-t", "cellrangerarc_mkref", j=1)
        if p.returncode == 0:
            check((refs / "custom_arc_ref" / "reference.json").is_file(),
                  "cellrangerarc_mkref valid custom refs/ path did not publish")
    finally:
        sb.cleanup()


def test_dryrun_branch_matrix():
    sb = Sandbox("dry-run-matrix")
    try:
        (sb.repo / "refs" / "prebuilt_cr" / "fasta").mkdir(parents=True)
        (sb.repo / "refs" / "prebuilt_cr" / "fasta" / "genome.fa").write_text(">chr1\nACGT\n")
        (sb.repo / "refs" / "prebuilt_arc").mkdir(parents=True)
        (sb.repo / "refs" / "prebuilt_arc" / "reference.json").write_text("{}\n")
        (sb.repo / "refs" / "prebuilt_star").mkdir(parents=True)
        (sb.repo / "refs" / "prebuilt_sa").mkdir(parents=True)
        (sb.repo / "refs" / "kidx").write_text("idx\n")
        (sb.repo / "refs" / "t2g.txt").write_text("tx1\tgene1\tgene1\n")

        def plan(*extra):
            p = sb.dry_run(*extra, samples="first:1")
            return p.stdout + p.stderr

        pt = plan()
        for r in ("simpleaf_index", "simpleaf_quant_cohort_S1", "qcatch_cohort_S1",
                  "cellbender_removebackground_cohort_S1", "multiqc",
                  "concat_h5ad_cellbender_filter"):
            check(plan_has(pt, r, "run"), "dry default: %s not scheduled" % r)
        for r in ("cellranger_mkgtf", "cellranger_count_cohort_S1",
                  "cellrangerarc_count_cohort_S1", "kallistobustools_count_cohort_S1",
                  "kallistobustools_ref_standard", "star_align_cohort_S1",
                  "star_genomegenerate", "concat_h5ad_filtered", "concat_h5ad_raw"):
            check(plan_has(pt, r, "skip"), "dry default: %s unexpectedly scheduled" % r)

        # cellranger prebuilt index + count branch
        pt = plan("--arg", "aligner=cellranger", "--arg", "build_cellranger_index=false",
                  "--arg", "transcriptome=refs/prebuilt_cr")
        check(plan_has(pt, "cellranger_mkgtf", "skip") and plan_has(pt, "cellranger_mkref", "skip"),
              "dry cr prebuilt: index build rules should be skipped")
        check(plan_has(pt, "cellranger_count_cohort_S1", "run"),
              "dry cr prebuilt: cellranger_count not scheduled")

        # cellranger multi + skipped VDJ ref
        pt = plan("--arg", "aligner=cellranger", "--arg", "cellranger_multi=true",
                  "--arg", "skip_cellrangermulti_vdjref=true")
        check(plan_has(pt, "cellranger_count_cohort_S1", "skip"),
              "dry cr multi: cellranger_count not skipped")
        check(plan_has(pt, "cellranger_mkvdjref", "skip"),
              "dry cr multi: mkvdjref not skipped with skip flag")
        check(plan_has(pt, "cellranger_multi_cohort_S1", "run"),
              "dry cr multi: cellranger_multi not scheduled")
        check(plan_has(pt, "mtx_to_h5ad_multi_raw_cohort_S1", "run"),
              "dry cr multi: multi h5ad conversion not scheduled")

        # prebuilt multi GEX ref with build_cellranger_index=false must still plan
        pt = plan("--arg", "aligner=cellranger", "--arg", "cellranger_multi=true",
                  "--arg", "build_cellranger_index=false",
                  "--arg", "cellranger_multi_gex_reference=refs/prebuilt_cr",
                  "--arg", "skip_cellrangermulti_vdjref=true")
        check(plan_has(pt, "cellranger_multi_cohort_S1", "run"),
              "dry cr multi prebuilt GEX: cellranger_multi not scheduled (static transcriptome input still present?)")
        check(plan_has(pt, "cellranger_mkref", "skip")
              and plan_has(pt, "cellranger_mkgtf", "skip")
              and plan_has(pt, "cellranger_mkvdjref", "skip"),
              "dry cr multi prebuilt GEX: index builders not skipped")

        # prebuilt GEX + VDJ build (skip_cellrangermulti_vdjref=false): mkgtf
        # and mkvdjref are scheduled even though mkref is skipped.
        pt = plan("--arg", "aligner=cellranger", "--arg", "cellranger_multi=true",
                  "--arg", "build_cellranger_index=false",
                  "--arg", "cellranger_multi_gex_reference=refs/prebuilt_cr")
        check(plan_has(pt, "cellranger_multi_cohort_S1", "run"),
              "dry cr multi prebuilt GEX+VDJ: cellranger_multi not scheduled")
        check(plan_has(pt, "cellranger_mkgtf", "run")
              and plan_has(pt, "cellranger_mkvdjref", "run")
              and plan_has(pt, "cellranger_mkref", "skip"),
              "dry cr multi prebuilt GEX+VDJ: mkgtf/mkvdjref/mkref gating wrong")

        # cellrangerarc prebuilt reference branch: requires the explicit
        # build_cellranger_index=false gate; the default still plans builders.
        pt = plan("--arg", "aligner=cellrangerarc", "--arg",
                  "cellrangerarc_reference=refs/prebuilt_arc",
                  "--arg", "protocol=auto")
        check(plan_has(pt, "cellrangerarc_mkgtf", "run")
              and plan_has(pt, "cellrangerarc_mkref", "run"),
              "dry arc default: builders should still be planned without build_cellranger_index=false")
        pt = plan("--arg", "aligner=cellrangerarc", "--arg", "build_cellranger_index=false",
                  "--arg", "cellrangerarc_reference=refs/prebuilt_arc",
                  "--arg", "protocol=auto")
        check(plan_has(pt, "cellrangerarc_mkgtf", "skip")
              and plan_has(pt, "cellrangerarc_mkref", "skip"),
              "dry arc prebuilt: reference build rules should be skipped")
        check(plan_has(pt, "cellrangerarc_count_cohort_S1", "run"),
              "dry arc prebuilt: cellrangerarc_count not scheduled")
        check(plan_has(pt, "cellbender_removebackground_cohort_S1", "skip"),
              "dry arc: cellbender must be skipped for cellrangerarc")
        check(plan_has(pt, "concat_h5ad_raw", "run"),
              "dry arc: concat raw not scheduled")

        # kallisto workflow switches and prebuilt index
        pt = plan("--arg", "aligner=kallisto", "--arg", "protocol=10XV2")
        check(plan_has(pt, "kallistobustools_ref_standard", "run")
              and plan_has(pt, "kallistobustools_ref_velocity", "skip"),
              "dry kallisto standard: ref gating wrong")
        pt = plan("--arg", "aligner=kallisto", "--arg", "protocol=10XV2",
                  "--arg", "kb_workflow=lamanno")
        check(plan_has(pt, "kallistobustools_ref_standard", "skip")
              and plan_has(pt, "kallistobustools_ref_velocity", "run"),
              "dry kallisto velocity: ref gating wrong")
        pt = plan("--arg", "aligner=kallisto", "--arg", "protocol=dropseq")
        check(plan_has(pt, "mtx_to_h5ad_kallisto_filtered_cohort_S1", "skip")
              and plan_has(pt, "concat_h5ad_filtered", "skip")
              and plan_has(pt, "anndatar_convert_filtered_cohort_S1", "skip"),
              "dry kallisto dropseq: filtered chain not skipped")
        check(plan_has(pt, "mtx_to_h5ad_kallisto_raw_cohort_S1", "run"),
              "dry kallisto dropseq: raw conversion not scheduled")
        pt = plan("--arg", "aligner=kallisto", "--arg", "protocol=10XV2",
                  "--arg", "kallisto_index=refs/kidx", "--arg", "txp2gene=refs/t2g.txt")
        check(plan_has(pt, "kallistobustools_ref_standard", "skip")
              and plan_has(pt, "kallistobustools_ref_velocity", "skip"),
              "dry kallisto prebuilt: ref rules should be skipped")

        # STAR gated branches
        pt = plan("--arg", "aligner=star", "--arg", "protocol=smartseq")
        for r in ("mtx_to_h5ad_star_raw_cohort_S1", "mtx_to_h5ad_star_filtered_cohort_S1",
                  "concat_h5ad_filtered", "concat_h5ad_raw",
                  "cellbender_removebackground_cohort_S1",
                  "anndatar_convert_raw_cohort_S1", "anndatar_convert_filtered_cohort_S1"):
            check(plan_has(pt, r, "skip"), "dry star smartseq: %s not skipped" % r)
        check(plan_has(pt, "star_align_cohort_S1", "run"),
              "dry star smartseq: star_align not scheduled")
        pt = plan("--arg", "aligner=star", "--arg", "protocol=10XV2",
                  "--arg", "star_feature=Velocyto")
        check(plan_has(pt, "mtx_to_h5ad_star_raw_cohort_S1", "skip")
              and plan_has(pt, "cellbender_removebackground_cohort_S1", "skip"),
              "dry star unsupported Velocyto: downstream conversions not skipped")
        pt = plan("--arg", "aligner=star", "--arg", "protocol=10XV2",
                  "--arg", "star_feature=Gene Velocyto")
        check(plan_has(pt, "star_align_cohort_S1", "run")
              and plan_has(pt, "mtx_to_h5ad_star_raw_cohort_S1", "run")
              and plan_has(pt, "cellbender_removebackground_cohort_S1", "run"),
              "dry star Gene Velocyto: supported conversion chain not scheduled")
        pt = plan("--arg", "aligner=star", "--arg", "protocol=dropseq",
                  "--arg", "skip_cellbender=true")
        check(plan_has(pt, "mtx_to_h5ad_star_raw_cohort_S1", "run")
              and plan_has(pt, "mtx_to_h5ad_star_filtered_cohort_S1", "skip")
              and plan_has(pt, "concat_h5ad_filtered", "skip")
              and plan_has(pt, "concat_h5ad_raw", "run"),
              "dry star dropseq: filtered/raw gating wrong")
        pt = plan("--arg", "aligner=star", "--arg", "protocol=10XV2",
                  "--arg", "star_index=refs/prebuilt_star", "--arg", "star_index_legacy=true")
        check(plan_has(pt, "star_genomegenerate", "skip")
              and plan_has(pt, "star_genomeparams_upgrade", "run"),
              "dry star legacy: index build/upgrade gating wrong")
        pt = plan("--arg", "aligner=star", "--arg", "protocol=10XV2",
                  "--arg", "star_index=refs/prebuilt_star")
        check(plan_has(pt, "star_genomegenerate", "skip")
              and plan_has(pt, "star_genomeparams_upgrade", "skip"),
              "dry star prebuilt: genomegenerate/upgrade should be skipped")

        # skip flags and simpleaf gates
        pt = plan("--arg", "skip_qcatch=true", "--arg", "skip_fastqc=true",
                  "--arg", "skip_cellbender=true", "--arg", "skip_multiqc=true")
        for r in ("qcatch_cohort_S1", "fastqc_cohort_S1",
                  "cellbender_removebackground_cohort_S1", "multiqc"):
            check(plan_has(pt, r, "skip"), "dry skip flags: %s not skipped" % r)
        check(plan_has(pt, "concat_h5ad_raw", "run"),
              "dry skip_cellbender: concat raw not scheduled")
        pt = plan("--arg", "simpleaf_index=refs/prebuilt_sa")
        check(plan_has(pt, "simpleaf_index", "skip")
              and plan_has(pt, "simpleaf_quant_cohort_S1", "run"),
              "dry simpleaf prebuilt: gating wrong")
        pt = plan("--arg", "gtf_source_fix=true")
        check(plan_has(pt, "gtf_source_fix", "run"),
              "dry gtf_source_fix: rule not scheduled when enabled")
    finally:
        sb.cleanup()


def test_arc_prebuilt_reference_guard():
    sb = Sandbox("cr-arc-prebuilt-guard")
    try:
        refs = sb.repo / "refs"
        (refs / "refdata.fa").write_text(">chr1\nACGTACGT\n")
        gtf = 'chr1\ttest\tgene\t1\t4\t.\t+\t.\tgene_id "g1";\n'
        (refs / "refdata_genes.gtf").write_text(gtf)
        (refs / "cellrangerarc.filtered.gtf").write_text(gtf)
        pre = refs / "prebuilt_arc"
        pre.mkdir()
        (pre / "reference.json").write_text('{"prebuilt": true}\n')
        sentinel = pre / "DO_NOT_DELETE.txt"
        sentinel.write_text("prebuilt-sentinel\n")

        # Prebuilt directory has no workflow marker: mkref must reuse it as-is
        # without invoking cellranger-arc mkref or deleting/overwriting files.
        p = sb.run("--arg", "aligner=cellrangerarc", "--arg", "protocol=auto",
                   "--arg", "cellrangerarc_reference=refs/prebuilt_arc",
                   "--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                   "--arg", "skip_cellbender=true",
                   "-t", "cellrangerarc_mkref", j=1, expect=0)
        out = p.stdout + p.stderr
        check("reusing it as a prebuilt reference" in out,
              "arc prebuilt reuse: missing reuse diagnostic: %s" % out[-500:])
        check(sentinel.is_file() and sentinel.read_text() == "prebuilt-sentinel\n"
              and (pre / "reference.json").read_text() == '{"prebuilt": true}\n',
              "arc prebuilt reuse: modified/deleted prebuilt reference")
        check(not (pre / ".oxo-flow-built-reference").exists(),
              "arc prebuilt reuse: prebuilt directory was marked as workflow-built")
        check(len([c for c in sb.calls("cellranger-arc") if "sub=mkref" in c["extra"]]) == 0,
              "arc prebuilt reuse: cellranger-arc mkref was invoked for unmarked reference")

        # A workflow-built reference (marker present) is safely replaced on
        # rerun: new content published, old content removed, no leftovers.
        built = refs / "built_arc"
        (built / "fasta").mkdir(parents=True)
        (built / "fasta" / "old.fa").write_text("old\n")
        (built / "reference.json").write_text('{"old": true}\n')
        (built / ".oxo-flow-built-reference").write_text("built\n")
        sb.clear_calls()
        p = sb.run("--arg", "aligner=cellrangerarc", "--arg", "protocol=auto",
                   "--arg", "cellrangerarc_reference=refs/built_arc",
                   "--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                   "--arg", "skip_cellbender=true",
                   "-t", "cellrangerarc_mkref", j=1, expect=0)
        if p.returncode == 0:
            mkr = [c for c in sb.calls("cellranger-arc") if "sub=mkref" in c["extra"]]
            check(len(mkr) == 1 and "genome=built_arc" in mkr[0]["extra"],
                  "arc built-rerun: mkref not called with built_arc: %r" %
                  [c["extra"] for c in mkr])
            check('"stub":"arc"' in (built / "reference.json").read_text(),
                  "arc built-rerun: new reference not published")
            check((built / ".oxo-flow-built-reference").is_file(),
                  "arc built-rerun: marker missing after replacement")
            check(not (built / "fasta" / "old.fa").exists(),
                  "arc built-rerun: stale old reference content survived")
            check(not any(q.name.startswith("built_arc.oxo-old")
                          for q in refs.iterdir()),
                  "arc built-rerun: move-aside backup directory leaked")
    finally:
        sb.cleanup()


def test_arc_staged_publish_rollback():
    """cellrangerarc_mkref must stage the new reference beside DEST (same
    filesystem, atomic rename) and fail closed when the final publish rename
    fails. The engine invalidates failed rules' declared outputs (a
    pre-existing output moves to <name>.oxo-failed and is never left live for
    the freshness gate), so the engine-level phase asserts the pre-attempt
    reference stays recoverable intact; the byte-for-byte rollback of the
    displaced reference is proven separately by executing the exact publish
    block extracted from main.oxoflow in an engine-free harness with the same
    mv interposer."""
    sb = Sandbox("cr-arc-staged-publish")
    try:
        refs = sb.repo / "refs"
        (refs / "refdata.fa").write_text(">chr1\nACGTACGT\n")
        gtf = 'chr1\ttest\tgene\t1\t4\t.\t+\t.\tgene_id "g1";\n'
        (refs / "refdata_genes.gtf").write_text(gtf)
        (refs / "cellrangerarc.filtered.gtf").write_text(gtf)
        built = refs / "built_arc"
        (built / "fasta").mkdir(parents=True)
        (built / "fasta" / "old.fa").write_text("old\n")
        (built / "reference.json").write_text('{"old": true}\n')
        (built / ".oxo-flow-built-reference").write_text("built\n")
        real_mv = shutil.which("mv")
        shim = sb.bin / "mv"
        # Every mv the rule issues is exactly `mv -- SRC DST`, so the SRC/DST
        # pair is the last two arguments. The injection fires only for the
        # staged-publish rename (SRC = .cellrangerarc_mkref-stage.*,
        # DST = refs/built_arc); displacement (`mv -- DEST DEST.oxo-old.N`)
        # and rollback (`mv -- DEST.oxo-old.N DEST`) pass through to real mv.
        shim.write_text(
            "#!/bin/sh\n"
            'a_prev=""\n'
            'a_last=""\n'
            'for a in "$@"; do\n'
            '    a_prev="$a_last"\n'
            '    a_last="$a"\n'
            "done\n"
            'src="$a_prev"\n'
            'dst="$a_last"\n'
            'case "$dst" in\n'
            "    *refs/built_arc|*refs/rollback_arc)\n"
            '        case "$src" in\n'
            "            *.cellrangerarc_mkref-stage.*)\n"
            '                echo "injected staged-publish failure" >&2\n'
            "                exit 1\n"
            "                ;;\n"
            "        esac\n"
            "        ;;\n"
            "esac\n"
            'exec "%s" "$@"\n' % real_mv)
        shim.chmod(0o755)

        def _read(path, missing="<missing>"):
            try:
                return path.read_text()
            except OSError:
                return missing

        p = sb.run("--arg", "aligner=cellrangerarc", "--arg", "protocol=auto",
                   "--arg", "cellrangerarc_reference=refs/built_arc",
                   "--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                   "--arg", "skip_cellbender=true",
                   "-t", "cellrangerarc_mkref", j=1, expect=1)
        out = p.stdout + p.stderr
        check("injected staged-publish failure" in out,
              "arc staged rollback: mv interposer did not intercept the staged publish: %s" % out[-500:])
        check("failed to publish new reference" in out,
              "arc staged rollback: missing publish-failure diagnostic: %s" % out[-500:])
        # The engine invalidates a failed rule's declared outputs (its
        # output_invalidation contract): a pre-existing output is moved aside
        # as <name>.oxo-failed and the live declared path is never left in a
        # state the freshness gate could trust. The pre-attempt reference must
        # therefore be recoverable intact — at the live path (older engines
        # without invalidation) or in the engine's recoverable aside — never
        # silently lost or half-replaced.
        aside = refs / "built_arc.oxo-failed"

        def _recovered():
            for cand in (built, aside):
                if (_read(cand / "reference.json") == '{"old": true}\n'
                        and _read(cand / "fasta" / "old.fa") == "old\n"
                        and (cand / ".oxo-flow-built-reference").is_file()):
                    return cand
            return None

        check(_recovered() is not None,
              "arc staged rollback: pre-attempt reference not recovered intact "
              "(live=%r aside=%r): %s" % (
                  sorted(q.name for q in refs.iterdir()),
                  _read(built / "reference.json")[:80], out[-400:]))
        check(not any(q.name.startswith("built_arc.oxo-old")
                      for q in refs.iterdir()),
              "arc staged rollback: move-aside backup leaked")
        check(not any(q.name.startswith(".cellrangerarc_mkref-stage.")
                      for q in refs.iterdir()),
              "arc staged rollback: staging directory leaked")

        # Engine-free proof of the publish-block rollback itself: execute the
        # exact publish block extracted from main.oxoflow (single source of
        # truth, no placeholders inside) with the interposer in place, and
        # require the displaced reference to be restored byte-for-byte.
        wf = (ROOT / "main.oxoflow").read_text()
        try:
            start = wf.index('mkdir -p "$(dirname "$DEST")"\n# Stage the freshly built')
            end = wf.index('\nfi\nSTAGE=""', start) + len('\nfi\nSTAGE=""')
        except ValueError:
            check(False, "arc staged rollback: publish block markers missing from "
                         "main.oxoflow; the publish block changed and the "
                         "engine-free rollback harness must be updated with it")
            return
        publish_block = wf[start:end]
        check("{" not in publish_block,
              "arc staged rollback: publish block gained a placeholder; "
              "the engine-free harness needs updating")
        work = sb.dir / "harness-work"
        (work / "rollback_arc").mkdir(parents=True)
        (work / "rollback_arc" / "reference.json").write_text('{"new": true}\n')
        (work / "rollback_arc" / ".oxo-flow-built-reference").write_text("built\n")
        roll = refs / "rollback_arc"
        (roll / "fasta").mkdir(parents=True)
        (roll / "fasta" / "old.fa").write_text("old\n")
        (roll / "reference.json").write_text('{"old": true}\n')
        (roll / ".oxo-flow-built-reference").write_text("built\n")
        harness = sb.dir / "publish_harness.sh"
        harness.write_text(
            "#!/usr/bin/env bash\n"
            "set -euo pipefail\n"
            "WORK=%s\n"
            "GENOME_NAME=rollback_arc\n"
            "DEST=%s\n"
            "%s\n" % (shlex.quote(str(work)), shlex.quote(str(roll)), publish_block))
        harness.chmod(0o755)

        def run_harness():
            return subprocess.run(["bash", str(harness)], cwd=sb.repo,
                                  env=sb.env({"PATH": "%s:%s" % (sb.bin, os.environ.get("PATH", ""))}),
                                  capture_output=True, text=True, timeout=120)

        p = run_harness()
        check(p.returncode != 0 and "injected staged-publish failure" in p.stderr,
              "arc rollback harness: injected publish must fail closed (rc=%s)" % p.returncode)
        check(_read(roll / "reference.json") == '{"old": true}\n'
              and _read(roll / "fasta" / "old.fa") == "old\n"
              and (roll / ".oxo-flow-built-reference").is_file(),
              "arc rollback harness: displaced reference not restored byte-for-byte")
        check(not any(q.name.startswith("rollback_arc.oxo-old")
                      for q in refs.iterdir()),
              "arc rollback harness: move-aside backup leaked")
        check(not any(q.name.startswith(".cellrangerarc_mkref-stage.")
                      for q in refs.iterdir()),
              "arc rollback harness: staging directory leaked")

        # Same harness without the interposer: the staged publish succeeds
        # atomically even though the staged copy was made from a WORK scratch
        # directory (same-fs rename at publish time).
        shim.unlink()
        p = run_harness()
        check(p.returncode == 0 and "PUBLISH" not in p.stderr,
              "arc rollback harness: clean staged publish failed (rc=%s): %s"
              % (p.returncode, p.stderr[-300:]))
        check(_read(roll / "reference.json") == '{"new": true}\n'
              and (roll / ".oxo-flow-built-reference").is_file(),
              "arc rollback harness: clean publish did not install the new reference")
        check(not any(q.name.startswith("rollback_arc.oxo-old")
                      for q in refs.iterdir()),
              "arc rollback harness: move-aside backup leaked after clean publish")
        check(not any(q.name.startswith(".cellrangerarc_mkref-stage.")
                      for q in refs.iterdir()),
              "arc rollback harness: staging directory leaked after clean publish")

        # Without the injected failure the staged publish succeeds; the stage
        # copy always sits beside DEST, so this holds even when TMPDIR scratch
        # lives on a different filesystem (the previous direct mv from TMPDIR
        # was a non-atomic cross-device copy+delete there).
        p = sb.run("--arg", "aligner=cellrangerarc", "--arg", "protocol=auto",
                   "--arg", "cellrangerarc_reference=refs/built_arc",
                   "--arg", "skip_fastqc=true", "--arg", "skip_multiqc=true",
                   "--arg", "skip_cellbender=true",
                   "-t", "cellrangerarc_mkref", j=1, expect=0)
        check('"stub":"arc"' in _read(built / "reference.json"),
              "arc staged publish: new reference not published after rollback recovery")
        check(not any(q.name.startswith(".cellrangerarc_mkref-stage.")
                      for q in refs.iterdir()),
              "arc staged publish: staging directory leaked")
        check(not any(q.name.startswith("built_arc.oxo-old")
                      for q in refs.iterdir()),
              "arc staged publish: move-aside backup leaked")
    finally:
        sb.cleanup()


TESTS = [
    test_default_simpleaf,
    test_scratch_concurrency,
    test_scratch_failure_cleanup,
    test_simpleaf_gates,
    test_kallisto_branches,
    test_star_branches,
    test_proprietary_boundary,
    test_cellranger_prebuilt_vdj,
    test_cellbender_fail_closed,
    test_reference_prep_fail_closed,
    test_spaced_and_metachar_paths,
    test_malicious_reference_paths,
    test_dryrun_branch_matrix,
    test_arc_prebuilt_reference_guard,
    test_arc_staged_publish_rollback,
]


def main():
    only = os.environ.get("SCRNASEQ_TEST_ONLY", "")
    selected = [fn for fn in TESTS if not only or fn.__name__ in only.split(",")]
    if not selected:
        print("no matching tests for SCRNASEQ_TEST_ONLY=%r" % only)
        sys.exit(1)
    for fn in selected:
        print("==> %s" % fn.__name__)
        try:
            fn()
        except Exception as exc:
            failures.append("%s raised %r" % (fn.__name__, exc))
            print("FAIL: %s raised %r" % (fn.__name__, exc))
    if failures:
        print("\n%d FAILURE(S):" % len(failures))
        for f in failures:
            print(" - %s" % f)
        sys.exit(1)
    print("PASS: branch tests")


if __name__ == "__main__":
    main()
