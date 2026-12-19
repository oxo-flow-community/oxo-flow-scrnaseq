#!/usr/bin/env python3
"""Mutation self-tests: each reintroduced defect must be caught by the suite.

For each mutation, copy the repository into a temp dir, apply one targeted
defect, run the relevant offline or branch test in the copy, and require a
nonzero exit. A mutation that survives means the corresponding guard is weak.
"""
import gzip
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OXO = os.environ.get("OXO", "oxo-flow")
failures = []


def run_case(name, mutate, test_args, env_extra=None):
    tmp = Path(tempfile.mkdtemp(prefix="scrnaseq-mut-%s-" % name))
    repo = tmp / "repo"
    try:
        shutil.copytree(
            ROOT, repo,
            ignore=shutil.ignore_patterns(
                ".git", ".oxo-flow", "results", "logs", "__pycache__", "*.pyc"),
        )
        mutate(repo)
        env = dict(os.environ)
        env["OXO"] = OXO
        if env_extra:
            env.update(env_extra)
        p = subprocess.run(
            [sys.executable] + test_args, cwd=repo, env=env,
            capture_output=True, text=True, timeout=300)
        if p.returncode == 0:
            failures.append("%s: mutation survived (%s)" % (name, " ".join(test_args)))
            print("FAIL (survived): %s" % name)
        else:
            print("caught: %s" % name)
    except subprocess.TimeoutExpired:
        failures.append("%s: test timed out" % name)
        print("FAIL (timeout): %s" % name)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def replace(path, old, new, count=1):
    text = path.read_text()
    if old not in text:
        raise SystemExit("mutation target missing in %s: %r" % (path, old[:60]))
    path.write_text(text.replace(old, new, count))


def mut_strict(repo):
    replace(repo / "main.oxoflow", 'shell = """\nset -euo pipefail\n', 'shell = """\n', 1)


def mut_container(repo):
    replace(repo / "main.oxoflow", 'conda = "envs/fastqc.yaml"',
            'singularity = "docker://quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0"')


def mut_unpinned(repo):
    replace(repo / "envs/fastqc.yaml", "bioconda::fastqc=0.12.1",
            "bioconda::fastqc>=0.12")


def mut_stale_hash(repo):
    with open(repo / "scripts" / "barcodes.py", "a") as fh:
        fh.write("\n# mutation: helper changed without updating env hash\n")


def mut_default_aligner(repo):
    replace(repo / "main.oxoflow", 'aligner = "simpleaf"', 'aligner = "cellranger"')


def mut_small_genome(repo):
    old = gzip.open(repo / "refs" / "refdata.fa.gz", "rt").read()
    seq = "".join(l.strip() for l in old.splitlines() if not l.startswith(">"))
    small = ">chr1\n" + seq[:2000] + "\n"
    (repo / "refs" / "refdata.fa.gz").write_bytes(gzip.compress(small.encode()))


def mut_guard(repo):
    replace(repo / "main.oxoflow",
            "command -v cellranger >/dev/null 2>&1 || {\n"
            "    echo \"ERROR: cellranger_mkgtf requires",
            "true || {\n"
            "    echo \"ERROR: cellranger_mkgtf requires")


def mut_chemistry(repo):
    replace(repo / "main.oxoflow", '    10XV2) CHEM="10xv2"',
            '    10XV2) CHEM="10xv2-wrong"')


def mut_rerun_cleanup(repo):
    replace(repo / "main.oxoflow",
            "rm -rf results/star/{sample}\nmkdir -p results/star/{sample}",
            "mkdir -p results/star/{sample}")


def main():
    # Static / offline mutations.
    run_case("strict-mode-removed", mut_strict, ["test/check_contract.py"])
    run_case("container-directive", mut_container, ["test/env_audit.py"])
    run_case("unpinned-dependency", mut_unpinned, ["test/env_audit.py"])
    run_case("stale-helper-hash", mut_stale_hash, ["test/env_audit.py"])
    run_case("default-aligner-cellranger", mut_default_aligner, ["test/check_contract.py"])
    run_case("fixture-genome-2kb", mut_small_genome, ["test/check_contract.py"])
    run_case("proprietary-guard-removed", mut_guard, ["test/check_contract.py"])
    # Executed branch mutations.
    run_case("simpleaf-chemistry-mapping", mut_chemistry,
             ["test/run_branches.py"],
             {"SCRNASEQ_TEST_ONLY": "test_default_simpleaf"})
    run_case("star-rerun-cleanup", mut_rerun_cleanup,
             ["test/run_branches.py"],
             {"SCRNASEQ_TEST_ONLY": "test_star_branches"})
    if failures:
        print("\n%d MUTATION FAILURE(S):" % len(failures))
        for f in failures:
            print(" - %s" % f)
        sys.exit(1)
    print("PASS: all mutations caught")


if __name__ == "__main__":
    main()
