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
    only = os.environ.get("MUTATION_ONLY", "")
    if only and name not in [x.strip() for x in only.split(",") if x.strip()]:
        return
    tmp = Path(tempfile.mkdtemp(prefix="scrnaseq-mut-%s-" % name))
    repo = tmp / "repo"
    try:
        shutil.copytree(
            ROOT, repo,
            ignore=shutil.ignore_patterns(
                ".git", ".oxo-flow", "results", "logs", "__pycache__",
                ".test-venv", "*.pyc"),
        )
        mutate(repo)
        env = dict(os.environ)
        env["OXO"] = OXO
        if env_extra:
            env.update(env_extra)
        py = sys.executable
        if test_args[:1] == ["test/real_scripts_test.py"]:
            py = os.environ.get("REAL_H5AD_PYTHON", sys.executable)
        p = subprocess.run(
            [py] + test_args, cwd=repo, env=env,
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
    replace(repo / "envs/fastqc.yaml", "bioconda::fastqc=0.12.1=hdfd78af_0",
            "bioconda::fastqc=0.12.*=hdfd78af_0")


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
            'OUT_DIR="results/star/{sample}"\nrm -rf "$OUT_DIR"\nmkdir -p "$OUT_DIR"',
            'OUT_DIR="results/star/{sample}"\nmkdir -p "$OUT_DIR"')


def mut_simpleaf_shared_scratch(repo):
    replace(repo / "main.oxoflow",
            'WORK=$(mktemp -d "$SCRATCH_ROOT/simpleaf_quant.{sample}.XXXXXX")\n'
            "trap 'bash \"$CLEANUP_SCRIPT\" \"$WORK\"' EXIT\n"
            'cd "$WORK"\n'
            'export ALEVIN_FRY_HOME="$WORK"',
            'WORK="$REPO_ROOT/simpleaf_quant_shared"\n'
            'mkdir -p "$WORK"\n'
            'cd "$WORK"\n'
            'export ALEVIN_FRY_HOME="$WORK"')


def mut_qcatch_shared_output(repo):
    path = repo / "main.oxoflow"
    text = path.read_text()
    old = '"$WORK/qcatch"'
    if old not in text:
        raise SystemExit("mutation target missing: qcatch WORK output")
    path.write_text(text.replace(old, '"$REPO_ROOT/qcatch_shared"'))


def mut_multi_shared_config(repo):
    replace(repo / "main.oxoflow",
            'CONFIG_PATH="$WORK/cellranger_multi_config.csv"',
            'CONFIG_PATH="$REPO_ROOT/cellranger_multi_config.csv"')


def mut_multi_static_transcriptome(repo):
    replace(repo / "main.oxoflow",
            '    "{meta.cmo_fastq_1}", "{meta.cmo_fastq_2}",\n]',
            '    "{meta.cmo_fastq_1}", "{meta.cmo_fastq_2}",\n'
            '    "{config.transcriptome}",\n]')


def mut_kb_wrong_output_contract(repo):
    replace(repo / "main.oxoflow",
            'files="spliced.mtx spliced.barcodes.txt spliced.genes.txt '
            'unspliced.mtx unspliced.barcodes.txt unspliced.genes.txt"',
            'files="cells_x_genes.mtx"')


def mut_star_rg_quotes(repo):
    replace(repo / "main.oxoflow",
            'run_star --outSAMattrRGline "ID:{sample}" "SM:{sample}"',
            'run_star --outSAMattrRGline "ID:{sample}" "\'SM:{sample}\'"')


def mut_mkgtf_vdj_gate(repo):
    replace(repo / "main.oxoflow",
            "when = \"config.aligner == 'cellranger' && (config.build_cellranger_index || "
            "(config.cellranger_multi && config.cellranger_multi_vdj_reference == '' && "
            "!config.skip_cellrangermulti_vdjref))\"",
            "when = \"config.aligner == 'cellranger' && config.build_cellranger_index\"")


def mut_cr_count_chemistry(repo):
    replace(repo / "main.oxoflow",
            '--chemistry "$CHEM" --create-bam "{config.save_align_intermeds}"',
            '--chemistry {config.protocol} --create-bam "{config.save_align_intermeds}"')



def mut_concat_old_sample_id(repo):
    replace(repo / "scripts/concat_h5ad.py",
            "        stem = stem[: -len(suffix)]\n    else:",
            "        pass\n    else:")


def mut_kallisto_unsorted(repo):
    replace(repo / "scripts/mtx_to_h5ad_kallisto.py",
            "all_barcodes = sorted(set(nascent.obs_names) | set(mature.obs_names) "
            "| set(ambiguous.obs_names))",
            "all_barcodes = list(set(nascent.obs_names) | set(mature.obs_names) "
            "| set(ambiguous.obs_names))")


def mut_star_solo_single_token(repo):
    replace(repo / "main.oxoflow",
            '--soloFeatures "${SOLO_FEATURES[@]}"',
            '--soloFeatures "{config.star_feature}"')


def mut_star_velocyto_path(repo):
    replace(repo / "scripts/mtx_to_h5ad_star.py",
            'os.path.join(vel_root, "velocyto_%s" % input_type),',
            'os.path.join(vel_root, "velocyto_%s_old" % input_type),')


def mut_gtf_zero_match_fail_open(repo):
    replace(repo / "scripts/filter_gtf_for_genes_in_genome.py",
            "if n_lines_in_genome == 0:",
            "if False:")


def mut_gtf_last_line_log(repo):
    replace(repo / "scripts/filter_gtf_for_genes_in_genome.py",
            'logger.info("All sequence IDs from GTF: " + ", ".join(sorted(seq_names_in_gtf)))',
            'logger.info("All sequence IDs from GTF: " + ", ".join([seq_name_gtf]))')


def mut_safe_ref_root_allowed(repo):
    replace(repo / "scripts/safe_ref_path.py",
            "    if resolved == root:",
            "    if False:")
    replace(repo / "scripts/safe_ref_path.py",
            "    if not rel.parts:",
            "    if False:")


def mut_mkref_ignores_config_path(repo):
    replace(repo / "main.oxoflow",
            'TRANS_DEST=$(python3 "$SAFE_REF_HELPER" --path "{config.transcriptome}" --root refs)',
            'TRANS_DEST=$(python3 "$SAFE_REF_HELPER" --path "refs/cellranger_reference" --root refs)')


def mut_unquoted_gunzip_path(repo):
    replace(repo / "main.oxoflow",
            'IN="{config.fasta}"',
            'IN={config.fasta}')


def mut_no_gzip_integrity_test(repo):
    replace(repo / "main.oxoflow",
            'gzip -t "$IN" || { echo "ERROR: gzip FASTA input is truncated or corrupt: $IN" >&2; exit 1; }\n',
            "")


def mut_missing_coreutils_env(repo):
    replace(repo / "envs/simpleaf.yaml",
            "  - conda-forge::coreutils=9.5=hd590300_0\n",
            "")


def mut_fastqc_declared_resources(repo):
    replace(repo / "main.oxoflow",
            "mem_mb=$(( {effective_memory_mb} / {effective_threads} ))",
            "mem_mb=$(( {memory} / {threads} ))")

def mut_star_quadratic_feature_set(repo):
    replace(repo / "scripts/mtx_to_h5ad_star.py",
            "            state_genes = set(adata_state.var_names.astype(str))\n"
            "            missing_genes = [g for g in gene_ids if g not in state_genes]",
            "            missing_genes = [g for g in gene_ids if g not in set(adata_state.var_names.astype(str))]")


def mut_star_accepts_unsupported_feature(repo):
    replace(repo / "main.oxoflow",
            """    "Velocyto")
        echo "ERROR: unsupported star_feature value 'Velocyto': STARsolo Velocyto requires Gene features; use 'Gene Velocyto'" >&2
        exit 1
        ;;
    *)
        echo "ERROR: unsupported star_feature value '{config.star_feature}': only 'Gene' and 'Gene Velocyto' are supported" >&2
        exit 1
        ;;
esac""",
            """    "Velocyto") NEEDS_VELOCYTO=1 ;;
    *) NEEDS_VELOCYTO=0 ;;
esac""")


def mut_star_velocyto_dir_only_check(repo):
    replace(repo / "main.oxoflow",
            """if [ "$NEEDS_VELOCYTO" = "1" ]; then
    for sub in raw filtered; do
        [ -d "$SOLO/Velocyto/$sub" ] || { echo "ERROR: STARsolo Velocyto output directory missing: $SOLO/Velocyto/$sub" >&2; exit 1; }
        for f in barcodes.tsv features.tsv ambiguous.mtx spliced.mtx unspliced.mtx; do
            [ -s "$SOLO/Velocyto/$sub/$f" ] || { echo "ERROR: STARsolo Velocyto output file missing or empty: $SOLO/Velocyto/$sub/$f" >&2; exit 1; }
        done
    done
fi""",
            """if [ "$NEEDS_VELOCYTO" = "1" ]; then
    for sub in raw filtered; do
        [ -d "$SOLO/Velocyto/$sub" ] || { echo "ERROR: STARsolo Velocyto output directory missing: $SOLO/Velocyto/$sub" >&2; exit 1; }
    done
fi""")


def main():
    # A real-script mutation only counts as caught if the unmutated real suite
    # passes with the chosen interpreter; otherwise imports would fake a catch.
    real_py = os.environ.get("REAL_H5AD_PYTHON", sys.executable)
    if os.environ.get("REAL_TESTS_VERIFIED") != "1":
        pre = subprocess.run(
            [real_py, "test/real_scripts_test.py"], cwd=ROOT,
            capture_output=True, text=True, timeout=300)
        if pre.returncode != 0:
            print("ERROR: baseline real_scripts_test.py fails with %s:\n%s"
                  % (real_py, (pre.stdout + pre.stderr)[-2000:]))
            sys.exit(1)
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
    run_case("simpleaf-shared-scratch", mut_simpleaf_shared_scratch,
             ["test/run_branches.py"],
             {"SCRNASEQ_TEST_ONLY": "test_scratch_concurrency"})
    run_case("qcatch-shared-output", mut_qcatch_shared_output,
             ["test/run_branches.py"],
             {"SCRNASEQ_TEST_ONLY": "test_scratch_concurrency"})
    run_case("cellranger-multi-shared-config", mut_multi_shared_config,
             ["test/run_branches.py"],
             {"SCRNASEQ_TEST_ONLY": "test_scratch_concurrency"})
    run_case("cellranger-multi-static-transcriptome", mut_multi_static_transcriptome,
             ["test/check_contract.py"])
    run_case("kb-wrong-output-contract", mut_kb_wrong_output_contract,
             ["test/run_branches.py"],
             {"SCRNASEQ_TEST_ONLY": "test_kallisto_branches"})
    run_case("star-rg-literal-quotes", mut_star_rg_quotes,
             ["test/run_branches.py"],
             {"SCRNASEQ_TEST_ONLY": "test_star_branches"})
    run_case("cellranger-mkgtf-vdj-gate", mut_mkgtf_vdj_gate,
             ["test/run_branches.py"],
             {"SCRNASEQ_TEST_ONLY": "test_cellranger_prebuilt_vdj"})
    run_case("cellranger-count-chemistry", mut_cr_count_chemistry,
             ["test/run_branches.py"],
             {"SCRNASEQ_TEST_ONLY": "test_proprietary_boundary"})
    # Scientific-audit mutations (round 3).
    run_case("concat-old-sample-id", mut_concat_old_sample_id,
             ["test/real_scripts_test.py"],
             {"SCRNASEQ_REAL_ONLY": "test_concat_metadata"})
    run_case("kallisto-unsorted-set", mut_kallisto_unsorted,
             ["test/real_scripts_test.py"],
             {"SCRNASEQ_REAL_ONLY": "test_kallisto_determinism"})
    run_case("star-solo-features-single-token", mut_star_solo_single_token,
             ["test/run_branches.py"],
             {"SCRNASEQ_TEST_ONLY": "test_star_branches"})
    run_case("star-velocyto-path-mapping", mut_star_velocyto_path,
             ["test/real_scripts_test.py"],
             {"SCRNASEQ_REAL_ONLY": "test_star_velocyto_layers"})
    run_case("gtf-zero-match-fail-open", mut_gtf_zero_match_fail_open,
             ["test/real_scripts_test.py"],
             {"SCRNASEQ_REAL_ONLY": "test_filter_gtf"})
    run_case("gtf-last-line-logging", mut_gtf_last_line_log,
             ["test/real_scripts_test.py"],
             {"SCRNASEQ_REAL_ONLY": "test_filter_gtf"})
    run_case("safe-ref-root-allowed", mut_safe_ref_root_allowed,
             ["test/real_scripts_test.py"],
             {"SCRNASEQ_REAL_ONLY": "test_safe_ref_path"})
    run_case("mkref-ignores-config-path", mut_mkref_ignores_config_path,
             ["test/run_branches.py"],
             {"SCRNASEQ_TEST_ONLY": "test_malicious_reference_paths"})
    run_case("unquoted-gunzip-path", mut_unquoted_gunzip_path,
             ["test/run_branches.py"],
             {"SCRNASEQ_TEST_ONLY": "test_spaced_and_metachar_paths"})
    run_case("no-gzip-integrity-test", mut_no_gzip_integrity_test,
             ["test/run_branches.py"],
             {"SCRNASEQ_TEST_ONLY": "test_reference_prep_fail_closed"})
    run_case("missing-coreutils-env", mut_missing_coreutils_env,
             ["test/env_audit.py"])
    run_case("fastqc-declared-resources", mut_fastqc_declared_resources,
             ["test/check_contract.py"])
    run_case("star-quadratic-feature-set", mut_star_quadratic_feature_set,
             ["test/real_scripts_test.py"],
             {"SCRNASEQ_REAL_ONLY": "test_star_velocyto_scale"})
    run_case("star-accepts-unsupported-feature", mut_star_accepts_unsupported_feature,
             ["test/run_branches.py"],
             {"SCRNASEQ_TEST_ONLY": "test_star_branches"})
    run_case("star-velocyto-dir-only-check", mut_star_velocyto_dir_only_check,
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
