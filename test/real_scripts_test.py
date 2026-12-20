#!/usr/bin/env python3
"""Real (non-stub) semantic/numeric tests for repo-local scientific scripts.

Requires anndata/scanpy/pandas/scipy/numpy (the CI test job installs the pinned
versions into a venv and sets REAL_H5AD_PYTHON). Exercises concat_h5ad.py,
mtx_to_h5ad_star.py (Velocyto layers), mtx_to_h5ad_kallisto.py (deterministic
barcode ordering), filter_gtf_for_genes_in_genome.py (fail-closed reference
prep) and safe_ref_path.py (destructive-path guard) on minimal fixtures plus
a 25k-feature STAR Velocyto scale/performance fixture.
"""
import gzip
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
PY = sys.executable
errors = []


def check(cond, msg):
    if not cond:
        errors.append(msg)
        print("FAIL: %s" % msg)


def run(cmd, cwd=None, env_extra=None, expect=0, timeout=180):
    env = dict(os.environ)
    if env_extra:
        env.update(env_extra)
    p = subprocess.run([str(x) for x in cmd], cwd=cwd, env=env,
                       capture_output=True, text=True, timeout=timeout)
    if expect is not None and p.returncode != expect:
        errors.append("command %r exited %d (expected %d): %s" %
                      ([str(x) for x in cmd], p.returncode, expect,
                       (p.stdout + p.stderr)[-1500:]))
        print("FAIL: command %r exited %d (expected %d)" %
              ([str(x) for x in cmd], p.returncode, expect))
        print((p.stdout + p.stderr)[-1500:])
    return p


def dense_matrix(obj, layer=None):
    if hasattr(obj, "to_memory"):
        obj = obj.to_memory()
    mat = obj.layers[layer] if layer is not None else obj.X
    return mat.toarray() if hasattr(mat, "toarray") else np.asarray(mat)


def write_mtx(path, rows, cols, entries):
    """entries: list of (row1, col1, value) 1-based."""
    lines = ["%%MatrixMarket matrix coordinate integer general",
             "% synthetic real-script fixture",
             "%d %d %d" % (rows, cols, len(entries))]
    lines += ["%d %d %d" % e for e in entries]
    text = "\n".join(lines) + "\n"
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if str(path).endswith(".gz"):
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)


def write_gz(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write(text)


def test_concat_metadata():
    with tempfile.TemporaryDirectory(prefix="real-concat-") as td:
        td = Path(td)
        sheet = td / "sample sheet's.csv"
        sheet.write_text(
            "sample,fastq_1,fastq_2,protocol,expected_cells\n"
            "S1,a,b,\"10xV2\",500\n"
            "S2,c,d,\"10xV2\",800\n"
        )
        for itype in ("filtered", "raw", "cellbender_filter"):
            for s, vals in (("S1", [[1.0, 2.0], [3.0, 4.0]]),
                            ("S2", [[10.0, 20.0], [30.0, 40.0]])):
                a = ad.AnnData(
                    X=np.array(vals, dtype=float),
                    obs=pd.DataFrame(index=["%s_b1" % s, "%s_b2" % s]),
                    var=pd.DataFrame(index=["g1", "g2"]),
                )
                inp = td / ("space %s" % s) / ("%s_%s_matrix.h5ad" % (s, itype))
                inp.parent.mkdir(parents=True, exist_ok=True)
                a.write_h5ad(inp)
            out = td / ("combined_%s.h5ad" % itype)
            p = run([PY, ROOT / "scripts/concat_h5ad.py",
                     "--inputs",
                     td / "space S1" / ("S1_%s_matrix.h5ad" % itype),
                     td / "space S2" / ("S2_%s_matrix.h5ad" % itype),
                     "--samplesheet", sheet,
                     "--input-type", itype,
                     "--output", out], cwd=td)
            if p.returncode != 0:
                continue
            a = ad.read_h5ad(out)
            check(set(a.obs["sample"].astype(str)) == {"S1", "S2"},
                  "concat %s: obs['sample'] wrong: %r" % (itype, list(a.obs["sample"])))
            check("S1" in set(a.obs["sample"]) and "S2" in set(a.obs["sample"]),
                  "concat %s: obs sample labels include input_type suffix" % itype)
            for col, val in (("protocol", "10xV2"), ("expected_cells", None)):
                check(col in a.obs.columns, "concat %s: missing samplesheet column %s" % (itype, col))
                if col in a.obs.columns:
                    check(not a.obs[col].astype(str).str.lower().eq("nan").any(),
                          "concat %s: NaN in samplesheet column %s: %r" %
                          (itype, col, a.obs[col].tolist()))
            check(all(str(x) == "10xV2" for x in a.obs["protocol"]),
                  "concat %s: protocol metadata wrong: %r" % (itype, a.obs["protocol"].tolist()))
            check(all(str(x) in ("500", "800") for x in a.obs["expected_cells"]),
                  "concat %s: expected_cells metadata wrong: %r" %
                  (itype, a.obs["expected_cells"].tolist()))
            # numeric: per-sample total sums preserved
            sums = {}
            for s, expected_total in (("S1", 10.0), ("S2", 100.0)):
                mask = a.obs["sample"].astype(str) == s
                total = float(dense_matrix(a[mask]).sum())
                sums[s] = total
                check(abs(total - expected_total) < 1e-6,
                      "concat %s: numeric total for %s = %s, expected %s" %
                      (itype, s, total, expected_total))
            check(len(set(a.obs_names)) == a.n_obs, "concat %s: obs_names not unique" % itype)

        # missing sample in samplesheet must fail closed (no 'nan' join)
        missing_sheet = td / "missing.csv"
        missing_sheet.write_text(
            "sample,fastq_1,fastq_2,protocol,expected_cells\n"
            "S1,a,b,\"10xV2\",500\n"
        )
        out_bad = td / "bad_missing.h5ad"
        p = run([PY, ROOT / "scripts/concat_h5ad.py",
                 "--inputs", td / "space S1" / "S1_filtered_matrix.h5ad",
                 td / "space S2" / "S2_filtered_matrix.h5ad",
                 "--samplesheet", missing_sheet,
                 "--input-type", "filtered", "--output", out_bad], cwd=td, expect=1)
        check("missing from samplesheet" in (p.stdout + p.stderr),
              "concat missing sample: expected fail-closed diagnostic")
        check(not out_bad.exists(), "concat missing sample: output written on failure")

        # replicate metadata collapse is deterministic across PYTHONHASHSEED
        rep_sheet = td / "replicates.csv"
        rep_sheet.write_text(
            "sample,fastq_1,protocol,expected_cells\n"
            "S1,a,10xV3,500\nS1,b,10xV2,500\nS2,c,10xV2,800\n"
        )
        outputs = []
        for seed in ("1", "2"):
            out = td / ("rep_%s.h5ad" % seed)
            p = run([PY, ROOT / "scripts/concat_h5ad.py",
                     "--inputs", td / "space S1" / "S1_filtered_matrix.h5ad",
                     td / "space S2" / "S2_filtered_matrix.h5ad",
                     "--samplesheet", rep_sheet,
                     "--input-type", "filtered", "--output", out],
                    cwd=td, env_extra={"PYTHONHASHSEED": seed})
            if p.returncode == 0:
                b = ad.read_h5ad(out)
                outputs.append((list(b.obs["protocol"]), list(b.obs["expected_cells"]),
                                list(b.obs_names), dense_matrix(b).tolist()))
        if len(outputs) == 2:
            check(outputs[0] == outputs[1],
                  "concat replicate metadata depends on PYTHONHASHSEED: %r vs %r" %
                  (outputs[0][0], outputs[1][0]))
            check("10xV2,10xV3" in outputs[0][0],
                  "concat replicate protocol not deterministically merged: %r" % outputs[0][0])


def make_star_solo(base, input_type, gene_vals):
    """gene_vals: list of (gene_id, gene_symbol, [(cell, value), ...])."""
    solo = Path(base) / "Solo.out"
    gdir = solo / "Gene" / input_type
    cells = []
    for _gid, _sym, entries in gene_vals:
        for cell, _v in entries:
            if cell not in cells:
                cells.append(cell)
    # deterministic cell order
    cells = sorted(cells)
    barcodes = [c + "-1" for c in cells]
    features = gene_vals
    write_gz(gdir / "barcodes.tsv.gz", "\n".join(barcodes) + "\n")
    write_gz(gdir / "features.tsv.gz",
             "".join("%s\t%s\tGene Expression\n" % (g[0], g[1]) for g in features))
    entries = []
    for r, (_gid, _sym, vals) in enumerate(gene_vals, 1):
        for cell, v in vals:
            entries.append((r, cells.index(cell) + 1, int(v)))
    write_mtx(gdir / "matrix.mtx.gz", len(features), len(cells), entries)
    return solo


def write_velocyto_dir(solo, input_type, features, cells, matrices):
    vdir = Path(solo) / "Velocyto" / ("velocyto_%s" % input_type)
    write_gz(vdir / "barcodes.tsv.gz", "\n".join(c + "-1" for c in cells) + "\n")
    write_gz(vdir / "features.tsv.gz",
             "".join("%s\t%s\n" % (gid, sym) for gid, sym in features))
    for name, vals in matrices.items():
        # vals is features x cells
        entries = []
        for r, row in enumerate(vals, 1):
            for c, v in enumerate(row, 1):
                if v:
                    entries.append((r, c, int(v)))
        write_mtx(vdir / ("%s.mtx.gz" % name), len(features), len(cells), entries)


def test_star_velocyto_layers():
    with tempfile.TemporaryDirectory(prefix="real-star vel-") as td:
        td = Path(td)
        features = [("gene1.1", "gene1"), ("gene2.1", "gene2")]
        gene_vals = [
            ("gene1.1", "gene1", [("c1", 5), ("c2", 0)]),
            ("gene2.1", "gene2", [("c1", 0), ("c2", 7)]),
        ]
        solo = make_star_solo(td, "raw", gene_vals)
        # reversed feature order in Velocyto + c2 missing to test alignment/zero-fill
        vel_features = [("gene2.1", "gene2"), ("gene1.1", "gene1")]
        write_velocyto_dir(solo, "raw", vel_features, ["c1"], {
            "spliced": [[20], [10]],
            "unspliced": [[200], [100]],
            "ambiguous": [[2], [1]],
        })
        # filtered dir with distinct values
        fgene_vals = [
            ("gene1.1", "gene1", [("c1", 50)]),
            ("gene2.1", "gene2", [("c1", 70)]),
        ]
        make_star_solo(td, "filtered", fgene_vals)
        write_velocyto_dir(solo, "filtered", features, ["c1"], {
            "spliced": [[110], [120]],
            "unspliced": [[130], [140]],
            "ambiguous": [[150], [160]],
        })
        for itype, exp_spl, exp_uns, exp_amb in (
            ("raw", {"c1": [10, 20], "c2": [0, 0]}, {"c1": [100, 200], "c2": [0, 0]},
             {"c1": [1, 2], "c2": [0, 0]}),
            ("filtered", {"c1": [110, 120]}, {"c1": [130, 140]}, {"c1": [150, 160]}),
        ):
            out = td / ("star_%s.h5ad" % itype)
            p = run([PY, ROOT / "scripts/mtx_to_h5ad_star.py",
                     "--input", solo / "Gene" / itype,
                     "--output", out, "--sample", "S1"], cwd=td)
            if p.returncode != 0:
                continue
            a = ad.read_h5ad(out)
            check(a.obs["sample"].tolist() == ["S1"] * a.n_obs,
                  "star %s: obs sample wrong" % itype)
            check({"count", "spliced", "unspliced", "ambiguous"}.issubset(set(a.layers)),
                  "star %s: Velocyto layers missing: %r" % (itype, list(a.layers)))
            if "spliced" not in a.layers:
                continue
            for barcode, expected in exp_spl.items():
                obs = "%s-1" % barcode
                check(obs in a.obs_names, "star %s: missing barcode %s" % (itype, obs))
                if obs in a.obs_names:
                    got = dense_matrix(a[obs], "spliced").ravel().tolist()
                    check(got == expected,
                          "star %s: spliced layer for %s = %r expected %r" %
                          (itype, obs, got, expected))
            for barcode, expected in exp_uns.items():
                obs = "%s-1" % barcode
                if obs in a.obs_names:
                    got = dense_matrix(a[obs], "unspliced").ravel().tolist()
                    check(got == expected,
                          "star %s: unspliced layer for %s = %r expected %r" %
                          (itype, obs, got, expected))
            for barcode, expected in exp_amb.items():
                obs = "%s-1" % barcode
                if obs in a.obs_names:
                    got = dense_matrix(a[obs], "ambiguous").ravel().tolist()
                    check(got == expected,
                          "star %s: ambiguous layer for %s = %r expected %r" %
                          (itype, obs, got, expected))
            # count layer numeric values
            if itype == "raw":
                got_count = dense_matrix(a["c1-1"], "count").ravel().tolist()
                check(got_count == [5, 0] or got_count == [0, 5] or sum(got_count) == 5,
                      "star raw: count layer total not preserved: %r" % got_count)

        # Gene-only Solo.out (no Velocyto dir) must still convert without layers
        solo_only = td / "GeneOnly"
        make_star_solo(solo_only, "raw", gene_vals)
        out_only = td / "star_only.h5ad"
        p = run([PY, ROOT / "scripts/mtx_to_h5ad_star.py",
                 "--input", solo_only / "Solo.out" / "Gene" / "raw",
                 "--output", out_only, "--sample", "S1"], cwd=td)
        if p.returncode == 0:
            a = ad.read_h5ad(out_only)
            check("spliced" not in a.layers,
                  "star gene-only: unexpected Velocyto layer present")


def test_star_velocyto_scale():
    """20k+ feature reference: regression guard for the O(G^2) feature-set bug.

    The old ``g not in set(adata_state.var_names)`` comprehension rebuilt the
    feature set for every gene (tens of seconds per matrix at 20k-30k features);
    the hoisted set makes this fixture complete in a few seconds.  A timeout or
    >45 s elapsed is a failure, not merely a slow test.
    """
    with tempfile.TemporaryDirectory(prefix="real-star-scale-") as td:
        td = Path(td)
        n_features = 25000
        solo = td / "Solo.out"
        gdir = solo / "Gene" / "raw"
        features = "".join("gene%05d.1\tgene%05d\tGene Expression\n" % (i, i)
                           for i in range(1, n_features + 1))
        write_gz(gdir / "features.tsv.gz", features)
        write_gz(gdir / "barcodes.tsv.gz", "c1-1\n")
        write_mtx(gdir / "matrix.mtx.gz", n_features, 1, [(1, 1, 5), (n_features, 1, 7)])
        vdir = solo / "Velocyto" / "velocyto_raw"
        write_gz(vdir / "features.tsv.gz",
                 "".join("gene%05d.1\tgene%05d\n" % (i, i)
                         for i in range(1, n_features + 1)))
        write_gz(vdir / "barcodes.tsv.gz", "c1-1\n")
        write_mtx(vdir / "spliced.mtx", n_features, 1, [(n_features, 1, 11)])
        write_mtx(vdir / "unspliced.mtx", n_features, 1, [(1, 1, 13)])
        write_mtx(vdir / "ambiguous.mtx", n_features, 1, [(n_features, 1, 17)])
        out = td / "scale.h5ad"
        t0 = time.monotonic()
        try:
            p = run([PY, ROOT / "scripts/mtx_to_h5ad_star.py",
                     "--input", gdir, "--output", out, "--sample", "S1"],
                    cwd=td, timeout=60)
        except subprocess.TimeoutExpired:
            check(False, "STAR Velocyto conversion of %d features exceeded 60s "
                         "(quadratic feature-set regression?)" % n_features)
            return
        elapsed = time.monotonic() - t0
        if p.returncode == 0:
            check(elapsed < 45.0,
                  "STAR Velocyto conversion of %d features took %.1fs (>=45s; "
                  "quadratic feature-set regression?)" % (n_features, elapsed))
            a = ad.read_h5ad(out)
            check(a.shape == (1, n_features),
                  "STAR scale: output shape %r != (1, %d)" % (a.shape, n_features))
            if "c1-1" in a.obs_names:
                spl = dense_matrix(a["c1-1"], "spliced").ravel()
                uns = dense_matrix(a["c1-1"], "unspliced").ravel()
                amb = dense_matrix(a["c1-1"], "ambiguous").ravel()
                check(len(spl) == n_features and spl[-1] == 11,
                      "STAR scale: spliced edge value wrong: %r" % spl[-3:].tolist())
                check(len(uns) == n_features and uns[0] == 13,
                      "STAR scale: unspliced edge value wrong: %r" % uns[:3].tolist())
                check(len(amb) == n_features and amb[-1] == 17,
                      "STAR scale: ambiguous edge value wrong: %r" % amb[-3:].tolist())


def test_kallisto_determinism():
    with tempfile.TemporaryDirectory(prefix="real-kb-") as td:
        td = Path(td)
        t2g = td / "t2g.txt"
        t2g.write_text("tx1\tgene1\tgene1\ntx2\tgene2\tgene2\n")

        # lamanno: different barcode sets -> missing-cell fill + sorted obs
        lam = td / "lamanno"
        write_mtx(lam / "spliced.mtx", 2, 2, [(1, 1, 1), (2, 2, 2)])
        (lam / "spliced.barcodes.txt").write_text("b2\nb1\n")
        (lam / "spliced.genes.txt").write_text("gene1\ngene2\n")
        write_mtx(lam / "unspliced.mtx", 2, 2, [(1, 1, 3), (2, 2, 4)])
        (lam / "unspliced.barcodes.txt").write_text("b3\nb2\n")
        (lam / "unspliced.genes.txt").write_text("gene1\ngene2\n")
        outs = []
        for seed in ("1", "2"):
            out = td / ("lam_%s.h5ad" % seed)
            p = run([PY, ROOT / "scripts/mtx_to_h5ad_kallisto.py",
                     "--input", lam, "--output", out, "--sample", "S1",
                     "--t2g", t2g, "--workflow", "lamanno"],
                    cwd=td, env_extra={"PYTHONHASHSEED": seed})
            if p.returncode == 0:
                a = ad.read_h5ad(out)
                outs.append((list(a.obs_names),
                             dense_matrix(a, "spliced").tolist(),
                             dense_matrix(a, "unspliced").tolist(),
                             dense_matrix(a).tolist()))
        if len(outs) == 2:
            check(outs[0] == outs[1],
                  "kallisto lamanno output depends on PYTHONHASHSEED")
            check(outs[0][0] == ["b1", "b2", "b3"],
                  "kallisto lamanno obs_names not sorted: %r" % outs[0][0])
            # exact per-barcode alignment: spliced b2->gene1=1, b1->gene2=2;
            # unspliced b3->gene1=3, b2->gene2=4; missing cells are zero rows.
            exp_spliced = [[0.0, 2.0], [1.0, 0.0], [0.0, 0.0]]
            exp_unspliced = [[0.0, 0.0], [0.0, 4.0], [3.0, 0.0]]
            check(outs[0][1] == exp_spliced,
                  "kallisto lamanno spliced per-barcode values wrong: %r" % outs[0][1])
            check(outs[0][2] == exp_unspliced,
                  "kallisto lamanno unspliced per-barcode values wrong: %r" % outs[0][2])

        # nac: same shared barcodes but unsorted; deterministic obs + layers
        nac = td / "nac"
        nac.mkdir()
        (nac / "cells_x_genes.barcodes.txt").write_text("c3\nc1\nc2\n")
        (nac / "cells_x_genes.genes.txt").write_text("gene1\ngene2\n")
        write_mtx(nac / "cells_x_genes.mature.mtx", 3, 2,
                  [(1, 1, 1), (2, 1, 2), (3, 2, 3)])
        write_mtx(nac / "cells_x_genes.nascent.mtx", 3, 2,
                  [(1, 1, 10), (2, 1, 20), (3, 2, 30)])
        write_mtx(nac / "cells_x_genes.ambiguous.mtx", 3, 2,
                  [(1, 1, 100), (2, 1, 200), (3, 2, 300)])
        nouts = []
        for seed in ("1", "2"):
            out = td / ("nac_%s.h5ad" % seed)
            p = run([PY, ROOT / "scripts/mtx_to_h5ad_kallisto.py",
                     "--input", nac, "--output", out, "--sample", "S1",
                     "--t2g", t2g, "--workflow", "nac"],
                    cwd=td, env_extra={"PYTHONHASHSEED": seed})
            if p.returncode == 0:
                a = ad.read_h5ad(out)
                nouts.append((list(a.obs_names),
                              dense_matrix(a, "mature").tolist(),
                              dense_matrix(a).tolist()))
        if len(nouts) == 2:
            check(nouts[0] == nouts[1],
                  "kallisto nac output depends on PYTHONHASHSEED")
            check(nouts[0][0] == ["c1", "c2", "c3"],
                  "kallisto nac obs_names not sorted: %r" % nouts[0][0])
            # X = mature + nascent + ambiguous; check c1 row totals per column
            x = np.array(nouts[0][2])
            check(float(x.sum()) == (1 + 10 + 100) + (2 + 20 + 200) + (3 + 30 + 300),
                  "kallisto nac summed X numeric wrong: %r" % x.tolist())


def test_filter_gtf():
    with tempfile.TemporaryDirectory(prefix="real-gtf-") as td:
        td = Path(td)
        fasta = td / "genome.fa"
        fasta.write_text(">chr1 description\nACGTACGT\n")
        good_gtf = td / "good.gtf"
        good_gtf.write_text('chr1\ttest\texon\t1\t4\t.\t+\t.\tgene_id "g1";\n')
        out = td / "out.gtf"
        p = run([PY, ROOT / "scripts/filter_gtf_for_genes_in_genome.py",
                 "--gtf", good_gtf, "--fasta", fasta, "-o", out], cwd=td)
        if p.returncode == 0:
            check(out.is_file() and out.read_text() == good_gtf.read_text(),
                  "filter_gtf valid: output mismatch")
            check("All sequence IDs from GTF: chr1" in (p.stdout + p.stderr),
                  "filter_gtf valid: sorted GTF sequence log missing: %s" %
                  (p.stdout + p.stderr)[-500:])

        # multiple GTF seqnames, only one in genome: matching line kept and all
        # seqnames logged in sorted order (last-line logging bug would hide chr1)
        multi_gtf = td / "multi.gtf"
        line_un = 'chrUn\ttest\texon\t1\t4\t.\t+\t.\tgene_id "u1";\n'
        multi_gtf.write_text(line_un + good_gtf.read_text())
        out_multi = td / "multi_out.gtf"
        p = run([PY, ROOT / "scripts/filter_gtf_for_genes_in_genome.py",
                 "--gtf", multi_gtf, "--fasta", fasta, "-o", out_multi], cwd=td)
        if p.returncode == 0:
            check(out_multi.is_file() and out_multi.read_text() == good_gtf.read_text(),
                  "filter_gtf multi-seq: matching line dropped/extra kept: %r" %
                  (out_multi.read_text() if out_multi.is_file() else None))
            check("All sequence IDs from GTF: chr1, chrUn" in (p.stdout + p.stderr),
                  "filter_gtf multi-seq: sorted GTF sequence log wrong: %s" %
                  (p.stdout + p.stderr)[-500:])

        bad_fasta = td / "bad.fa"
        bad_fasta.write_text(">chr2\nACGT\n")
        out_nomatch = td / "nomatch.gtf"
        p = run([PY, ROOT / "scripts/filter_gtf_for_genes_in_genome.py",
                 "--gtf", good_gtf, "--fasta", bad_fasta, "-o", out_nomatch], cwd=td, expect=1)
        check("no GTF feature lines matched" in (p.stdout + p.stderr),
              "filter_gtf zero-match: expected fail-closed diagnostic")
        check(not out_nomatch.exists(), "filter_gtf zero-match: output file created")

        empty = td / "empty.fa"
        empty.write_text("")
        p = run([PY, ROOT / "scripts/filter_gtf_for_genes_in_genome.py",
                 "--gtf", good_gtf, "--fasta", empty, "-o", td / "o1.gtf"], cwd=td, expect=1)
        check("empty" in (p.stdout + p.stderr).lower(),
              "filter_gtf empty FASTA: expected empty-input diagnostic")

        header_only = td / "header_only.fa"
        header_only.write_text(">chr1 description\n")
        p = run([PY, ROOT / "scripts/filter_gtf_for_genes_in_genome.py",
                 "--gtf", good_gtf, "--fasta", header_only, "-o", td / "o_header.gtf"],
                cwd=td, expect=1)
        check("no sequence data" in (p.stdout + p.stderr),
              "filter_gtf header-only FASTA: expected no-sequence-data diagnostic")

        empty_gtf = td / "empty.gtf"
        empty_gtf.write_text("")
        p = run([PY, ROOT / "scripts/filter_gtf_for_genes_in_genome.py",
                 "--gtf", empty_gtf, "--fasta", fasta, "-o", td / "o2.gtf"], cwd=td, expect=1)
        check("empty" in (p.stdout + p.stderr).lower(),
              "filter_gtf empty GTF: expected empty-input diagnostic")

        malformed = td / "malformed.gtf"
        malformed.write_text("chr1\ttest\n")
        p = run([PY, ROOT / "scripts/filter_gtf_for_genes_in_genome.py",
                 "--gtf", malformed, "--fasta", fasta, "-o", td / "o3.gtf"], cwd=td, expect=1)
        check("malformed GTF" in (p.stdout + p.stderr),
              "filter_gtf malformed GTF: expected malformed-input diagnostic")


def test_safe_ref_path():
    with tempfile.TemporaryDirectory(prefix="real-safe-") as td:
        td = Path(td)
        (td / "refs").mkdir()
        (td / "outside").mkdir()
        helper = ROOT / "scripts/safe_ref_path.py"
        p = run([PY, helper, "--path", "refs/ok_ref", "--root", "refs"], cwd=td)
        if p.returncode == 0:
            check(Path(p.stdout.strip()) == (td / "refs" / "ok_ref").resolve(),
                  "safe_ref_path valid relative path resolved wrong: %r" % p.stdout)
        p = run([PY, helper, "--path", "refs/sub/ok", "--root", "refs"], cwd=td)
        check(p.returncode == 0, "safe_ref_path nested valid path rejected")
        for bad in ("", "/", "refs", "refs/", "refs/..", "../outside/x", "outside/x",
                    str(td / "outside" / "x"), "refs/../outside/y"):
            p = run([PY, helper, "--path", bad, "--root", "refs"], cwd=td, expect=1)
            check(p.returncode == 1, "safe_ref_path accepted unsafe path %r" % bad)


def main():
    only = {x.strip() for x in os.environ.get("SCRNASEQ_REAL_ONLY", "").split(",") if x.strip()}
    for fn in (test_concat_metadata, test_star_velocyto_layers,
               test_star_velocyto_scale, test_kallisto_determinism,
               test_filter_gtf, test_safe_ref_path):
        if only and fn.__name__ not in only:
            continue
        print("==> %s" % fn.__name__)
        fn()
    if errors:
        print("\n%d FAILURE(S):" % len(errors))
        for e in errors:
            print(" - %s" % e)
        sys.exit(1)
    print("PASS: real script semantic/numeric tests")


if __name__ == "__main__":
    main()
