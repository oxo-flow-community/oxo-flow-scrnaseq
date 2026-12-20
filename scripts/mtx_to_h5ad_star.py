#!/usr/bin/env python

# Port of nf-core/scrnaseq 4.2.0 modules/local/mtx_to_h5ad/templates/mtx_to_h5ad_star.py
# Logic follows upstream; Velocyto directories resolve to Solo.out/Velocyto/velocyto_{raw,filtered}
# with shape-checked layers aligned to Gene barcodes/features (missing cells zero-filled);
# the Nextflow "${...}" substitutions are replaced by CLI arguments.
# SPDX-License-Identifier: MIT (upstream) — see NOTICE.md

# Set numba cache dir to current working directory (which is a writable mount also in containers)
import os

os.environ["NUMBA_CACHE_DIR"] = "."

import argparse

import anndata
import pandas as pd
import scanpy as sc
from anndata import AnnData, concat
from scipy.sparse import csr_matrix


def _pick_existing(paths, what):
    for path in paths:
        if os.path.isfile(path):
            return path
    raise FileNotFoundError("Velocyto %s not found (tried: %s)" % (what, ", ".join(paths)))


def _velocyto_dir_for_input(input_dir):
    """Locate the Solo.out Velocyto directory matching a Gene/{raw,filtered} input.

    star_align publishes Solo.out/Velocyto/velocyto_raw and
    Solo.out/Velocyto/velocyto_filtered (STAR writes raw/filtered, renamed by the
    rule just like upstream). The old port looked for `velocyto_<full input path>`
    so the layers were never attached.
    """
    inp = os.path.abspath(input_dir)
    input_type = os.path.basename(os.path.normpath(inp))
    if input_type not in ("raw", "filtered"):
        raise ValueError(
            "STAR conversion input must end in Gene/<raw|filtered> (got %s)" % input_dir
        )

    solo_root = os.path.dirname(os.path.dirname(inp))
    vel_root = os.path.join(solo_root, "Velocyto")
    candidates = [
        os.path.join(vel_root, "velocyto_%s" % input_type),
        os.path.join(vel_root, input_type),
        os.path.join(os.getcwd(), "velocyto_%s" % input_type),
    ]
    if not os.path.isdir(vel_root):
        # Gene-only STARsolo runs produce no Velocyto directory; that is valid.
        for candidate in candidates[2:]:
            if os.path.isdir(candidate):
                return candidate
        return None
    for candidate in candidates:
        if os.path.isdir(candidate):
            return candidate
    raise FileNotFoundError(
        "STAR Velocyto/velocyto_%s directory missing under %s" % (input_type, solo_root)
    )


def _read_velocyto_matrix(velocyto_dir, matrix):
    mtx = _pick_existing(
        [os.path.join(velocyto_dir, "%s.mtx.gz" % matrix),
         os.path.join(velocyto_dir, "%s.mtx" % matrix)],
        "%s.mtx" % matrix,
    )
    barcodes_path = _pick_existing(
        [os.path.join(velocyto_dir, "barcodes.tsv.gz"),
         os.path.join(velocyto_dir, "barcodes.tsv")],
        "barcodes.tsv",
    )
    features_path = _pick_existing(
        [os.path.join(velocyto_dir, "features.tsv.gz"),
         os.path.join(velocyto_dir, "features.tsv")],
        "features.tsv",
    )
    barcodes = pd.read_csv(barcodes_path, header=None, sep="\t")[0].astype(str).values
    features = pd.read_csv(features_path, header=None, sep="\t")[0].astype(str).values
    raw = sc.read_mtx(mtx)
    if raw.shape != (len(features), len(barcodes)):
        raise ValueError(
            "Velocyto %s matrix shape %r does not match %d features x %d barcodes"
            % (matrix, raw.shape, len(features), len(barcodes))
        )
    state = raw.T.copy()
    state.obs_names = barcodes
    state.var_names = features
    return state


def _mtx_to_adata(
    input: str,
    sample: str,
):
    adata = sc.read_10x_mtx(input)
    adata.obs["sample"] = sample
    adata.layers["count"] = adata.X.copy()

    velocyto_dir = _velocyto_dir_for_input(input)
    if velocyto_dir is not None:
        adata_barcodes = set(adata.obs_names.astype(str))
        gene_ids = adata.var["gene_ids"].astype(str).values
        for matrix in ["ambiguous", "spliced", "unspliced"]:
            adata_state = _read_velocyto_matrix(velocyto_dir, matrix)

            # Match Gene barcodes; cells absent from Velocyto get zero rows.
            state_barcodes = set(adata_state.obs_names.astype(str))
            if state_barcodes and not (adata_barcodes & state_barcodes):
                raise ValueError(
                    "Velocyto %s barcodes do not overlap STAR Gene barcodes" % matrix
                )
            missing_obs = adata.obs_names[~adata.obs_names.isin(adata_state.obs_names)]
            if len(missing_obs):
                adata_missing = AnnData(
                    X=csr_matrix((len(missing_obs), adata_state.shape[1])),
                    obs=pd.DataFrame(index=missing_obs),
                    var=adata_state.var.copy(),
                )
                adata_state = concat([adata_state, adata_missing], join="outer")
            # Build the feature set once per matrix; rebuilding it per gene is
            # O(G^2) and stalls realistic 30k-60k-feature STAR references.
            state_genes = set(adata_state.var_names.astype(str))
            missing_genes = [g for g in gene_ids if g not in state_genes]
            if missing_genes:
                raise ValueError(
                    "Velocyto %s is missing %d STAR Gene feature(s), e.g. %s"
                    % (matrix, len(missing_genes), missing_genes[0])
                )
            adata_state = adata_state[adata.obs_names, gene_ids].copy()
            if adata_state.shape != adata.shape:
                raise ValueError(
                    "Velocyto %s layer shape %r does not match counts %r"
                    % (matrix, adata_state.shape, adata.shape)
                )
            adata.layers[matrix] = adata_state.X

    return adata


def input_to_adata(
    input_data: str,
    output: str,
    sample: str,
):
    print(f"Reading in {input_data}")

    # open main data
    adata = _mtx_to_adata(input_data, sample)

    # standard format
    # index are gene IDs and symbols are a column
    adata.var["gene_symbol"] = adata.var.index
    adata.var["gene_versions"] = adata.var["gene_ids"]
    adata.var.index = adata.var["gene_versions"].str.split(".").str[0].values
    adata.var_names_make_unique()  # in case user does not use ensembl references, names might not be unique

    # write results
    adata.write_h5ad(f"{output}")
    print(f"Wrote h5ad file to {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Convert a STARsolo counts directory (Gene/raw or Gene/filtered) to h5ad")
    parser.add_argument("--input", required=True, help="STARsolo Solo.out counts directory (raw or filtered)")
    parser.add_argument("--output", required=True, help="output h5ad file")
    parser.add_argument("--sample", required=True, help="sample id (meta.id)")
    args = parser.parse_args()

    # create the directory with the sample name
    os.makedirs(args.sample, exist_ok=True)

    # input path (Gene/raw or Gene/filtered); Velocyto is resolved from Solo.out
    input_to_adata(
        input_data=args.input,
        output=args.output,
        sample=args.sample,
    )
