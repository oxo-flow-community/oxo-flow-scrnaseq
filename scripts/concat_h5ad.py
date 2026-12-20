#!/usr/bin/env python

# Port of nf-core/scrnaseq 4.2.0 modules/local/concat_h5ad/templates/concat_h5ad.py
# Logic follows upstream (obs.sample label + samplesheet join on `sample`), with
# hardened sample-id derivation, deterministic metadata collapse and a fail-closed
# join/no-NaN check; the Nextflow "${...}" substitutions are replaced by CLI arguments.
# SPDX-License-Identifier: MIT (upstream) — see NOTICE.md

# Set numba cache dir to current working directory (which is a writable mount also in containers)
import os

os.environ["NUMBA_CACHE_DIR"] = "."

import argparse
import sys
from pathlib import Path

import anndata as ad
import pandas as pd
import scanpy as sc


def _clean_cell(value):
    """Samplesheet cells -> deterministic strings; missing values -> '' (not 'nan')."""
    if pd.isna(value):
        return ""
    return str(value)


def read_samplesheet(samplesheet):
    df = pd.read_csv(samplesheet, dtype=str, keep_default_na=False)
    if "sample" not in df.columns:
        raise ValueError("samplesheet is missing required 'sample' column: %s" % samplesheet)
    df["sample"] = df["sample"].astype(str)
    if (df["sample"].str.strip() == "").any():
        raise ValueError("samplesheet contains an empty sample identifier: %s" % samplesheet)

    # samplesheet may contain replicates; collapse each column's unique values
    # deterministically (sorted, no set iteration order).
    grouped = {}
    for sample, sub in df.groupby("sample", sort=True):
        row = {}
        for col in df.columns:
            if col == "sample":
                continue
            row[col] = ",".join(sorted({_clean_cell(v) for v in sub[col]}))
        grouped[sample] = row
    out = pd.DataFrame.from_dict(grouped, orient="index")
    out.index.name = "sample"
    return out


def sample_from_path(path, input_type=None):
    """Derive the sample id from <sample>_<input_type>_matrix.h5ad.

    The previous port stripped only '_matrix.h5ad', leaving keys like
    'S1_filtered' that never matched the samplesheet and produced NaN metadata.
    Strip exactly the input-type suffix when known (or a known input-type
    suffix for direct calls), and fail rather than silently emitting a wrong id.
    """
    name = Path(path).name
    if name.endswith("_matrix.h5ad"):
        stem = name[: -len("_matrix.h5ad")]
    else:
        stem = Path(path).stem
    if input_type:
        suffix = "_" + input_type
        if not stem.endswith(suffix):
            raise ValueError(
                "input filename %r does not end in '_%s_matrix.h5ad'" % (name, input_type)
            )
        stem = stem[: -len(suffix)]
    else:
        for suffix in ("_cellbender_filter", "_filtered", "_raw"):
            if stem.endswith(suffix):
                stem = stem[: -len(suffix)]
                break
    if not stem:
        raise ValueError("cannot derive a sample id from input filename %r" % name)
    return stem


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Concatenate per-sample h5ad files into a combined h5ad")
    parser.add_argument("--samplesheet", required=True, help="input samplesheet CSV")
    parser.add_argument("--output", required=True, help="output h5ad file")
    parser.add_argument("--inputs", nargs="+", default=None,
                        help="per-sample h5ad files of one input_type (upstream contract)")
    parser.add_argument("--input-type", choices=["filtered", "cellbender_filter", "raw"], default=None,
                        help="when --inputs is omitted, derive per-sample paths from the samplesheet "
                             "(results/cellranger/mtx_conversions/<sample>/<sample>_<input-type>_matrix.h5ad)")
    args = parser.parse_args()

    # Open samplesheet as dataframe
    df_samplesheet = read_samplesheet(args.samplesheet)

    if args.inputs:
        inputs = args.inputs
    elif args.input_type:
        inputs = [
            f"results/cellranger/mtx_conversions/{sample}/{sample}_{args.input_type}_matrix.h5ad"
            for sample in df_samplesheet.index
        ]
    else:
        parser.error("either --inputs or --input-type is required")

    dict_of_h5ad = {}
    seen = {}
    for path in inputs:
        if not Path(path).is_file():
            sys.exit("ERROR: concat_h5ad input file not found: %s" % path)
        sample_id = sample_from_path(path, args.input_type)
        if sample_id in dict_of_h5ad:
            sys.exit(
                "ERROR: duplicate sample id %r derived from %s and %s"
                % (sample_id, seen[sample_id], path)
            )
        seen[sample_id] = path
        dict_of_h5ad[sample_id] = sc.read_h5ad(path)

    if not dict_of_h5ad:
        sys.exit("ERROR: concat_h5ad received no input h5ad files")

    # concat h5ad files; label values are the clean sample ids
    adata = ad.concat(dict_of_h5ad, label="sample", merge="unique", index_unique="_")

    # merge with data.frame on sample information; fail closed on missing samples
    missing = sorted(set(adata.obs["sample"].astype(str)) - set(df_samplesheet.index.astype(str)))
    if missing:
        sys.exit(
            "ERROR: combined h5ad sample(s) missing from samplesheet %s: %s"
            % (args.samplesheet, ", ".join(missing))
        )
    adata.obs = adata.obs.join(df_samplesheet, on="sample", how="left")
    if adata.obs.isna().any().any():
        bad_cols = sorted(adata.obs.columns[adata.obs.isna().any()].tolist())
        sys.exit("ERROR: merged obs metadata contains NaN in column(s): %s" % ", ".join(bad_cols))
    adata.obs = adata.obs.astype(str)
    adata.write_h5ad(args.output)

    print("Wrote h5ad file to {}".format(args.output))
