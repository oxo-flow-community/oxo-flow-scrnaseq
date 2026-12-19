#!/usr/bin/env python3
"""Emit the cellranger multi [samples] block for one sample.

Upstream cellranger multi barcode table schema (nf-core
PARSE_CELLRANGERMULTI_SAMPLESHEET / cellranger multi --csv documentation):
  required columns: sample, multiplexed_sample_id, description
  optional column:  cmo_ids (required for CMO multiplexing)
For each sample upstream writes <sample>_cmo.csv with header
sample_id,cmo_ids,description and rows multiplexed_sample_id,cmo_ids,description,
then appends it under the config.csv [samples] section.

This helper performs the same selection and mapping with schema validation:
  * missing required columns fail closed;
  * --require-cmo fails when cmo_ids is absent or no row for the sample has a
    non-empty cmo_ids / multiplexed_sample_id;
  * without --require-cmo, rows with empty cmo_ids are skipped (a plain
    metadata table may list all samples without CMO ids).
On success it writes the header and matching rows (nothing when no row matches
without --require-cmo).
"""
import argparse
import csv
import sys

REQUIRED = ("sample", "multiplexed_sample_id", "description")


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--table", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--require-cmo", action="store_true")
    args = parser.parse_args(argv)

    try:
        handle = open(args.table, newline="", encoding="utf-8-sig")
    except OSError as exc:
        print(f"ERROR: cannot open barcode table {args.table}: {exc}", file=sys.stderr)
        return 1

    rows = []
    with handle:
        reader = csv.DictReader(handle)
        headers = reader.fieldnames or []
        missing = [col for col in REQUIRED if col not in headers]
        if missing:
            print(
                f"ERROR: barcode table {args.table} missing required column(s): "
                f"{', '.join(missing)} (expected sample,multiplexed_sample_id,"
                "description[,cmo_ids])",
                file=sys.stderr,
            )
            return 1
        if args.require_cmo and "cmo_ids" not in headers:
            print(
                f"ERROR: barcode table {args.table} has no cmo_ids column; "
                "CMO FASTQs require a table with sample,multiplexed_sample_id,"
                "description,cmo_ids",
                file=sys.stderr,
            )
            return 1
        for line_no, row in enumerate(reader, start=2):
            if (row.get("sample") or "").strip() != args.sample:
                continue
            cmo_ids = (row.get("cmo_ids") or "").strip()
            multiplexed = (row.get("multiplexed_sample_id") or "").strip()
            description = (row.get("description") or "").strip()
            if not cmo_ids:
                if args.require_cmo:
                    print(
                        f"ERROR: barcode table row {line_no} for sample "
                        f"{args.sample} has empty cmo_ids",
                        file=sys.stderr,
                    )
                    return 1
                continue
            if not multiplexed:
                print(
                    f"ERROR: barcode table row {line_no} for sample "
                    f"{args.sample} has empty multiplexed_sample_id",
                    file=sys.stderr,
                )
                return 1
            rows.append((multiplexed, cmo_ids, description))

    if args.require_cmo and not rows:
        print(
            f"ERROR: barcode table {args.table} has no CMO row for sample "
            f"{args.sample}",
            file=sys.stderr,
        )
        return 1

    if rows:
        writer = csv.writer(sys.stdout, lineterminator="\n")
        writer.writerow(["sample_id", "cmo_ids", "description"])
        writer.writerows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
