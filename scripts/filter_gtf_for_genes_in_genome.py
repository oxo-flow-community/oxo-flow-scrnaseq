#!/usr/bin/env python
# Script originally written by Pranathi Vemuri (github.com/pranathivemuri)
#   modified by Harshil Patel (github.com/drpatelh)

import argparse
import logging
import os
import sys
import tempfile

# Create a logger
logging.basicConfig(format="%(name)s - %(asctime)s %(levelname)s: %(message)s")
logger = logging.getLogger(__file__)
logger.setLevel(logging.INFO)


def extract_fasta_seq_names(fasta_name):
    """Return FASTA sequence names; fail on empty/corrupt input."""
    if not os.path.isfile(fasta_name):
        raise FileNotFoundError("FASTA file not found: %s" % fasta_name)
    if os.path.getsize(fasta_name) == 0:
        raise ValueError("FASTA file is empty: %s" % fasta_name)
    names = []
    current_name = None
    current_has_seq = False
    with open(fasta_name, encoding="utf-8") as fh:
        for line_no, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_name is not None and not current_has_seq:
                    raise ValueError(
                        "FASTA sequence %r has no sequence data before line %d in %s"
                        % (current_name, line_no, fasta_name)
                    )
                fields = line[1:].strip().split()
                if not fields:
                    raise ValueError("empty FASTA header at line %d in %s" % (line_no, fasta_name))
                current_name = fields[0]
                current_has_seq = False
                names.append(current_name)
            else:
                if current_name is None:
                    raise ValueError(
                        "FASTA sequence data appears before the first '>' header at line %d in %s"
                        % (line_no, fasta_name)
                    )
                current_has_seq = True
    if not names:
        raise ValueError("FASTA file contains no sequences: %s" % fasta_name)
    if not current_has_seq:
        raise ValueError(
            "FASTA sequence %r has no sequence data in %s" % (current_name, fasta_name)
        )
    return names


def extract_genes_in_genome(fasta, gtf_in, gtf_out):
    if not os.path.isfile(gtf_in):
        raise FileNotFoundError("GTF file not found: %s" % gtf_in)
    if os.path.getsize(gtf_in) == 0:
        raise ValueError("GTF file is empty: %s" % gtf_in)

    seq_names_in_genome = set(extract_fasta_seq_names(fasta))
    logger.info(f"Extracted chromosome sequence names from : {fasta}")
    logger.info("All chromosome names: " + ", ".join(sorted(seq_names_in_genome)))
    seq_names_in_gtf = set()
    n_total_lines = 0
    n_feature_lines = 0
    n_lines_in_genome = 0

    out_dir = os.path.dirname(os.path.abspath(gtf_out)) or "."
    os.makedirs(out_dir, exist_ok=True)
    fd, tmp_out = tempfile.mkstemp(prefix=".filter_gtf_", suffix=".tmp", dir=out_dir)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            with open(gtf_in, encoding="utf-8") as g:
                for line_no, line in enumerate(g, 1):
                    if not line.strip():
                        continue
                    if line.startswith("#"):
                        continue
                    n_total_lines += 1
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) < 9:
                        raise ValueError(
                            "malformed GTF line %d in %s: expected 9 tab-separated fields, got %d"
                            % (line_no, gtf_in, len(fields))
                        )
                    n_feature_lines += 1
                    seq_name_gtf = fields[0]
                    seq_names_in_gtf.add(seq_name_gtf)
                    if seq_name_gtf in seq_names_in_genome:
                        n_lines_in_genome += 1
                        f.write(line)
        if n_feature_lines == 0:
            raise ValueError("GTF contains no feature lines: %s" % gtf_in)
        if n_lines_in_genome == 0:
            raise ValueError(
                "no GTF feature lines matched genome sequences in %s (GTF sequences: %s)"
                % (fasta, ", ".join(sorted(seq_names_in_gtf)))
            )
        os.replace(tmp_out, gtf_out)
        tmp_out = None
    finally:
        if tmp_out is not None and os.path.exists(tmp_out):
            os.unlink(tmp_out)

    logger.info(f"Extracted {n_lines_in_genome} / {n_total_lines} lines from {gtf_in} matching sequences in {fasta}")
    logger.info("All sequence IDs from GTF: " + ", ".join(sorted(seq_names_in_gtf)))
    logger.info(f"Wrote matching lines to {gtf_out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="""Filter GTF only for features in the genome""")
    parser.add_argument("--gtf", type=str, help="GTF file")
    parser.add_argument("--fasta", type=str, help="Genome fasta file")
    parser.add_argument(
        "-o",
        "--output",
        dest="output",
        default="genes_in_genome.gtf",
        type=str,
        help="GTF features on fasta genome sequences",
    )

    args = parser.parse_args()
    if not args.gtf or not args.fasta:
        parser.error("--gtf and --fasta are required")
    try:
        extract_genes_in_genome(args.fasta, args.gtf, args.output)
    except Exception as exc:
        logger.error("ERROR: %s", exc)
        sys.exit(1)
