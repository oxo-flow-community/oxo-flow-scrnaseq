#!/usr/bin/env python3
"""Deterministic boundary stubs for executing oxo-flow-scrnaseq rule shells.

Not a replacement for science: each stub validates the inputs its rule hands
it, writes the exact outputs/formats the rule declares, and records a JSON
line to <sandbox>/.stub-calls.log so branch tests can assert arguments,
protocol/chemistry mappings, staging names, numeric flags and failure
propagation. Control markers in <sandbox>/control:
  fail-<tool>[_<sub>]   exit 1 (optional token must appear in argv)
  empty-<tool>[_<sub>]  exit 0 without writing outputs (fail-closed probe)
  empty-velocyto        STAR writes empty Velocyto dirs (non-empty check probe)
"""
import gzip
import json
import os
import re
import shutil
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LOG = os.path.join(ROOT, ".stub-calls.log")
CONTROL = os.path.join(ROOT, "control")


def record(tool, args, extra=""):
    line = json.dumps({"tool": tool, "args": list(args), "extra": extra,
                       "cwd": os.getcwd()}, sort_keys=True)
    with open(LOG, "a") as fh:
        fh.write(line + "\n")


def _marker(tool, sub):
    joined = " ".join(sys.argv[2:])
    names = [tool]
    if sub:
        names.append("%s_%s" % (tool, sub.replace(":", "_")))
    for key in names:
        path = os.path.join(CONTROL, "fail-" + key.replace(":", "_"))
        if os.path.exists(path):
            token = open(path).read().strip()
            if token and token != "1" and token not in joined:
                continue
            return True
    return False


def fail_if_injected(tool, subcommand="", args=None):
    if _marker(tool, subcommand):
        sys.stderr.write("stub %s: injected failure (%s)\n" % (tool, subcommand or tool))
        sys.exit(1)


def empty_if_injected(tool, subcommand=""):
    joined = " ".join(sys.argv[2:])
    names = [tool] + (["%s_%s" % (tool, subcommand.replace(":", "_"))] if subcommand else [])
    for key in names:
        path = os.path.join(CONTROL, "empty-" + key.replace(":", "_"))
        if os.path.exists(path):
            token = open(path).read().strip()
            if token and token != "1" and token not in joined:
                continue
            record(tool, sys.argv[2:], "empty-control")
            sys.exit(0)


def die(msg):
    sys.stderr.write("stub: %s\n" % msg)
    sys.exit(1)


def maybe_slow(tool, sub=""):
    """Sleep when <control>/slow-<tool>[_<sub>] exists (concurrency tests)."""
    names = [tool]
    if sub:
        names.insert(0, "%s_%s" % (tool, sub))
    for key in names:
        path = os.path.join(CONTROL, "slow-" + key)
        if os.path.exists(path):
            try:
                seconds = float(open(path).read().strip() or "0.5")
            except ValueError:
                seconds = 0.5
            time.sleep(max(0.0, min(seconds, 10.0)))
            return


def ensure_parent(path):
    parent = os.path.dirname(os.path.abspath(path))
    if parent:
        os.makedirs(parent, exist_ok=True)


def write(path, text, binary=False):
    ensure_parent(path)
    with open(path, "wb" if binary else "w") as fh:
        fh.write(text)


def read_bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def opt(args, *names, default=None):
    for i, a in enumerate(args):
        for n in names:
            if a == n:
                if i + 1 >= len(args) or args[i + 1].startswith("--"):
                    return default
                return args[i + 1]
            if a.startswith(n + "="):
                return a.split("=", 1)[1]
    return default


def opt_multi(args, flag, count):
    out = []
    for i, a in enumerate(args):
        if a == flag:
            out.extend(args[i + 1:i + 1 + count])
            return out
        if a.startswith(flag + "="):
            out.append(a.split("=", 1)[1])
    return out


def opt_until_flag(args, flag):
    for i, a in enumerate(args):
        if a == flag:
            out = []
            for tok in args[i + 1:]:
                if tok.startswith("--"):
                    break
                out.append(tok)
            return out
    return []


def has_flag(args, *names):
    for a in args:
        if a in names or any(a.startswith(n + "=") for n in names):
            return True
    return False


def positionals(args, flags_with_value=()):
    out = []
    i = 0
    while i < len(args):
        a = args[i]
        if any(a == f for f in flags_with_value):
            i += 2
            continue
        if any(a.startswith(f + "=") for f in flags_with_value):
            i += 1
            continue
        if a.startswith("-"):
            i += 1
            continue
        out.append(a)
        i += 1
    return out


def cmd_fastqc(args):
    threads = opt(args, "-t", "--threads", default="1")
    memory = opt(args, "-m", "--memory", default="")
    inputs = positionals(args, ("-t", "--threads", "-m", "--memory", "-o", "--outdir"))
    if not inputs:
        die("fastqc: no inputs")
    for inp in inputs:
        if not os.path.exists(inp):
            die("fastqc: input missing: %s" % inp)
        base = os.path.basename(inp)
        stem = base[:-9] if base.endswith(".fastq.gz") else base[:-6]
        origin = os.readlink(inp) if os.path.islink(inp) else inp
        text = "STUB_FASTQC %s origin=%s size=%d\n" % (base, origin, os.path.getsize(inp))
        write("%s_fastqc.html" % stem, text)
        write("%s_fastqc.zip" % stem, text)
    record("fastqc", args, "threads=%s memory=%s inputs=%s" % (
        threads, memory, ",".join(os.path.basename(x) for x in inputs)))


def cmd_simpleaf(args):
    if not args:
        die("simpleaf: missing subcommand")
    sub = args[0]
    rest = args[1:]
    if sub == "set-paths":
        write(".simpleaf_paths", "stub\n")
        record("simpleaf", args, "sub=set-paths")
        return
    if sub == "index":
        outdir = opt(rest, "-o", "--output", default="simpleaf_index")
        fasta = opt(rest, "--fasta")
        gtf = opt(rest, "--gtf")
        refseq = opt(rest, "--ref-seq")
        threads = opt(rest, "--threads", default="1")
        if refseq:
            if not os.path.exists(refseq):
                die("simpleaf index: ref-seq missing: %s" % refseq)
            mode = "transcript"
        else:
            if not fasta or not os.path.exists(fasta):
                die("simpleaf index: fasta missing: %s" % fasta)
            if not gtf or not os.path.exists(gtf):
                die("simpleaf index: gtf missing: %s" % gtf)
            mode = "genome"
        os.makedirs(os.path.join(outdir, "index"), exist_ok=True)
        os.makedirs(os.path.join(outdir, "ref"), exist_ok=True)
        write(os.path.join(outdir, "index", "piscem_idx.ectab"), "STUB_INDEX\n")
        write(os.path.join(outdir, "index", "piscem_idx.sshash"), "STUB_INDEX\n")
        write(os.path.join(outdir, "index", "piscem_idx_cfish.json"), "{}\n")
        write(os.path.join(outdir, "ref", "t2g_3col.tsv"),
              "gene1.1\tgene1\tgene1\ngene2.1\tgene2\tgene2\ngene3.1\tgene3\tgene3\n")
        write(os.path.join(outdir, "ref", "roers_ref.fa"), ">gene1\nACGT\n")
        record("simpleaf", args, "sub=index mode=%s out=%s threads=%s" % (mode, outdir, threads))
        return
    if sub == "quant":
        chem = opt(rest, "--chemistry")
        idx = opt(rest, "--index")
        r1 = opt(rest, "--reads1")
        r2 = opt(rest, "--reads2")
        out = opt(rest, "--output", default="simpleaf_quant")
        threads = opt(rest, "--threads", default="1")
        resolution = opt(rest, "--resolution", default="cr-like")
        t2g = opt(rest, "--t2g-map")
        pl = opt(rest, "--unfiltered-pl")
        if not chem:
            die("simpleaf quant: missing --chemistry")
        if not idx or not os.path.isdir(idx):
            die("simpleaf quant: index dir missing: %s" % idx)
        for r in (r1, r2):
            if not r or not os.path.exists(r):
                die("simpleaf quant: read missing: %s" % r)
        if t2g and not os.path.exists(t2g):
            die("simpleaf quant: t2g missing: %s" % t2g)
        if pl and not os.path.exists(pl):
            die("simpleaf quant: whitelist missing: %s" % pl)
        if not has_flag(rest, "--anndata-out"):
            die("simpleaf quant: --anndata-out not passed (upstream passes it)")
        maybe_slow("simpleaf", "quant")
        os.makedirs(os.path.join(out, "af_quant", "alevin"), exist_ok=True)
        text = ("STUB_QUANTS chemistry=%s index=%s r1=%s r2=%s resolution=%s pl=%s\n"
                % (chem, idx, os.path.basename(r1), os.path.basename(r2), resolution, pl or ""))
        write(os.path.join(out, "af_quant", "alevin", "quants.h5ad"), text)
        write(os.path.join(out, "af_quant", "permit_freq.bin"), "STUB\n")
        write(os.path.join(out, "af_quant", "map.collated.rad"), "STUB\n")
        record("simpleaf", args, "sub=quant chemistry=%s index=%s resolution=%s pl=%s t2g=%s threads=%s" % (
            chem, idx, resolution, pl or "", t2g or "", threads))
        return
    die("simpleaf: unsupported subcommand %r" % sub)


def cmd_qcatch(args):
    inp = opt(args, "--input")
    out = opt(args, "--output", default="qcatch")
    chem = opt(args, "--chemistry", default="")
    npart = opt(args, "--n_partitions", default="")
    if not inp or not os.path.isdir(inp):
        die("qcatch: input dir missing: %s" % inp)
    if not os.path.exists(os.path.join(inp, "alevin", "quants.h5ad")):
        die("qcatch: input missing alevin/quants.h5ad")
    if not has_flag(args, "--save_filtered_h5ad") or not has_flag(args, "--export_summary_table"):
        die("qcatch: expected --save_filtered_h5ad --export_summary_table")
    maybe_slow("qcatch")
    write(os.path.join(out, "QCatch_report.html"),
          "<html>STUB_QCATCH chem=%s input=%s</html>\n" % (chem, inp))
    write(os.path.join(out, "filtered_quants.h5ad"),
          "STUB_QH5AD chem=%s input=%s\n" % (chem, inp))
    write(os.path.join(out, "summary_table.csv"), "metric,value\ncells,800\n")
    record("qcatch", args, "chemistry=%s n_partitions=%s doublets=%s" % (
        chem, npart, "1" if has_flag(args, "--remove_doublets") else "0"))


def cmd_kb(args):
    if not args:
        die("kb: missing subcommand")
    sub = args[0]
    rest = args[1:]
    if sub == "ref":
        idx = opt(rest, "-i")
        t2g = opt(rest, "-g")
        f1 = opt(rest, "-f1")
        f2 = opt(rest, "-f2")
        c1 = opt(rest, "-c1")
        c2 = opt(rest, "-c2")
        wf = opt(rest, "--workflow", default="standard")
        pos = positionals(rest, ("-i", "-g", "-f1", "-f2", "-c1", "-c2", "--workflow", "--threads"))
        if len(pos) < 2 or not os.path.exists(pos[-2]) or not os.path.exists(pos[-1]):
            die("kb ref: fasta/gtf missing: %r" % pos)
        if not idx or not t2g or not f1:
            die("kb ref: missing -i/-g/-f1")
        write(idx, "STUB_KALLISTO_INDEX wf=%s\n" % wf)
        write(t2g, "gene1.1\tgene1\tgene1\ngene2.1\tgene2\tgene2\n")
        write(f1, ">gene1.1\nACGT\n")
        for name in (f2, c1, c2):
            if name:
                write(name, "STUB_T2C wf=%s\n" % wf)
        record("kb", args, "sub=ref workflow=%s files=%s" % (
            wf, ",".join(os.path.basename(x) for x in (idx, t2g, f1, f2, c1, c2) if x)))
        return
    if sub == "count":
        idx = opt(rest, "-i")
        t2g = opt(rest, "-g")
        tech = opt(rest, "-x")
        outdir = opt(rest, "-o")
        wf = opt(rest, "--workflow", default="standard")
        mem = opt(rest, "-m", default="")
        c1 = opt(rest, "-c1")
        c2 = opt(rest, "-c2")
        threads = opt(rest, "-t", default="1")
        reads = positionals(rest, ("-t", "-i", "-g", "-c1", "-c2", "-x", "--workflow", "-o", "-m"))
        reads = [r for r in reads if r.endswith((".fastq.gz", ".fq.gz"))]
        if not idx or not os.path.exists(idx):
            die("kb count: index missing: %s" % idx)
        if not t2g or not os.path.exists(t2g):
            die("kb count: t2g missing: %s" % t2g)
        if not tech or not outdir or len(reads) != 2:
            die("kb count: bad tech/out/reads: %r" % args)
        for r in reads:
            if not os.path.exists(r):
                die("kb count: read missing: %s" % r)
        # Emit the EXACT real kb-python 0.28.2 output names per workflow:
        # standard -> cells_x_genes.*, lamanno -> spliced.* + unspliced.*,
        # nac -> cells_x_genes.{mature,nascent,ambiguous}.mtx (+ shared
        # barcodes/genes). Never fabricate cells_x_genes.mtx for lamanno/nac,
        # and never emit extra decoy .mtx files that would mask a wrong glob.
        for kind in ("counts_unfiltered", "counts_filtered"):
            d = os.path.join(outdir, kind)
            os.makedirs(d, exist_ok=True)
            if wf == "lamanno":
                for pre in ("spliced", "unspliced"):
                    write(os.path.join(d, pre + ".mtx"), "%%MatrixMarket\n3 2 1\n")
                    write(os.path.join(d, pre + ".barcodes.txt"), "AAACCTGAGAAACCAT\n")
                    write(os.path.join(d, pre + ".genes.txt"), "gene1\n")
            elif wf == "nac":
                for part in ("mature", "nascent", "ambiguous"):
                    write(os.path.join(d, "cells_x_genes.%s.mtx" % part), "%%MatrixMarket\n3 2 1\n")
                write(os.path.join(d, "cells_x_genes.barcodes.txt"), "AAACCTGAGAAACCAT\n")
                write(os.path.join(d, "cells_x_genes.genes.txt"), "gene1\n")
            elif wf == "standard":
                write(os.path.join(d, "cells_x_genes.mtx"), "%%MatrixMarket\n3 2 1\n")
                write(os.path.join(d, "cells_x_genes.barcodes.txt"), "AAACCTGAGAAACCAT\n")
                write(os.path.join(d, "cells_x_genes.genes.txt"), "gene1\n")
            else:
                die("kb count: unsupported workflow %r (stub emits standard/lamanno/nac)" % wf)
        write(os.path.join(outdir, "run_info.json"),
              json.dumps({"workflow": wf, "x": tech, "c1": c1 or "", "c2": c2 or ""}))
        record("kb", args, "sub=count workflow=%s tech=%s mem=%s c1=%s c2=%s threads=%s reads=%s" % (
            wf, tech, mem, c1 or "", c2 or "", threads,
            ",".join(os.path.basename(x) for x in reads)))
        return
    die("kb: unsupported subcommand %r" % sub)


def cmd_STAR(args):
    mode = opt(args, "--runMode", default="alignReads")
    if mode == "genomeGenerate":
        gdir = opt(args, "--genomeDir")
        fasta = opt(args, "--genomeFastaFiles")
        gtf = opt(args, "--sjdbGTFfile")
        nbases = opt(args, "--genomeSAindexNbases", default="")
        threads = opt(args, "--runThreadN", default="1")
        if not gdir or not fasta or not os.path.exists(fasta):
            die("STAR genomeGenerate: bad args %r" % args)
        if gtf and not os.path.exists(gtf):
            die("STAR genomeGenerate: gtf missing: %s" % gtf)
        os.makedirs(gdir, exist_ok=True)
        write(os.path.join(gdir, "Genome"), "STUB_STAR_GENOME\n")
        write(os.path.join(gdir, "SA"), "STUB_STAR_SA\n")
        write(os.path.join(gdir, "SAindex"), "STUB_STAR_SAINDEX\n")
        write(os.path.join(gdir, "genomeParameters.txt"),
              "versionGenome\t2.7.11b\ngenomeFastaFiles\t%s\n" % fasta)
        record("STAR", args, "sub=genomeGenerate sa_nbases=%s threads=%s gtf=%s" % (
            nbases, threads, gtf or ""))
        return
    gdir = opt(args, "--genomeDir")
    prefix = opt(args, "--outFileNamePrefix", default="")
    reads = opt_multi(args, "--readFilesIn", 2)
    solo_type = opt(args, "--soloType", default="")
    solo_feat_tokens = opt_until_flag(args, "--soloFeatures")
    if not solo_feat_tokens:
        die("STAR: --soloFeatures missing")
    valid_feats = {"Gene", "GeneFull", "Velocyto", "SJ",
                   "GeneFull_ExonOverIntron", "GeneFull_Ex50pAS"}
    for tok in solo_feat_tokens:
        if tok not in valid_feats:
            die("STAR: invalid --soloFeatures token %r (expected separate valid tokens, got %r)" %
                (tok, solo_feat_tokens))
    if "Velocyto" in solo_feat_tokens and "Gene" not in solo_feat_tokens:
        die("STAR: Velocyto quantification requires Gene features (--soloFeatures %s)" %
            " ".join(solo_feat_tokens))
    solo_feat = " ".join(solo_feat_tokens)
    whitelist = opt(args, "--soloCBwhitelist", default="")
    umilen = opt(args, "--soloUMIlen", default="")
    cellfilter = " ".join(opt_until_flag(args, "--soloCellFilter"))
    gtf = opt(args, "--sjdbGTFfile", default="")
    rg_tokens = opt_until_flag(args, "--outSAMattrRGline")
    rg = " ".join(rg_tokens)
    threads = opt(args, "--runThreadN", default="1")
    if not gdir or not os.path.isdir(gdir) or not os.path.exists(os.path.join(gdir, "Genome")):
        die("STAR: incomplete/missing genomeDir: %s" % gdir)
    if len(reads) != 2:
        die("STAR: expected two --readFilesIn paths, got %r" % reads)
    for r in reads:
        if not os.path.exists(r):
            die("STAR: read missing: %s" % r)
    if whitelist and whitelist != "None" and not os.path.exists(whitelist):
        die("STAR: whitelist missing: %s" % whitelist)
    if gtf and not os.path.exists(gtf):
        die("STAR: gtf missing: %s" % gtf)
    if not rg_tokens:
        die("STAR: --outSAMattrRGline missing")
    rg_by_tag = {}
    for tok in rg_tokens:
        if "'" in tok or '"' in tok:
            die("STAR: --outSAMattrRGline token contains a literal quote: %r" % tok)
        m = re.match(r"^([A-Z][A-Z0-9]):(.+)$", tok)
        if not m:
            die("STAR: --outSAMattrRGline malformed token: %r" % tok)
        if m.group(1) in rg_by_tag:
            die("STAR: --outSAMattrRGline duplicate tag %s" % m.group(1))
        rg_by_tag[m.group(1)] = m.group(2)
    if not rg_by_tag.get("ID") or not rg_by_tag.get("SM"):
        die("STAR: --outSAMattrRGline requires non-empty ID and SM tags: %r" % rg_tokens)
    if not prefix:
        die("STAR: --outFileNamePrefix missing")
    # Emit outputs only for the requested STARsolo feature(s), mirroring STAR's
    # Solo.out/<Feature>/{raw,filtered} layout. Velocyto gets its own directory
    # with the real file set; no fabricated Gene directory for other features.
    empty_velocyto = os.path.exists(os.path.join(CONTROL, "empty-velocyto"))
    for feat in solo_feat_tokens:
        if feat == "Velocyto":
            for sub in ("raw", "filtered"):
                d = prefix + "Solo.out/Velocyto/" + sub
                os.makedirs(d, exist_ok=True)
                if empty_velocyto:
                    continue
                write(os.path.join(d, "barcodes.tsv"), "AAACCTGAGAAACCAT\n")
                write(os.path.join(d, "features.tsv"), "gene1\tgene1\n")
                for name in ("ambiguous", "spliced", "unspliced"):
                    write(os.path.join(d, name + ".mtx"),
                          "%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 1\n")
        else:
            for sub in ("raw", "filtered"):
                d = prefix + "Solo.out/" + feat + "/" + sub
                os.makedirs(d, exist_ok=True)
                write(os.path.join(d, "matrix.mtx"), "%%MatrixMarket\n3 2 1\n")
                write(os.path.join(d, "barcodes.tsv"), "AAACCTGAGAAACCAT\n")
                write(os.path.join(d, "features.tsv"), "gene1\tgene1\tGene Expression\n")
    for suffix in ("Log.final.out", "Log.out", "Log.progress.out"):
        write(prefix + suffix, "STUB_STAR_LOG %s\n" % suffix)
    write(prefix + "Aligned.sortedByCoord.out.bam", "STUB_STAR_BAM\n")
    record("STAR", args, "sub=align genomeDir=%s reads=%s prefix=%s soloType=%s soloFeatures=%s UMIlen=%s whitelist=%s cellFilter=%s gtf=%s rg=%s threads=%s" % (
        gdir, ",".join(reads), prefix, solo_type, solo_feat, umilen, whitelist, cellfilter, gtf, rg, threads))


def cmd_samtools(args):
    if not args or args[0] != "faidx":
        die("samtools: unsupported %r" % args)
    path = args[-1]
    if not os.path.exists(path):
        die("samtools faidx: fasta missing: %s" % path)
    seqs = []
    name = None
    seq = []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                seqs.append((name, len("".join(seq))))
            name = line[1:].strip().split()[0]
            seq = []
        else:
            seq.append(line.strip())
    if name is not None:
        seqs.append((name, len("".join(seq))))
    lines = []
    offset = 0
    for nm, length in seqs:
        lines.append("%s\t%d\t%d\t%d\t%d" % (nm, length, offset, 60, 61))
        offset += length
    write(path + ".fai", "\n".join(lines) + "\n")
    record("samtools", args, "sub=faidx seqs=%d" % len(seqs))


def cmd_cellbender(args):
    if not args or args[0] != "remove-background":
        die("cellbender: unsupported %r" % args)
    rest = args[1:]
    inp = opt(rest, "--input")
    out = opt(rest, "--output")
    threads = opt(rest, "--cpu-threads", default="1")
    if not inp or not os.path.exists(inp):
        die("cellbender: input missing: %s" % inp)
    if not out:
        die("cellbender: --output missing")
    base = out[:-3] if out.endswith(".h5") else out
    write(out, "STUB_CELLBENDER_FINAL\n")
    write(base + "_filtered.h5", "STUB_CELLBENDER_FILTERED input=%s\n" % os.path.basename(inp))
    write(base + "_posterior.h5", "STUB_CELLBENDER_POSTERIOR\n")
    write(base + "_cell_barcodes.csv", "AAACCTGAGAAACCAT\nAAACCTGAGAAACCGC\n")
    write(base + "_metrics.csv", "metric,value\ncell_probability,0.9\n")
    write(base + ".pdf", "%PDF-STUB\n")
    write(base + ".log", "STUB_CELLBENDER_LOG threads=%s\n" % threads)
    write("ckpt.tar.gz", b"STUB_CKPT\n", binary=True)
    record("cellbender", args, "threads=%s input=%s output=%s" % (
        threads, os.path.basename(inp), out))


def cmd_cellranger(args):
    if not args:
        die("cellranger: missing subcommand")
    sub = args[0]
    rest = args[1:]
    if sub == "mkgtf":
        inp, out = rest[0], rest[1]
        if not os.path.exists(inp):
            die("cellranger mkgtf: input missing: %s" % inp)
        txt = open(inp).read()
        attrs = " ".join(a for a in rest[2:] if a.startswith("--attribute="))
        write(out, txt + "# STUB_CELLRANGER_MKGTF attrs=%s\n" % attrs)
        record("cellranger", args, "sub=mkgtf in=%s out=%s attrs=%s" % (inp, out, attrs))
        return
    if sub in ("mkref", "mkvdjref"):
        genome = opt(rest, "--genome")
        fasta = opt(rest, "--fasta")
        genes = opt(rest, "--genes")
        if not genome:
            die("cellranger %s: --genome missing" % sub)
        if "/" in genome or genome in (".", ".."):
            die("cellranger %s: --genome must be a plain folder name, got %r" % (sub, genome))
        if sub == "mkref":
            if not fasta or not os.path.exists(fasta) or not genes or not os.path.exists(genes):
                die("cellranger mkref: fasta/genes missing")
            write(os.path.join(genome, "fasta", "genome.fa"), "STUB_REF_FASTA\n")
            write(os.path.join(genome, "genes", "genes.gtf"), "STUB_REF_GTF\n")
        write(os.path.join(genome, "reference.json"), '{"stub": "%s"}\n' % sub)
        record("cellranger", args, "sub=%s genome=%s" % (sub, genome))
        return
    if sub == "count":
        ident = opt(rest, "--id")
        sample = opt(rest, "--sample")
        fastqs = opt(rest, "--fastqs")
        tx = opt(rest, "--transcriptome")
        chem = opt(rest, "--chemistry", default="")
        bam = opt(rest, "--create-bam", default="")
        expect = opt(rest, "--expect-cells", default="")
        cores = opt(rest, "--localcores", default="")
        lmem = opt(rest, "--localmem", default="")
        if not ident or not sample or not fastqs or not tx:
            die("cellranger count: missing args %r" % args)
        if not os.path.isdir(tx):
            die("cellranger count: transcriptome missing: %s" % tx)
        r1 = os.path.join(fastqs, "%s_S1_L001_R1_001.fastq.gz" % sample)
        r2 = os.path.join(fastqs, "%s_S1_L001_R2_001.fastq.gz" % sample)
        for r in (r1, r2):
            if not os.path.exists(r):
                die("cellranger count: staged fastq missing: %s" % r)
        outs = os.path.join(ident, "outs")
        write(os.path.join(outs, "filtered_feature_bc_matrix.h5"),
              "STUB_CR_FILTERED chem=%s\n" % chem)
        write(os.path.join(outs, "raw_feature_bc_matrix.h5"), "STUB_CR_RAW\n")
        write(os.path.join(outs, "web_summary.html"),
              "<html>STUB_CR web chem=%s bam=%s</html>\n" % (chem, bam))
        record("cellranger", args, "sub=count id=%s chem=%s bam=%s expect=%s cores=%s lmem=%s" % (
            ident, chem, bam, expect, cores, lmem))
        return
    if sub == "multi":
        ident = opt(rest, "--id")
        csv = opt(rest, "--csv")
        cores = opt(rest, "--localcores", default="")
        lmem = opt(rest, "--localmem", default="")
        if not ident or not csv or not os.path.exists(csv):
            die("cellranger multi: missing id/csv")
        maybe_slow("cellranger", "multi")
        text = open(csv).read()
        if any(not ln.strip() for ln in text.splitlines()):
            die("cellranger multi: config contains blank lines (upstream strips them)")
        lines = [ln.strip() for ln in text.splitlines()]
        # validate references referenced in the config exist
        for line in lines:
            if line.startswith("reference,"):
                ref = line.split(",", 1)[1]
                if not os.path.exists(ref):
                    die("cellranger multi: reference missing: %s" % ref)
        if "[gene-expression]" not in lines or "[libraries]" not in lines:
            die("cellranger multi: config missing [gene-expression]/[libraries]")
        if "Antigen Capture" in text and "[antigen-specificity]" not in lines:
            die("cellranger multi: BEAM Antigen Capture row requires [antigen-specificity] (not implemented upstream)")
        lib_i = lines.index("[libraries]")
        lib_rows = []
        for ln in lines[lib_i + 1:]:
            if not ln or ln.startswith("["):
                break
            lib_rows.append(ln)
        if not lib_rows or lib_rows[0] != "fastq_id,fastqs,lanes,feature_types":
            die("cellranger multi: bad [libraries] header: %r" % (lib_rows[:1],))
        rows = [r.split(",") for r in lib_rows[1:]]
        for row in rows:
            if len(row) != 4:
                die("cellranger multi: bad library row: %r" % (row,))
        if not any(row[0] == ident and row[3] == "Gene Expression" for row in rows):
            die("cellranger multi: config has no Gene Expression library row for id %s" % ident)
        for row in rows:
            fastq_id, fastq_dir = row[0], row[1]
            for mate in ("R1", "R2"):
                fq = os.path.join(fastq_dir, "%s_S1_L001_%s_001.fastq.gz" % (fastq_id, mate))
                if not os.path.exists(fq):
                    die("cellranger multi: staged FASTQ missing: %s" % fq)
        if "[samples]" in lines:
            if not any(row[3] == "Multiplexing Capture" for row in rows):
                die("cellranger multi: [samples] present without a Multiplexing Capture library row")
            s_i = lines.index("[samples]")
            if s_i + 2 >= len(lines) or lines[s_i + 1] != "sample_id,cmo_ids,description":
                die("cellranger multi: bad [samples] header: %r" % lines[s_i + 1:s_i + 2])
            for ln in lines[s_i + 2:]:
                if not ln or ln.startswith("["):
                    break
                cols = ln.split(",")
                if len(cols) != 3 or not cols[0] or not cols[1]:
                    die("cellranger multi: bad [samples] row: %r" % ln)
        outs = os.path.join(ident, "outs")
        write(os.path.join(outs, "web_summary.html"), "<html>STUB_CR_MULTI id=%s</html>\n" % ident)
        per = os.path.join(outs, "per_sample_outs", ident, "count")
        write(os.path.join(per, "sample_filtered_feature_bc_matrix.h5"), "STUB_CR_MULTI_FILTERED\n")
        write(os.path.join(per, "sample_raw_feature_bc_matrix.h5"), "STUB_CR_MULTI_RAW\n")
        write(os.path.join(ident, "config_used.csv"), text)
        record("cellranger", args, "sub=multi id=%s cores=%s lmem=%s config=%s" % (
            ident, cores, lmem, text.replace("\n", "\\n")))
        return
    die("cellranger: unsupported subcommand %r" % sub)


def cmd_cellranger_arc(args):
    if not args:
        die("cellranger-arc: missing subcommand")
    sub = args[0]
    rest = args[1:]
    if sub == "mkgtf":
        inp, out = rest[0], rest[1]
        if not os.path.exists(inp):
            die("cellranger-arc mkgtf: input missing")
        write(out, open(inp).read() + "# STUB_CELLRANGERARC_MKGTF\n")
        record("cellranger-arc", args, "sub=mkgtf in=%s out=%s" % (inp, out))
        return
    if sub == "mkref":
        cfg = opt(rest, "--config")
        if not cfg or not os.path.exists(cfg):
            die("cellranger-arc mkref: config missing")
        text = open(cfg).read()
        m = re.search(r'genome:\s*\["([^"]+)"\]', text)
        if not m:
            die("cellranger-arc mkref: config missing genome entry")
        genome = m.group(1)
        if "/" in genome or genome in (".", ".."):
            die("cellranger-arc mkref: genome must be a plain folder name, got %r" % genome)
        write(os.path.join(genome, "reference.json"), '{"stub":"arc"}\n')
        write(os.path.join(m.group(1), "fasta", "genome.fa"), "STUB_ARC_FASTA\n")
        record("cellranger-arc", args, "sub=mkref config=%s genome=%s" % (cfg, m.group(1)))
        return
    if sub == "count":
        ident = opt(rest, "--id")
        libs = opt(rest, "--libraries")
        ref = opt(rest, "--reference")
        cores = opt(rest, "--localcores", default="")
        lmem = opt(rest, "--localmem", default="")
        if not ident or not libs or not os.path.exists(libs):
            die("cellranger-arc count: missing id/libraries")
        if not ref or not os.path.isdir(ref):
            die("cellranger-arc count: reference missing: %s" % ref)
        rows = open(libs).read().strip().splitlines()
        if len(rows) != 3:
            die("cellranger-arc count: expected header + 2 library rows, got %d" % len(rows))
        for row in rows[1:]:
            fastq_dir, sample, ltype = row.split(",")
            if not os.path.isdir(fastq_dir):
                die("cellranger-arc count: fastqs missing: %s" % fastq_dir)
            read = "R1" if ltype == "Gene Expression" else "R3"
            path = os.path.join(fastq_dir, "%s_S1_L001_%s_001.fastq.gz" % (sample, read))
            if not os.path.exists(path):
                die("cellranger-arc count: staged fastq missing: %s" % path)
        outs = os.path.join(ident, "outs")
        write(os.path.join(outs, "filtered_feature_bc_matrix.h5"), "STUB_ARC_FILTERED\n")
        write(os.path.join(outs, "raw_feature_bc_matrix.h5"), "STUB_ARC_RAW\n")
        write(os.path.join(outs, "web_summary.html"), "<html>STUB_ARC</html>\n")
        write(os.path.join(ident, "lib_used.csv"), open(libs).read())
        record("cellranger-arc", args, "sub=count id=%s cores=%s lmem=%s libs=%s" % (
            ident, cores, lmem, open(libs).read().replace("\n", "\\n")))
        return
    die("cellranger-arc: unsupported subcommand %r" % sub)


def cmd_Rscript(args):
    inp = opt(args, "--input")
    out_seurat = opt(args, "--output-seurat")
    out_sce = opt(args, "--output-sce")
    if not inp or not os.path.exists(inp):
        die("Rscript: input missing: %s" % inp)
    if not out_seurat or not out_sce:
        die("Rscript: missing output args")
    write(out_seurat, "STUB_RDS seurat input=%s\n" % os.path.basename(inp))
    write(out_sce, "STUB_RDS sce input=%s\n" % os.path.basename(inp))
    record("Rscript", args, "script=anndatar_convert.R input=%s seurat=%s sce=%s" % (
        os.path.basename(inp), os.path.basename(out_seurat), os.path.basename(out_sce)))


def _real_python(args):
    os.execv(sys.executable, [sys.executable] + list(args))


def cmd_python3(args):
    if not args or args[0] == "-":
        _real_python(args)
    script = os.path.basename(args[0])
    rest = args[1:]
    if script == "filter_gtf_for_genes_in_genome.py":
        _real_python(args)
    if script in ("mtx_to_h5ad_cellranger.py", "mtx_to_h5ad_simpleaf.py",
                  "mtx_to_h5ad_star.py", "mtx_to_h5ad_kallisto.py"):
        inp = opt(rest, "--input")
        out = opt(rest, "--output")
        sample = opt(rest, "--sample", default="")
        t2g = opt(rest, "--t2g", default="")
        wf = opt(rest, "--workflow", default="")
        if not inp or not os.path.exists(inp):
            die("%s: input missing: %s" % (script, inp))
        if not out:
            die("%s: --output missing" % script)
        if script == "mtx_to_h5ad_simpleaf.py":
            q = os.path.join(inp, "alevin", "quants.h5ad")
            if not os.path.exists(q):
                die("mtx_to_h5ad_simpleaf: missing %s" % q)
        if script == "mtx_to_h5ad_star.py":
            for f in ("matrix.mtx", "barcodes.tsv", "features.tsv"):
                if not (os.path.exists(os.path.join(inp, f))
                        or os.path.exists(os.path.join(inp, f + ".gz"))):
                    die("mtx_to_h5ad_star: missing %s in %s" % (f, inp))
        if script == "mtx_to_h5ad_kallisto.py":
            if not t2g or not os.path.exists(t2g):
                die("mtx_to_h5ad_kallisto: t2g missing: %s" % t2g)
            if wf not in ("standard", "lamanno", "nac"):
                die("mtx_to_h5ad_kallisto: bad workflow %r" % wf)
        write(out, "STUB_H5AD script=%s sample=%s input=%s t2g=%s workflow=%s\n" % (
            script, sample, inp, t2g, wf))
        record("python3", args, "script=%s sample=%s input=%s t2g=%s workflow=%s" % (
            script, sample, inp, t2g, wf))
        return
    if script == "barcodes.py":
        h5 = opt(rest, "--h5ad")
        bc = opt(rest, "--barcodes")
        out = opt(rest, "--output")
        if not h5 or not os.path.exists(h5) or not bc or not os.path.exists(bc):
            die("barcodes.py: missing input")
        barcodes = [x.strip() for x in open(bc) if x.strip()]
        write(out, "STUB_H5AD barcodes=%s source=%s\n" % (
            ",".join(barcodes), os.path.basename(h5)))
        record("python3", args, "script=barcodes.py barcodes=%s" % len(barcodes))
        return
    if script == "concat_h5ad.py":
        out = opt(rest, "--output")
        ss = opt(rest, "--samplesheet")
        itype = opt(rest, "--input-type", default="")
        if out is None or not ss or not os.path.exists(ss):
            die("concat_h5ad.py: missing output/samplesheet")
        # collect values after --inputs up to next --flag
        inputs = []
        for i, a in enumerate(rest):
            if a == "--inputs":
                j = i + 1
                while j < len(rest) and not rest[j].startswith("--"):
                    inputs.append(rest[j])
                    j += 1
                break
        if not inputs:
            die("concat_h5ad.py: no --inputs values")
        for f in inputs:
            if not os.path.exists(f):
                die("concat_h5ad.py: input missing: %s" % f)
        write(out, "STUB_H5AD concat input_type=%s inputs=%s\n" % (
            itype, ",".join(os.path.basename(x) for x in inputs)))
        record("python3", args, "script=concat_h5ad.py input_type=%s inputs=%s" % (
            itype, ",".join(os.path.basename(x) for x in inputs)))
        return
    _real_python(args)


def cmd_multiqc(args):
    cfg = opt(args, "--config")
    title = opt(args, "--title", default="")
    if not cfg or not os.path.exists(cfg):
        die("multiqc: config missing: %s" % cfg)
    staged = []
    for root, _dirs, files in os.walk("."):
        for f in files:
            if root.startswith("./stage/"):
                staged.append(os.path.relpath(os.path.join(root, f), "."))
    meta = [f for f in ("nf_core_scrnaseq_software_mqc_versions.yml",
                        "workflow_summary_mqc.yaml", "methods_description_mqc.yaml")
            if os.path.exists(f)]
    if len(meta) != 3:
        die("multiqc: metadata YAMLs missing (found %r)" % meta)
    write("multiqc_report.html", "<html>STUB_MULTIQC staged=%d title=%s</html>\n" % (len(staged), title))
    write("multiqc_data/multiqc_data.json", json.dumps({"staged": sorted(staged), "title": title}))
    write("multiqc_plots/plot.txt", "STUB_PLOT\n")
    record("multiqc", args, "title=%s config=%s staged=%d meta=%d" % (
        title, os.path.basename(cfg), len(staged), len(meta)))


def cmd_gawk(args):
    record("gawk", args, "dispatch=real-awk")
    for cand in ("/usr/bin/gawk", "/opt/homebrew/bin/gawk", "/usr/bin/awk", "/bin/awk"):
        if os.path.exists(cand) and os.access(cand, os.X_OK):
            os.execv(cand, [cand] + list(args))
    die("gawk: no system awk found")


DISPATCH = {
    "gawk": cmd_gawk,
    "fastqc": cmd_fastqc,
    "simpleaf": cmd_simpleaf,
    "qcatch": cmd_qcatch,
    "kb": cmd_kb,
    "STAR": cmd_STAR,
    "samtools": cmd_samtools,
    "cellbender": cmd_cellbender,
    "cellranger": cmd_cellranger,
    "cellranger-arc": cmd_cellranger_arc,
    "Rscript": cmd_Rscript,
    "python3": cmd_python3,
    "python": cmd_python3,
    "multiqc": cmd_multiqc,
}


def main():
    if len(sys.argv) < 2:
        die("usage: stub_tools.py <tool> [args...]")
    tool = sys.argv[1]
    args = sys.argv[2:]
    fn = DISPATCH.get(tool)
    if fn is None:
        die("no stub for tool %r" % tool)
    sub = args[0] if tool in ("simpleaf", "kb", "STAR", "cellbender",
                              "cellranger", "cellranger-arc") and args else ""
    fail_if_injected(tool, sub, args)
    empty_if_injected(tool, sub)
    fn(args)


if __name__ == "__main__":
    main()
