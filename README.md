# oxo-flow-scrnaseq — Single-cell RNA-seq: alignment, quantification and QC

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-scrnaseq-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-scrnaseq-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-scrnaseq-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

> ⇄ Official port of [`nf-core/scrnaseq`](https://github.com/nf-core/scrnaseq) @ `4.2.0` — same tools, same versions, same commands. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

[![CI](https://github.com/oxo-flow-community/oxo-flow-scrnaseq/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-scrnaseq/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

Run single-cell RNA-seq analysis from raw FASTQ reads to a final MultiQC
report, on **all six upstream aligner branches** of nf-core/scrnaseq 4.2.0
(see the fidelity table for the exact scope). Every rule runs from a pinned,
content-addressed conda environment under `envs/` — no Docker or Singularity
backend is required:

- `aligner = simpleaf` (default; matches upstream nf-core/scrnaseq 4.2.0):
  FastQC read QC, simpleaf/piscem index + `simpleaf quant` (alevin-fry),
  optional QCatch empty-droplet QC report.
- `aligner = cellranger` (proprietary Cell Ranger 10.0.0): reference
  preparation + per-sample `cellranger count` (with optional BAM output).
  **Fails fast with a clear diagnostic** when no licensed `cellranger`
  binary is on PATH; it is not a conda package and is never counted as
  verified on a conda-only host.
- `aligner = cellranger` + `cellranger_multi = true`: multiome mode —
  `cellranger multi` per sample with GEX plus VDJ / antibody / CRISPR / CMO
  (BEAM FASTQs fail closed because upstream does not implement BEAM; see the
  [Cell Ranger multi mode](#cell-ranger-multi-mode) section). Same
  proprietary fail-fast boundary.
- `aligner = kallisto`: `kb ref` + `kb count` (kallisto/bustools, `standard` /
  `lamanno` / `nac` workflows).
- `aligner = star`: STAR `genomeGenerate` + STARsolo per-sample alignment
  (legacy iGenomes index upgrade optional).
- `aligner = cellrangerarc` (proprietary cellranger-arc 2.0.2): `mkref` +
  `count` for multiome ATAC+GEX data. **Fails fast** with a clear diagnostic
  when no licensed `cellranger-arc` binary is on PATH.

All branches converge on the same downstream path: conversion of raw/filtered
matrices to h5ad, CellBender ambient-RNA background removal (not for
cellrangerarc, exactly like upstream), sample-wise h5ad concatenation, and
optional export to Seurat and SingleCellExperiment objects. All results land
under `results/`.

## Installation

### 1. Install oxo-flow

This workflow requires **oxo-flow >= 0.36.1** (executed branch tests target
v0.36.1). The recommended way is the prebuilt release binary:

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/latest/download/oxo-flow-latest-x86_64-unknown-linux-gnu.tar.gz
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
```

Alternatively, install via conda:

```bash
conda install -c bioconda oxo-flow-cli
```

Note: the conda package may lag behind releases; binaries for other platforms
are available on the [releases page](https://github.com/Traitome/oxo-flow/releases).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-scrnaseq.git
cd oxo-flow-scrnaseq
```

### 3. Requirements

- **Reference data** (you provide; see the `[config]` section of `main.oxoflow`):
  a genome FASTA (optionally gzipped) and a gene-annotation GTF (optionally
  gzipped) — defaults `refs/refdata.fa.gz` and `refs/refdata.gtf.gz`. The Cell
  Ranger reference is built from them by the workflow into
  `refs/cellranger_reference` unless you set `build_cellranger_index = false`
  and point `transcriptome` at a pre-built index. Every destructive reference
  output path (`transcriptome`, `cellrangerarc_reference`) must be a dedicated
  child directory under `refs/`; `scripts/safe_ref_path.py` rejects empty, `/`,
  `refs` itself, and any path resolving outside `refs/` before `rm -rf`.
  Reference-prep rules fail closed on missing/empty/truncated/corrupt inputs
  and never publish an empty GTF or FASTA.
- **Sample data**: one raw 10x FASTQ pair per sample as
  `raw/<sample>_R1.fastq.gz` / `raw/<sample>_R2.fastq.gz` (one pair per sample),
  plus a `samplesheet.csv` with columns `sample,fastq_1,fastq_2,protocol,expected_cells`
  for the combined-h5ad step. For `aligner = cellrangerarc`, five pre-named
  files per sample are required instead (the port's naming contract replaces
  the upstream samplesheet `sample_type`/`fastq_barcode` columns):
  `raw/<sample>_gex_S1_L001_R1_001.fastq.gz`, `raw/<sample>_gex_S1_L001_R2_001.fastq.gz`,
  `raw/<sample>_atac_S1_L001_R1_001.fastq.gz`, `raw/<sample>_atac_S1_L001_R2_001.fastq.gz`,
  `raw/<sample>_atac_S1_L001_R3_001.fastq.gz`.
- **Optional-modality FASTQs** (only for `cellranger_multi = true`): one pair
  per modality per sample in `refs/cellranger_multi_metadata.tsv` — columns
  `<modality>_fastq_1` / `<modality>_fastq_2` for `vdj`, `ab`, `beam`, `crispr`
  and `cmo` (GEX always comes from `raw/<sample>_R{1,2}.fastq.gz`). An empty
  cell = the modality is absent for that sample. The shipped file is a
  lookup-only stub with the header and two empty rows; edit it when enabling
  the mode. Upstream reads these paths from the `--cellranger_multi_sample_*`
  CLI flags; the port reads them from the metadata table instead (see the
  [Cell Ranger multi mode](#cell-ranger-multi-mode) section).
- **Barcode whitelists**: simpleaf and STARsolo select the whitelist
  automatically from `config.protocol` (10XV1→`assets/whitelist/10x_V1_barcode_whitelist.txt.gz`,
  10XV2→V2, 10XV3→V3, 10XV4→V4), matching upstream's protocol table; setting
  `config.whitelist` overrides that automatic choice with an explicit path.
  Protocols without an upstream whitelist (dropseq/smartseq) run with no
  whitelist (`whitelist = ""`), and no manual `whitelist` setting is needed
  for 10XV1–10XV4.
- **Compute**: up to 12 CPUs and 72 GB RAM per rule (Cell Ranger `mkref` /
  `count`); h5ad conversion, CellBender and concatenation rules use 6 CPUs /
  36 GB, QC/prep rules 1–2 CPUs / 6–12 GB. Per-sample rules run concurrently,
  so peak usage scales with the number of samples and `-j`.

> **Cell Ranger memory sizing.** `mkref`/`count` auto-size `--localmem`
> to 2/3 of the *actually free* physical memory (`/proc/meminfo`
> MemAvailable, 1 GB floor) — never the machine's effective total, which
> counts swap: cellranger's job manager waits forever when `--localmem`
> exceeds the free RAM (live: `Need 6 GB ... (2.6 GB available)` looped
> for hours on a 3.7 GB box). Real runs still want 10x's documented 8 GB
> floor; the tiny test fixtures run on smaller machines with swap
> absorbing overflow. Set `cellranger_localmem` to force a value.
- **Tool delivery**: every rule declares a pinned conda environment under
  `envs/` (`conda = "envs/<tool>.yaml"`); oxo-flow creates/reuses the
  content-addressed `<name>-<hash8>` environment. No Docker or Singularity
  backend is used. The eight Cell Ranger / cellranger-arc rules point at
  `envs/proprietary.yaml` (shell utilities only) and fail fast with a clear
  diagnostic unless a licensed 10x binary is on PATH — they are never marked
  verified on a host without the commercial tool. Python/R helper files are
  covered by helper-bundle hashes embedded in their env specs so editing a
  helper invalidates the env key (checked by `test/env_audit.py`).

## Usage

```bash
# 1. install oxo-flow (see Installation)
# 2. prepare data: raw/<sample>_R1.fastq.gz / _R2.fastq.gz, a samplesheet.csv,
#    and reference files (refs/refdata.fa.gz, refs/refdata.gtf.gz) — a synthetic 3-gene test reference is committed under refs/ (swap in a real FASTA/GTF for real data)
# 3. preview the plan
oxo-flow dry-run main.oxoflow
# 4. run
oxo-flow run main.oxoflow -j 8
# 5. run a subset
oxo-flow run main.oxoflow -t multiqc --samples first:2
```

### Configuration

- **Default config knobs** mirror upstream params: `aligner = "simpleaf"`
  (upstream default), `protocol = "10XV2"` (matches the shipped synthetic 10x
  v2 fixtures; upstream leaves protocol at `auto`, which only cellranger
  interprets), `save_align_intermeds=true` → `--create-bam true`,
  `expected_cells=""` → no `--expect-cells` flag. For `simpleaf`/`kallisto`/
  `star`, `protocol = "auto"` fails fast with upstream's exact error ("Only
  cellranger supports protocol = 'auto'…") — pick `10XV1`–`10XV4`, `dropseq`
  or `smartseq` (kallisto/star only).
- **`.gz` detection**: upstream decides at runtime whether to gunzip (`fasta.endsWith('.gz')`);
  oxo-flow cannot inspect file names, so `fasta_gz`/`gtf_gz` are explicit flags. When a
  plain FASTA/GTF is used, set the flag to `false` and point `fasta_prepared`/`gtf_prepared`
  at the actual file paths.
- **Pre-built index**: with `build_cellranger_index=false` and `transcriptome=<index dir>`,
  `cellranger_mkgtf`/`cellranger_mkref` are skipped and count runs directly (upstream
  `--cellranger_index` behavior). The same pattern exists per aligner:
  `simpleaf_index` (pre-built simpleaf index dir), `kallisto_index` (pre-built
  `kb_ref_out.idx`; prebuilt mode requires `txp2gene`, mirroring upstream's
  assert), `star_index` (pre-built STAR index dir), `cellrangerarc_reference`
  (pre-built cellranger-arc reference; when the build rule runs, its output
  path must be a child of `refs/`). The corresponding build rule is skipped
  and the run rules fail fast with a clear message if the path is absent.
- **Reference chain** (defaults shown): `fasta=refs/refdata.fa.gz` →
  `fasta_prepared=refs/refdata.fa` → `gtf_filtered=refs/refdata_genes.gtf` →
  `gtf_mkgtf=refs/refdata_genes.filtered.gtf` → `transcriptome=refs/cellranger_reference`.
  When enabling `gtf_source_fix`, also set `gtf_mkgtf_input` to the source-fixed file.
- **Aligners** (all switches are `--arg aligner=… --arg protocol=…`):
  `simpleaf` (index from `fasta`+`gtf`, or from `transcript_fasta` which
  requires `txp2gene`; `skip_qcatch`, `simpleaf_umi_resolution`, `remove_doublets`,
  `qcatch_n_partitions`); `kallisto` (`kb_workflow` = standard/lamanno/nac,
  `kb_t1c`/`kb_t2c` overrides); `star` (`star_feature` supports exactly `Gene` or `Gene Velocyto` → separate `--soloFeatures` argv tokens; other STARsolo features and standalone `Velocyto` fail fast before STAR runs,
  `star_index_legacy` = upgrade a legacy iGenomes 2.6.x index,
  `star_ignore_sjdbgtf`, `seq_center` → `--outSAMattrRGline CN`);
  `cellrangerarc` (`cellrangerarc_config` = optional mkref config json,
  auto-generated when empty). `cellranger_multi = true` switches the
  cellranger branch from `count` to `multi` (see the [Cell Ranger multi
  mode](#cell-ranger-multi-mode) section); `cellranger_multi_gex_reference` /
  `cellranger_multi_vdj_reference` / `cellranger_multi_fb_reference` /
  `cellranger_multi_barcodes` map to upstream's `--cellranger_index` /
  `--cellranger_vdj_index` / `--fb_reference` / `--cellranger_multi_barcodes`,
  and `skip_cellrangermulti_vdjref` skips the VDJ reference build exactly like
  upstream's param of the same name.
- **Conda environments**: each `envs/*.yaml` is derived from the upstream
  nf-core module `environment.yml` (or the module's conda pin) with exact
  versions; see `envs/README-envs.txt`. `python-igraph`/`leidenalg` were
  solver-tested together (0.10.8 + 0.9.1; python 3.11.18). QCatch 0.2.12 uses
  the bioconda noarch package and its pinned recipe closure instead of
  upstream's pip install. Cell Ranger / cellranger-arc have no conda package
  and fail fast as documented above.
- **Completion notifications** (upstream `--email` / `--email_on_fail`, and the
  template's `--hook_url` webhook): `email="..."` sends a summary email on
  success, `email_on_fail="..."` is the failure address (plain `email` wins on
  failure, like upstream), `hook_url="..."` receives a `curl -X POST` with the
  run counters on both paths. All default empty = no notifications (upstream's
  default too). Delivered by the `[workflow] on_complete` / `on_error` hooks —
  requires engine ≥ 0.17.0; older engines ignore the hook keys.
- **`samplesheet`** (for `CONCAT_H5AD`): user CSV with the upstream columns
  (`sample,fastq_1,fastq_2,protocol,expected_cells`); see `test/fixtures/samplesheet.csv`.
  The `raw/` symlink in the repo root points at `test/fixtures/raw/` so `validate`/`dry-run`
  see the fixture reads as existing inputs; replace the fixtures with real data for runs.

### Reference genome

The pipeline expects `refs/refdata.fa.gz` + `refs/refdata.gtf.gz` and derives
the rest: gunzip → `refs/refdata.fa|.gtf`, GTF gene filter →
`refs/refdata_genes.gtf`, mkgtf → `refs/refdata_genes.filtered.gtf`, mkref →
`refs/cellranger_reference/`. The committed synthetic reference is a
3-protein-coding-gene chr1 (two exons per gene: 100-300/400-600,
800-1000/1100-1300 and 1500-1700/1800-2000) padded to 52,000 bp — STAR 2.7.x
double-frees on ~2 kb genomes — and `test/fixtures/generate_fixtures.py` draws
the test reads from those exons. `test/check_contract.py` guards the >= 50 kb
padding against regression.

## Source

Ported from **[nf-core/scrnaseq](https://github.com/nf-core/scrnaseq)**, version
`4.2.0` (commit `3fc17b4f971a89e47c88337de71d0e777ffad8cc`, MIT). Created
2026-08-15; this workflow may lag behind upstream releases. Upstream
attribution and licensing details are in [NOTICE.md](NOTICE.md); the upstream
MIT license is retained verbatim in [LICENSE.upstream](LICENSE.upstream).

## Fidelity

Rows cover every upstream process/subworkflow of nf-core/scrnaseq 4.2.0, on all
six aligner branches. Container directives are replaced by pinned conda env
specs derived from the upstream modules' `environment.yml`/conda pins (no
`latest`); helper scripts are covered by embedded helper-bundle hashes.
Deviations from upstream mechanics are called out per row; one multi-lane data
limitation remains and is listed at the bottom with evidence.
`PIPELINE_COMPLETION` is ported via workflow-level hooks (row below).

**Tool boundary (honest scope).** `cellranger` (10.0.0) and `cellranger-arc`
(2.0.2) are commercial 10x Genomics programs with no conda/pixi package; the
upstream nf-core modules explicitly refuse conda/mamba profiles. Their eight
rules therefore carry a fail-fast guard: absent a licensed binary on PATH they
exit nonzero with a diagnostic naming the proprietary tool and stating the
branch is not verified — they never emit placeholder outputs. All other rules
run from pinned conda environments (`simpleaf`, `kallisto`/`bustools`, `STAR`,
`fastqc`, `cellbender`, `scanpy`/`anndata`, `anndataR`, `MultiQC`, `qcatch`,
`gawk`, `python`, `coreutils`).

**Verification status.** The original container-backed port passed five
configurations end-to-end on tx-ubuntu (2026-08-26/27, engine 0.15.0 +
apptainer): `aligner = cellranger`, `simpleaf`, `kallisto`, `star` (10X) and
`star` with `protocol = dropseq`. After the 2026-12 conversion to conda
environments, all 15 env specs solve for linux-64 (glibc 2.17), `validate`/
`lint`/`dry-run`/`debug` pass on oxo-flow v0.36.1, and `test/run.sh` executes
every feasible aligner, multiome-stub, QC, failure/rerun and mutation branch
offline with deterministic boundary stubs plus real semantic/numeric tests of
the h5ad/GTF/path helper scripts (see [Test](#test)). The pre-audit merged
head passed a 24/24-job live run on the bench host; the scientific-audit fixes
in this revision are verified by the offline executed suite and still require
a fresh live run before being claimed live-verified. The proprietary Cell
Ranger branches remain unverified on a conda-only host. STAR `star_feature`
supports `Gene` and `Gene Velocyto`; unsupported combinations (`GeneFull`,
`SJ`, `GeneFull_*`, standalone `Velocyto`) fail closed before STAR runs, and
STAR `smartseq`/unsupported-feature gates skip the Gene-matrix conversion
chain. Velocyto layers are attached when `Gene Velocyto` is requested and the
non-empty `Solo.out/Velocyto/{raw,filtered}` files are present.

| Upstream process/rule | oxo-flow rule | Tool (version) | Notes |
|---|---|---|---|
| `PIPELINE_INITIALISATION` (samplesheet check) | sample source + `config.samplesheet` | — | Samplesheet (`sample, fastq_1, fastq_2, protocol, expected_cells`) maps to `[[sample_groups]]`; `expected_cells` column → `config.expected_cells`; per-sample `protocol` column is informational (chemistry comes from `--protocol`). Schema checks are enforced by the port's fixtures + README contract. |
| `FASTQC` | `fastqc` | fastqc 0.12.1 | Same command and staging (`<sample>_{1,2}.fastq.gz` links to the raw pairs), hardened to be idempotent on rerun and fail closed on missing inputs/outputs; `fastqc --quiet --threads <effective_threads> --memory <effective_memory_mb/effective_threads clamped 100-10000>`. Published under `results/fastqc/` (upstream default publishDir). `--memory` computed in-shell from effective (scheduler-clamped) resources, never declared ones. |
| `GUNZIP` (as `GUNZIP_FASTA`) | `gunzip_fasta` | gzip 1.13 | Same decompression, hardened fail-closed: quoted paths, nonempty input check, `gzip -t` integrity test, atomic temp-file decompression, nonempty output check. Runs only when `config.fasta_gz` (upstream decides by `.endsWith('.gz')` at runtime — port uses an explicit flag, see Gotchas). |
| `GUNZIP` (as `GUNZIP_GTF`) | `gunzip_gtf` | gzip 1.13 | Same hardened decompression as above for the GTF. |
| `GTF_GENE_FILTER` | `gtf_gene_filter` | python 3.9.5 | Same bundled script `filter_gtf_for_genes_in_genome.py`, same flags (`--gtf --fasta -o`); output name `<fasta_stem>_genes.gtf` is `config.gtf_filtered`. Hardened fail-closed: rejects missing/empty FASTA or GTF, malformed GTF lines, zero feature lines and zero matching lines; writes atomically and logs all sorted GTF sequence IDs (not the last parsed line). Ordered after the conditional `gunzip_*` producers. |
| `GAWK` (as `GTF_SOURCE_FIX`) | `gtf_source_fix` | gawk 5.3.1 | Same awk program (`FS=OFS="\t"`, source-field spaces→underscores, output suffix `gtf`), with quoted paths, nonempty input/output checks and atomic temporary output. Off by default, exactly like upstream (only fires for iGenomes entries flagged `gtf_source_has_spaces`). |
| `CELLRANGER_MKGTF` | `cellranger_mkgtf` | cellranger 10.0.0 (proprietary) | Same command incl. the three `--attribute=gene_biotype:` filters. Runs when `build_cellranger_index=true` **or** when `cellranger_multi` needs a VDJ reference build (`cellranger_multi=true`, no `cellranger_multi_vdj_reference`, `skip_cellrangermulti_vdjref=false`), so a prebuilt GEX reference with `build_cellranger_index=false` still builds the GTF consumed by `cellranger_mkvdjref` (upstream condition). Fails fast with a clear diagnostic when no licensed `cellranger` binary is on PATH. |
| `CELLRANGER_MKREF` | `cellranger_mkref` | cellranger 10.0.0 (proprietary) | Same command (`--genome=cellranger_reference --fasta=… --genes=… --localcores --localmem --nthreads`), then the built directory is relocated to `config.transcriptome` (default `refs/cellranger_reference`). `config.transcriptome` is validated by `scripts/safe_ref_path.py` as a dedicated child of `refs/` before any `rm -rf`; `--localmem` auto-sizing is portable (`/proc/meminfo` when present, else effective memory). Fails fast without the licensed binary. |
| `CELLRANGER_COUNT` | `cellranger_count` | cellranger 10.0.0 (proprietary) | Same command with upstream `getProtocol(aligner=cellranger)` mapping (`auto`→`auto`, 10XV1-4→`SC3Pv1`-`SC3Pv4`, unrecognized values passed through with a warning) — never raw `10XV2`. Each sample runs in a per-instance `mktemp -d` scratch (absolute `TMPDIR` required, EXIT trap cleanup): reads staged under `$WORK/fastq_all/<sample>_S1_L001_R{1,2}_001.fastq.gz`, `cellranger count --id <sample> --sample <sample> --fastqs "$WORK/fastq_all" --transcriptome <abs> --localcores … --localmem … --chemistry "$CHEM" --create-bam <bool>` + `--expect-cells` when set. The outs tree is verified (raw/filtered h5 + web_summary) then relocated to `results/<aligner>/count/<sample>/outs/` (upstream publishDir `outdir/cellranger/count`). Skipped when `cellranger_multi = true`. Fails fast without the licensed binary; multi-lane samples are not represented (one pair per sample). |
| `CELLRANGER_MKVDJREF` | `cellranger_mkvdjref` | cellranger 10.0.0 | Same command, with `--genome=cellranger_vdj_reference` as a PLAIN folder name (upstream `reference_name`, not a path), run from a per-instance `mktemp -d` scratch with absolute `--fasta`/`--genes`, then the built folder is moved to `refs/cellranger_vdj_reference/`; an EXIT trap cleans the scratch. Runs only when `cellranger_multi = true` and no `cellranger_multi_vdj_reference` is set and `skip_cellrangermulti_vdjref = false` — mirrors the upstream `if (!cellranger_vdj_index && !params.skip_cellrangermulti_vdjref)` gate. Its `{config.gtf_mkgtf}` input keeps `cellranger_mkgtf` scheduled even when `build_cellranger_index=false` and a prebuilt GEX reference is used. Output at `refs/cellranger_vdj_reference/`. |
| `CELLRANGER_MULTI` | `cellranger_multi` | cellranger 10.0.0 (proprietary) | Same module (`cellranger multi --id <sample> --csv=<config.csv> --localcores … --localmem …`, `TENX_DISABLE_TELEMETRY` set): each sample runs in its own `mktemp -d` scratch (EXIT trap cleanup): per-modality reads staged under `$WORK/fastq_all/<modality>/` with Cell Ranger naming, config.csv assembled under `$WORK` with `[gene-expression]` (reference/chemistry/create-bam), `[vdj]`, `[feature]` and `[libraries]` rows per present modality, and `[samples]` when CMO FASTQs are present via `scripts/cellranger_multi_barcodes.py` (documented schema `sample,multiplexed_sample_id,description[,cmo_ids]` mapped to `sample_id,cmo_ids,description`); no blank separator lines are written, matching upstream's blank-line stripping. BEAM/Antigen Capture FASTQs fail closed because nf-core/scrnaseq 4.2.0 does not implement BEAM panels or the `[antigen-specificity]` section; half-filled modality pairs also fail closed. GEX reference is checked at runtime (not a static input) so a prebuilt `cellranger_multi_gex_reference` works with `build_cellranger_index=false`; in that mode VDJ FASTQs without an override still build the GTF + VDJ reference (`cellranger_mkgtf` is gated on the VDJ build too). Declares web_summary + per_sample_outs raw/filtered h5. outs tree relocated to `results/<aligner>/multi/<sample>/outs/`. Upstream's `groupTuple` + EMPTY-file injection is replaced by the metadata table (see [Cell Ranger multi mode](#cell-ranger-multi-mode)). Fails fast without the licensed binary. |
| `SIMPLEAF_INDEX` | `simpleaf_index` | simpleaf 0.19.5, piscem 0.12.2, alevin-fry 0.11.2, salmon 1.10.3 | Same command (`simpleaf set-paths` + `simpleaf index --threads … [--ref-seq <transcript_fasta> | --fasta … --gtf …] -o refs/simpleaf_index`; `ulimit -n 2048` and `ALEVIN_FRY_HOME` exported). Transcript-fasta mode requires `txp2gene`, mirroring upstream's assert. Output is written directly under `refs/simpleaf_index/`. |
| `SIMPLEAF_QUANT` | `simpleaf_quant` | simpleaf 0.19.5, alevin-fry 0.11.2, piscem 0.12.2, salmon 1.10.3 | Same command (`simpleaf quant [--t2g-map …] --chemistry <protocol-mapped> --index … --reads1/2 … --resolution cr-like --output simpleaf_quant --threads … --anndata-out --unfiltered-pl <whitelist>`; cell filtering hardcoded to `unfiltered-pl` upstream → input_type is always raw). Protocol→chemistry mapping and per-protocol whitelist mirror `assets/protocols.json`; dropseq passes `--unfiltered-pl` without a whitelist. Each sample instance runs in its own `mktemp -d` scratch under `TMPDIR` (absolute index/read/whitelist paths, per-instance `ALEVIN_FRY_HOME="$WORK"`, `--output "$WORK/simpleaf_quant"`), validates `af_quant/alevin/quants.h5ad`, clears the declared target, and moves the result into `results/simpleaf/<sample>/simpleaf_quant/`; an EXIT trap removes the scratch on success and failure. Output `results/simpleaf/<sample>/simpleaf_quant/af_quant/`. |
| `QCATCH` | `qcatch` | qcatch 0.2.12, scrublet 0.2.3 | Same command (`qcatch --input <af_quant dir> --output qcatch [--chemistry 10X_3p_v2/v3/v4] --save_filtered_h5ad --export_summary_table [--n_partitions] [--remove_doublets --visualize_doublets]`), same output renames (`QCatch_report.html` → `<sample>_qcatch_report.html`, `filtered_quants.h5ad` → `<sample>_filtered_quants.h5ad`, `summary_table.csv` → `<sample>_metrics_summary.csv`). Chemistry mapping for 10XV2-4 only, exactly like upstream. Each sample instance runs in its own `mktemp -d` scratch under `TMPDIR` (`--input <abs af_quant> --output "$WORK/qcatch"`), validates all three outputs, then moves them to `results/simpleaf/<sample>/qcatch/`; an EXIT trap removes the scratch on success and failure. scrublet 0.2.3 is pinned alongside qcatch because the bioconda recipe omits the PyPI `scanpy[scrublet]` extra that `--remove_doublets` invokes via `sc.pp.scrublet`. |
| `KALLISTOBUSTOOLS_REF` | `kallistobustools_ref_standard`, `kallistobustools_ref_velocity` | kb-python 0.28.2 | Same commands: standard `kb ref -i … -g … -f1 cdna.fa --workflow standard`; non-standard workflows (`lamanno`/`nac`) add `-f2 intron.fa -c1 cdna_t2c.txt -c2 intron_t2c.txt --workflow <mode>`. Mutual exclusion is a `when` on `kb_workflow` (upstream picks the command by the same variable). Outputs under `refs/kallisto/`. |
| `KALLISTOBUSTOOLS_COUNT` | `kallistobustools_count` | kb-python 0.28.2 | Same command (`kb count -t … -i … -g … [-c1 …] [-c2 …] -x <technology> --workflow <kb_workflow> --filter -o <sample>.count -m <max(1, memory.toGiga()-1)>G reads`); technology mapping for 10XV1-4/DROPSEQ/SMARTSEQ mirrors upstream, memory clamped to >= 1G. Declares the whole `results/kallisto/<sample>.count/` directory as the producer contract; the shell validates the exact real kb-python 0.28.2 filenames per `--workflow` in `counts_unfiltered` and (for barcoded protocols) `counts_filtered`: standard `cells_x_genes.{mtx,barcodes.txt,genes.txt}`; lamanno `spliced.{mtx,barcodes.txt,genes.txt}` + `unspliced.{mtx,barcodes.txt,genes.txt}`; nac `cells_x_genes.{mature,nascent,ambiguous}.mtx` + `cells_x_genes.{barcodes.txt,genes.txt}` (no fabricated `cells_x_genes.mtx` for lamanno/nac); stale count dirs are cleared before rerun. |
| `STAR_GENOMEGENERATE` | `star_genomegenerate` | star 2.7.11b, samtools 1.21, gawk 5.1.0 | Same command: `samtools faidx` + gawk SAindexNbases heuristic from the `.fai` (14 cap), `--runMode genomeGenerate --genomeDir … --genomeFastaFiles … --sjdbGTFfile … --runThreadN … --genomeSAindexNbases … --limitGenomeGenerateRAM <memory-100000000>`. Output under `refs/star_index/`; a fresh build also removes any stale `refs/star_index_upgraded/` so it cannot shadow the new index. |
| `STAR_GENOMEPARAMS_UPGRADE` | `star_genomeparams_upgrade` | coreutils 9.5, gawk 5.3.1 | Same script: symlink the legacy index files, awk-rewrite `genomeParameters.txt` (versionGenome 20201 → 2.7.4a, append genomeType/Full + genomeTransformType/None + genomeTransformVCF/-), move to `refs/star_index_upgraded/`. Fires only when `star_index` is set and `star_index_legacy=true` (upstream `isStarIndexLegacy`). |
| `STAR_ALIGN` | `star_align` | star 2.7.10b | Same command: reads passed REVERSE first, `--readFilesCommand zcat --runDirPerm All_RWX --outWigType bedGraph --twopassMode Basic --outSAMtype BAM SortedByCoordinate --limitBAMsortRAM <memory bytes>`, `--soloCBwhitelist` with `.gz`→uncompress staged in a private `mktemp -d` scratch as `whitelist_<protocol>.txt` (dropseq/smartseq get `--soloCBwhitelist None`), `--soloType`/`--soloUMIlen` per protocol (10XV1/2→10, 10XV3/4→12, dropseq/smartseq→none), `--soloCellFilter CellRanger2.2 <expected_cells> 0.99 10` when set, `--soloFeatures` passed as separate argv tokens (`Gene Velocyto` → two tokens; STAR 2.7 rejects one combined token), with `star_feature` validated to exactly `Gene` or `Gene Velocyto` before STAR runs (unsupported `GeneFull`/`SJ`/`GeneFull_*` and standalone `Velocyto` fail fast with explicit diagnostics), plus Velocyto output publish rename (`raw`/`filtered` → `velocyto_raw`/`velocyto_filtered`) and non-empty file checks (`barcodes.tsv`, `features.tsv`, `ambiguous.mtx`, `spliced.mtx`, `unspliced.mtx`) when Velocyto was requested. STAR runs in the private scratch (files moved into a freshly cleared `results/star/<sample>/`), Solo.out tsv/mtx are gzipped, BAM kept only when `save_align_intermeds=true`. Index selection: explicit `star_index` (using the upgraded `refs/star_index_upgraded/star` only when `star_index_legacy=true`) > built `refs/star_index/star`; a stale upgraded directory never shadows an explicit or built index. `--outSAMattrRGline` tags are passed as separate argv tokens (`ID:<sample>`, optional `CN:<seq_center>`, `SM:<sample>`) with no literal quotes. The per-instance scratch is removed by an EXIT trap on success and failure. |
| `CELLRANGERARC_MKGTF` | `cellrangerarc_mkgtf` | cellranger-arc 2.0.2 (proprietary) | Same command as upstream (`cellranger-arc mkgtf` with the three biotype filters). Runs only when `build_cellranger_index=true`; fails fast without the licensed binary. |
| `CELLRANGERARC_MKREF` | `cellrangerarc_mkref` | cellranger-arc 2.0.2 (proprietary) | Same flow: per-instance `mktemp -d` scratch (EXIT trap cleanup) and an auto-generated mkref config json whose `genome` is the PLAIN basename of `cellrangerarc_reference` (no slash), honoring a non-default reference path — e.g. default `refs/cellrangerarc_reference` → `genome: ["cellrangerarc_reference"]`; absolute `input_fasta`/`input_gtf` paths. `cellrangerarc_reference` is validated by `scripts/safe_ref_path.py` as a dedicated child of `refs/` before any `rm -rf`; a user `cellrangerarc_config` is copied as config (its genome name must match the reference basename); then `cellranger-arc mkref --config="$WORK/config" --nthreads <effective_threads>`, the built genome folder is moved to the declared reference path, and `reference.json` is verified after publish. `cellrangerarc_reference` can point at an existing reference to skip building. Fails fast without the licensed binary. |
| `CELLRANGERARC_COUNT` | `cellrangerarc_count` | cellranger-arc 2.0.2 (proprietary) | Same flow with private per-sample `mktemp -d` scratch: fastqs staged under `$WORK/fastqs/`, 2-row `lib.csv` (Gene Expression / Chromatin Accessibility), `cellranger-arc count --id=<sample> --libraries=… --reference=<abs> --localcores … --localmem … [--expect-cells]`, outputs verified then relocated to `results/<aligner>/count/<sample>/outs/`. Fails fast without the licensed binary. Deviation: the upstream samplesheet's `sample_type`/`fastq_barcode` columns are replaced by a fixed file-naming contract. |
| `MTX_TO_H5AD` | `mtx_to_h5ad_{raw,filtered,multi_raw,multi_filtered,simpleaf,kallisto_raw,kallisto_filtered,star_raw,star_filtered}` | scanpy 1.10.2 / pandas / anndata | Same template scripts per aligner (`mtx_to_h5ad_cellranger.py` — read_10x_h5, also used for cellrangerarc and the multi branch exactly like upstream's `(input_aligner in ['cellranger','cellrangerarc','cellrangermulti']) ? 'cellranger' : input_aligner`; `mtx_to_h5ad_simpleaf.py`; `mtx_to_h5ad_kallisto.py` with standard/lamanno/nac branches; `mtx_to_h5ad_star.py`, which resolves `Solo.out/Velocyto/velocyto_{raw,filtered}` (the renamed STAR Solo Velocyto dirs; Gene-only runs attach no layers) and attaches shape-checked `ambiguous`/`spliced`/`unspliced` layers aligned to Gene barcodes/features), one rule per aligner×input_type; the multi branch reads the per-sample count h5s from `per_sample_outs/<sample>/count/` (upstream `CELLRANGER_MULTI` emits the same files under `count/`). Raw/filtered gating mirrors the upstream channels: simpleaf emits only raw (upstream hardcodes `unfiltered-pl`); star/kallisto filtered conversions skip for protocols without a whitelist (dropseq/smartseq) — the upstream filtered dirs don't exist there. |
| `CELLBENDER_REMOVEBACKGROUND` | `cellbender_removebackground` | cellbender 0.3.2 | Same command `TMPDIR=$WORK cellbender remove-background --cpu-threads <effective_threads> --estimator-multiple-cpu --input <abs> --output <sample>.h5` (no `--cuda`: GPU profile is out of scope). Runs in a fresh private `mktemp -d` scratch so a stale `ckpt.tar.gz` can never be resumed; the full output set is verified and moved to `results/<aligner>/<sample>/cellbender_removebackground/`. Skipped for `cellrangerarc`, exactly like upstream. |
| `ANNDATA_BARCODES` | `anndata_barcodes` | anndata 0.11.4 / pandas | Same template script (barcode CSV → subset → write), same output name `<sample>_cellbender_filter_matrix.h5ad`. Skipped for `cellrangerarc` with the upstream subworkflow. |
| `CONCAT_H5AD` | `concat_h5ad_filtered`, `concat_h5ad_cellbender_filter`, `concat_h5ad_raw` | scanpy 1.10.2 | Same template script (`ad.concat(label="sample", merge="unique", index_unique="_")` + samplesheet join on `sample`), with deterministic sample-key derivation (`<sample>_[input_type]_matrix.h5ad` → `<sample>`, stripping the input-type suffix), deterministic sorted samplesheet collapse, a fail-closed check that every concatenated sample exists in the samplesheet, and a no-NaN check before writing. Upstream runs one process per input_type; the port has one rule per input_type. Gating mirrors the upstream channels: `filtered` skips for simpleaf (no filtered h5ads), star+dropseq and kallisto+dropseq (no filtered dirs), and smartseq (no whitelist); `raw` runs only when `skip_cellbender=true` or aligner=cellrangerarc (raw superseded by the CellBender-filtered h5ad otherwise). |
| `ANNDATAR_CONVERT` | `anndatar_convert_{filtered,cellbender_filter,raw}` + `anndatar_convert_combined_{…}` | anndataR 1.0.2, rhdf5 2.54.1, SeuratObject 5.4.0, SingleCellExperiment 1.32.0 (bioconductor r45 / R 4.5.2) | Same R template (read_h5ad → `as_Seurat()`/`as_SingleCellExperiment()` → saveRDS). Six rules: per sample and per combined h5ad, per input_type; type gating mirrors the concat rules and input/output existence is checked. Upstream `dir.create(<sample>)` calls and versions.yml writing dropped (versions recorded in `collect_versions`). SeuratObject resolves to 5.4.0 on conda-forge (5.5.0 is not published there). |
| `softwareVersionsToYAML` + `collectFile` | `collect_versions` | — | Writes the same file `results/pipeline_info/nf_core_scrnaseq_software_mqc_versions.yml` consumed by MultiQC. Content is the port's pinned env-spec versions (upstream collates live tool versions from a channel topic, which has no oxo-flow equivalent); the recorded versions match the pinned envs (e.g. python 3.9.5/3.11.18, SeuratObject 5.4.0, qcatch 0.2.12) and `test/check_contract.py` asserts consistency. Only blocks for rules that actually run are emitted: active aligner, build vs prebuilt index gates, `skip_qcatch`, `skip_fastqc`, `skip_multiqc`, optional `gtf_source_fix`, CellBender/ANNDATA_BARCODES gating (including the STAR smartseq/Velocyto skip), `CONCAT_H5AD` whenever any concat rule runs (always except the STAR smartseq/Velocyto skip), and cellranger `count` vs `multi` (`CELLRANGER_MULTI`, conditional `CELLRANGER_MKVDJREF`) plus conditional `CELLRANGER_MKGTF`/`MKREF` (MKGTF emitted for either a transcriptome build or a VDJ-reference build). |
| `paramsSummaryMultiqc` + methods description | `workflow_summary`, `methods_description` | — | Default-ON rules producing the summary/methods MultiQC YAMLs from the copied-verbatim `assets/methods_description_template.yml` (the `${…}` placeholders are filled at render time; the methods renderer uses `oxo-flow v0.36.1`). They run in the default config; a single-sample default dry-run plan (`oxo-flow dry-run main.oxoflow --samples first:1`, as exercised by test/run.sh) schedules the 17 simpleaf-path rules; two bundled samples schedule both sample instances — documented new default behavior. |
| `MULTIQC` | `multiqc` | multiqc 1.34 | Same command (`multiqc --force [--title] --config <assets/multiqc_config.yml> .`) run in a private `mktemp -d` scratch; inputs are staged into per-input subdirectories (mirroring upstream `stageAs '?/*'`) so same-named files from different samples (`web_summary.html`, `quants.h5ad`) do not overwrite each other, and stale cwd files from earlier aligner runs cannot leak into a report. The input union covers FastQC + cellranger count web_summary + cellranger multi `multi/` web_summary + simpleaf quants.h5ad + STAR Log.final.out. Default `assets/multiqc_config.yml` copied verbatim from upstream. |
| `PIPELINE_COMPLETION` (email/webhook) | workflow-level hooks (no rule) | sendmail / mail / curl | Same semantics, implemented as `[workflow] on_complete` / `on_error` hooks (engine ≥ 0.17.0; older engines ignore the hook keys, so released-engine runs are untouched). Success email goes to `config.email`; failure email to `config.email` when set, else `config.email_on_fail` (upstream completionEmail address selection); webhook POST (`succeeded=`/`failed=` counters) to `config.hook_url` on both paths. Email via `sendmail -t` when available, else `mail -s`; all three keys default empty — the default run never touches mail or network tools. Best-effort like upstream: a failing notification warns, never changes the run status. |

**Not ported (with reasons):**

| Upstream branch | Reason |
|---|---|
| `skip_cellranger_renaming` (multi-lane samples) | One fastq pair per sample is supported; the staging rename hard-codes lane `L001`. |

**Other deliberate deviations** (documented per row above): FastQC is skipped
for `cellrangerarc` (five reads per sample cannot fit one static input
pattern; upstream runs it on all of them); the arc samplesheet columns are a
file-naming contract; `workflow_summary`/`methods_description` are new
default-ON rules; simpleaf/star map the barcode whitelist per protocol from
the shipped assets and accept `config.whitelist` as an override; the cellranger
multi branch takes its per-modality fastq paths from the metadata table
instead of upstream's `--cellranger_multi_sample_*` CLI flags (see below);
scratch directories are private per-instance `mktemp -d` directories under
`${TMPDIR:-/tmp}` (the rules require an absolute `TMPDIR` and fail closed on a
relative/missing one), removed by an `EXIT` trap that calls
`scripts/cleanup_scratch.sh` (the helper keeps recursive deletion out of the
trap text, because engine v0.36.1's shell validator rejects trap-embedded
`rm -rf` under the conda wrapper); cleanup runs on success and failure and
the helper is covered by each env's helper-bundle hash; `cellranger_count`,
`cellranger_multi`, `simpleaf_quant`, `qcatch`, `star_align`, `cellbender`,
`multiqc`, `cellrangerarc_count/mkref` and `cellranger_mkvdjref` all use this
pattern; Cell Ranger / cellranger-arc branches fail fast
without a licensed binary instead of using a container; STAR `smartseq` and
unsupported `star_feature` values gate off the h5ad conversion chain, and
unsupported `star_feature` values fail closed in `star_align` before STAR runs
(only `Gene` and `Gene Velocyto` are supported).

## Cell Ranger multi mode

`aligner = cellranger` runs `cellranger count` by default; setting
`cellranger_multi = true` switches the cellranger branch to the upstream
`aligner = cellrangermulti` mode — `cellranger multi` per sample, with the
same GEX reads plus any of VDJ, antibody, CRISPR or CMO FASTQ pairs. BEAM
(Antigen Capture) FASTQs are rejected fail-closed: nf-core/scrnaseq 4.2.0
marks BEAM panels as not implemented (`[]`) and produces no
`[antigen-specificity]` section, so the port refuses those inputs rather
than emitting an invalid config.
`count` and `multi` are mutually exclusive (the `when` gates mirror the
upstream aligner branch), and both converge on the same downstream h5ad
chain, so `cellbender`/`concat`/`anndatar` need no changes. Both branches
require commercial Cell Ranger 10.0.0 and fail fast with a diagnostic when no
licensed `cellranger` binary is on PATH; they are never counted as verified
on a conda-only host.

**Per-modality inputs via the metadata table.** Upstream feeds per-sample,
per-modality fastq groups into the module with channel branching
(`groupTuple` + EMPTY-file injection when a modality is absent) — a
variable-cardinality input set that a fixed rule signature cannot express.
The port's metadata binding (`[workflow] metadata_file`, engine ≥ 0.17.0)
replaces it: each sample's optional modality pairs live in one
`<modality>_fastq_1` / `<modality>_fastq_2` column pair of
`refs/cellranger_multi_metadata.tsv`, and an empty cell renders as `''` — the
port's equivalent of the upstream EMPTY-file injection. The `cellranger_multi`
rule reads those cells through `{meta.<modality>_fastq_1/2}` placeholders
(expanded per sample at plan time) and builds the config.csv with only the
present modalities, so the variable-cardinality config is expressible in the
shell with no engine follow-up. The `beam_fastq_1` / `beam_fastq_2` columns
stay in the metadata schema for upstream compatibility, but any non-empty
value is rejected fail-closed because upstream never implemented BEAM.

**Reference selection** mirrors the upstream channels:

- GEX: `cellranger_multi_gex_reference` if set (upstream `--cellranger_index`),
  else the built `{config.transcriptome}`.
- VDJ: `cellranger_multi_vdj_reference` if set (upstream `--cellranger_vdj_index`),
  else the `cellranger_mkvdjref`-built `refs/cellranger_vdj_reference/`
  (skipped when `skip_cellrangermulti_vdjref = true`, same gate as upstream).
- Feature barcoding: `cellranger_multi_fb_reference` (upstream `--fb_reference`),
  **required when** antibody or CRISPR FASTQs are present — the rule fails
  fast with upstream's message otherwise.
- CMO: `cellranger_multi_barcodes` (upstream `--cellranger_multi_barcodes`),
  **required when** CMO FASTQs are present. The documented barcode table
  schema is `sample,multiplexed_sample_id,description[,cmo_ids]`;
  `scripts/cellranger_multi_barcodes.py` validates the required columns,
  fails closed when CMO FASTQs lack a matching row with non-empty
  `cmo_ids`/`multiplexed_sample_id`, and emits the upstream `[samples]`
  header `sample_id,cmo_ids,description` with each row mapped as
  `multiplexed_sample_id,cmo_ids,description`.

All configured paths are existence-checked before `cellranger multi` starts;
VDJ and GEX references are directory checks, the fb reference and barcodes
are file checks.

**Chemistry mapping** reuses the port's protocol→chemistry table
(`auto`→`auto`, 10XV1-4→SC3Pv1-4), with upstream's exact guard that only
cellranger accepts `protocol = 'auto'`; unrecognized protocols pass through
verbatim with a warning (upstream logs the same).

**Outputs** land at `results/<aligner>/multi/<sample>/outs/` — the upstream
module's `outs/` tree including `web_summary.html` and
`per_sample_outs/<sample>/count/sample_{filtered,raw}_feature_bc_matrix.h5`,
which feed the shared `mtx_to_h5ad_multi_{raw,filtered}` rules.

**Verification status:** the branch is validate/lint/dry-run-clean, and
`test/run_branches.py` executes it end-to-end against a deterministic
`cellranger` boundary stub that validates the generated config.csv and emits
the declared outs tree: S1 with VDJ + antibody + CRISPR + CMO produced
`[gene-expression]`/`[vdj]`/`[feature]`/`[libraries]`/`[samples]` sections,
five `[libraries]` rows, and a `sample_id,cmo_ids,description` row mapped from
the documented `sample,multiplexed_sample_id,description,cmo_ids` table; S2
with empty metadata produced the GEX-only config; BEAM FASTQs, an old barcode
header, a missing barcode row, a half-filled modality pair, and a missing VDJ
reference all failed fast with diagnostics and no published outputs; a
prebuilt `cellranger_multi_gex_reference` with
`build_cellranger_index=false` and `skip_cellrangermulti_vdjref=true` ran
without index-builder rules, while prebuilt GEX + VDJ FASTQs + `skip=false`
executed `cellranger_mkgtf` and `cellranger_mkvdjref` (no `mkref`) and then
`cellranger multi` successfully; omitting the GEX override in that mode failed
closed before any multi output; a slow-stub concurrency test ran both samples
simultaneously and verified per-instance scratch/config isolation; Cell
Ranger count argv uses `--chemistry SC3Pv2` for 10XV2 (mapped via the
upstream protocol table, and checked in `debug` output). All eight
proprietary rules (cellranger and cellranger-arc) were executed without the
licensed binaries and failed fast with a clear diagnostic and no outputs. A
live run requires a host with a licensed Cell Ranger 10.0.0 binary (or the
upstream container); these proprietary branches are **not** verified on a
conda-only host.

**Live-root-caused fixes** (engine 0.15.0, tx-ubuntu; carried into the conda
conversion): tool-facing threads/cores use `{effective_threads}` (rules
declare 12/6 CPUs; a 4-core box would oversubscribe); directory-moving rules
clear their target parent before `mv` so reruns never nest (STAR/Solo.out,
simpleaf quant, kb count, MultiQC, CellBender); the STAR index nbases
heuristic truncates with `int()` and a 14 cap (a 52 kb fixture genome floors
to 6 where rounding to 7 "may cause seg-fault"); the fixture GTF gives every
gene two exons with an intron (single-exon transcripts crash simpleaf's
grangers intron pass: polars "invalid series dtype: expected List, got
null"); the fixture genome is padded to 52,000 bp (STAR double-frees on the
original 1.9 kb genome) and `test/check_contract.py` guards the size after a
later commit accidentally shrank `refs/refdata.fa.gz` back to 2 kb. The
conda conversion also added strict `set -euo pipefail` to every rule, portable
`/proc/meminfo`-guarded Cell Ranger memory sizing, gawk-based rewrites invoked
as `gawk`, and fail-closed output checks around every external tool.

## Test

CI pins oxo-flow v0.36.1 (versioned release asset + SHA-256) and runs the
complete acceptance suite:

```bash
bash test/run.sh
```

It performs, in order:

- `test/check_contract.py` — offline contract checks: 46 rules, default
  `simpleaf`/`10XV2`, conda env map, strict shells, proprietary fail-fast
  guards, metadata/README honesty, 52 kb reference guard, fixture/metadata
  schema, `collect_versions`/env pin consistency, and scientific-audit guards
  (clean concat sample ids, deterministic ordering, separate STARsolo feature
  tokens, Velocyto path mapping/layers, reference-prep fail-closed checks,
  safe reference output roots before `rm -rf`, quoting of every
  config/input/meta path placeholder (generated `{sample}` names remain plain
  tokens), fastqc/arc effective resources, STAR feature validation and
  non-empty Velocyto checks, hoisted feature-set lookup, real tests wired into
  CI).
- `test/env_audit.py` — every rule maps to an existing `envs/*.yaml`, every
  spec is referenced and exact-pinned (full transitive closure, no wildcards/
  ranges, no pip subsections), no container directives remain, every
  repo-local helper is covered by its env's current `# helper-bundle-sha256`
  (stale hashes fail), and environment specs that invoke core utilities ship
  `coreutils`/`findutils` instead of assuming host `realpath`/`mktemp`/
  `readlink`.
- `validate`, `lint`, `dry-run` (default, cellranger_multi-enabled, prebuilt
  GEX multi with build_cellranger_index=false + VDJ build, prebuilt-index
  branches) and `debug` (no unexpanded wildcards; cellranger_count debug shows
  the 10XV2→SC3Pv2 mapping and `--chemistry "$CHEM"`).
- `test/run_branches.py` — executed branch suite using the real oxo-flow DAG
  and rule shells in temp sandboxes with deterministic boundary stubs (fake
  `conda` wrapper, stub bio tools, real stdlib GTF filter, real gawk and
  inline methods renderer). Rule shells receive the sandbox TMPDIR via the
  engine tmp_dir knob. It covers: default simpleaf both samples with rerun and
  scratch cleanup; slow-stub concurrent-sample isolation for simpleaf_quant,
  qcatch and cellranger_multi; failure-path scratch cleanup (including
  star_align, cellrangerarc_mkref/count, cellranger_mkvdjref, multiqc,
  cellranger_count) and fail-closed relative-TMPDIR; protocol/chemistry
  mappings 10XV1/2/3/4 + dropseq + smartseq; skip_fastqc/skip_qcatch/
  skip_cellbender/skip_multiqc; qcatch flags; simpleaf prebuilt and
  transcript-fasta branches; gtf_source_fix (incl. versions entry); kallisto
  standard/lamanno/nac real kb-python output contracts (spliced/unspliced,
  mature/nascent/ambiguous; no fabricated cells_x_genes.mtx) + prebuilt + t2c
  overrides + failure/rerun; STAR genomeGenerate/align options, exact RG argv
  tokens without literal quotes, legacy index upgrade, stale-upgraded index
  precedence, supported `Gene`/`Gene Velocyto` tokens and fail-fast negative
  tests for `GeneFull`/`SJ`/`GeneFull_*`/standalone `Velocyto`, non-empty
  Velocyto output files and empty-directory rejection; all eight proprietary
  fail-fast rules without licensed binaries; Cell Ranger count (stubbed, with
  `--chemistry SC3Pv2` argv assertion and per-instance scratch), prebuilt
  transcriptome, Cell Ranger multi full modality matrix + GEX-only + BEAM
  fail-closed + barcode-schema/row/half-pair guards + prebuilt GEX override +
  VDJ guard; prebuilt GEX + VDJ FASTQs + `skip=false` building GTF+VDJ ref
  without mkref, missing GEX override fail-closed, and skip=true VDJ guard;
  cellranger-arc default and non-default reference (stubbed); missing prebuilt
  indexes; CellBender empty-success/failure injection; FastQC stale-output
  clearing; collect_versions conditional blocks (CONCAT_H5AD, GTF_SOURCE_FIX,
  prebuilt GEX+VDJ); reference-prep fail-closed cases (corrupt/empty gzip,
  zero-match GTF, empty filter and `gtf_source_fix` inputs, sorted logging);
  spaced/apostrophe/metachar path cases across reference prep, simpleaf, STAR,
  kallisto and concat; malicious reference output paths (`../`, `refs/../`,
  `refs/keep/../../`, absolute outside; `/` is covered by the real
  `safe_ref_path.py` unit test rather than a shell test) preserving protected
  markers at their resolved paths; and a dry-run gating matrix for every
  skip/prebuilt branch.
- `test/real_scripts_test.py` — real semantic/numeric tests (CI installs the
  pinned `test/requirements-real.txt` venv and sets `REAL_H5AD_PYTHON`):
  combined-h5ad sample ids, samplesheet columns and no-NaN metadata with
  replicate determinism across `PYTHONHASHSEED`; STAR Velocyto directory
  mapping, barcode/feature alignment and spliced/unspliced/ambiguous numeric
  values; a 25,000-feature scale/performance regression check (fails if the
  O(G^2) feature-set rebuild returns or conversion exceeds 45 s); kallisto
  lamanno/nac sorted obs names, exact per-barcode lamanno values and layer
  totals across `PYTHONHASHSEED`; GTF filter matching/sorted logs/fail-closed
  errors including header-only FASTA; and `safe_ref_path.py` accept/reject
  matrix.
- `test/mutation_test.py` — reintroduces thirty-two defects (missing strict
  mode, container directive, wildcard/unpinned dep, stale helper hash,
  default aligner regression, 2 kb genome regression, removed proprietary
  guard, wrong simpleaf chemistry mapping, removed STAR rerun cleanup,
  shared simpleaf scratch, shared qcatch output, shared cellranger multi
  config, static transcriptome input, wrong kb output contract, literal
  quotes in STAR RG args, removed mkgtf VDJ gate, raw cellranger count
  chemistry, plus the audit guards: old concat sample id, unsorted kallisto
  set, one-token STARsolo features, broken Velocyto path mapping, GTF
  zero-match fail-open, last-line GTF logging, unsafe `refs` root accepted,
  mkref ignoring configured path, unquoted gunzip path, missing `gzip -t`,
  missing `coreutils`, fastqc declared resources, plus the review-round
  guards: quadratic feature-set rebuild, unsupported STAR feature accepted,
  and directory-only Velocyto output check) and requires each to be caught
  against a passing baseline real-script suite.

Executed-with-stub branches are labeled as such: they prove DAG wiring, shell
logic, option/protocol mapping, fail-closed behavior and rerun semantics, not
the scientific output of the replaced binaries. The stdlib GTF filter, gawk
rewrites, methods renderer, and the real-script h5ad/GTF/path tests execute
for real (the h5ad tests read and write actual AnnData objects with numeric
layer assertions). A fresh live run on the bench host is still required
before any live-verified claim is made for this revision's converted
environments.

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community. Upstream attribution in
[NOTICE.md](NOTICE.md); the upstream MIT license is retained verbatim in
[LICENSE.upstream](LICENSE.upstream).

## Community

https://oxo-flow-community.github.io/
