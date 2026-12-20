Tool delivery for oxo-flow-scrnaseq
====================================

Every rule in main.oxoflow declares one pinned conda environment under envs/
(no docker/singularity directives). oxo-flow content-addresses each spec as
<name>-<sha256(spec)[:8]>, so editing a spec creates a new environment key.

Environment map (15 specs, all referenced by rules; each spec pins the FULL
transitive closure from a linux-64 solve with conda 24.9.1/libmamba,
CONDA_SUBDIR=linux-64, CONDA_OVERRIDE_GLIBC=2.17, CONDA_OVERRIDE_LINUX=5.10;
every package line is channel::name=version=build, not just top-level pins):

  fastqc.yaml              fastqc 0.12.1 + coreutils  fastqc rule
  gzip.yaml                coreutils/grep/gzip/...     gunzip_fasta, gunzip_gtf,
                           (upstream GUNZIP env)       collect_versions, workflow_summary
  python.yaml              python 3.9.5                gtf_gene_filter, methods_description
  gawk.yaml                coreutils + gawk 5.3.1     gtf_source_fix, star_genomeparams_upgrade
                           (readlink -f needs coreutils)
  proprietary.yaml         coreutils+gawk+python       all 8 Cell Ranger / cellranger-arc rules
  simpleaf.yaml            simpleaf/alevin-fry/         simpleaf_index, simpleaf_quant
                           piscem/salmon + coreutils
  qcatch.yaml              qcatch 0.2.12 + scrublet    qcatch
                           0.2.3 + coreutils + pinned
                           bioconda recipe closure
  kb-python.yaml           kb-python 0.28.2 (build     kallistobustools_ref_standard,
                           _2 bundles kallisto +       kallistobustools_ref_velocity,
                           bustools binaries) +        kallistobustools_count
                           coreutils + pinned Python
                           closure
  star_genomegenerate.yaml htslib/samtools/star/gawk    star_genomegenerate
                           + coreutils
  star_align.yaml          star 2.7.10b + coreutils/     star_align
                           findutils/gzip
  scanpy.yaml              scanpy 1.10.2 + python       9 mtx_to_h5ad_* + 3 concat_h5ad_*
                           3.11.18, anndata 0.11.4,     rules
                           pandas 2.3.0, igraph 0.10.8,
                           leidenalg 0.9.1
  anndata.yaml             anndata 0.11.4, pandas       anndata_barcodes
                           2.3.0, python 3.12.11,
                           pyyaml 6.0.2
  cellbender.yaml          cellbender 0.3.2 + python    cellbender_removebackground
                           3.7.12 coreutils + torch
                           closure
  anndatar.yaml            anndataR 1.0.2, rhdf5        6 anndatar_convert_* rules
                           2.54.1, SingleCellExperiment
                           1.32.0, Seurat 5.5.0,
                           SeuratObject 5.4.0, R 4.5.2
  multiqc.yaml             multiqc 1.34 + coreutils    multiqc

Proprietary boundary
--------------------
Cell Ranger (10.0.0) and cellranger-arc (2.0.2) are commercial 10x Genomics
products with no conda-forge/bioconda package; the upstream nf-core modules
explicitly refuse the conda/mamba profiles. There is no legitimate
repo-local installer. envs/proprietary.yaml therefore supplies only the
pinned shell utilities used by those rule shells (coreutils, gawk, python)
and every one of the eight rules starts with a fail-fast guard that requires
a licensed `cellranger` / `cellranger-arc` executable on PATH and exits
nonzero with a diagnostic otherwise. These branches are never marked
verified on a conda-only host and produce no placeholder outputs.

Notes
-----
- Upstream container images were decomposed from the nf-core module
  environment.yml files (or the module's conda directive for star_align and
  mtx_to_h5ad/concat_h5ad).
- QCatch uses the bioconda noarch qcatch=0.2.12 package (the upstream module
  pip-installs the same version) with its full recipe closure pinned
  explicitly; scrublet=0.2.3 is added because the recipe omits qcatch's PyPI
  scanpy[scrublet] extra used by --remove_doublets.
- kb-python build pyhdfd78af_2 is pinned because it bundles the platform
  kallisto/bustools binaries inside kb_python/bins and intentionally drops the
  external kallisto/bustools dependencies of build 0.
- SeuratObject resolves to 5.4.0 on conda-forge (5.5.0 is not published);
  collect_versions records the actual 5.4.0.
- Helper-bundle hashes: env specs that back rules invoking repo-local helper
  files (python, scanpy, anndata, anndatar, multiqc, proprietary, simpleaf,
  qcatch, star_align, cellbender) embed `# helper-bundle-sha256: <sha256>`
  over those files so helper edits change the content-addressed env key.
  Helpers include scripts/cleanup_scratch.sh (EXIT-trap scratch cleanup),
  scripts/cellranger_multi_barcodes.py (validated barcode-table parser) and
  scripts/safe_ref_path.py (validates destructive reference output paths);
  test/env_audit.py verifies each hash and fails if a helper is edited
  without updating the spec.
- Full closure pins include qcatch's resolved anndata 0.12.19 and scrublet
  0.2.3; cellbender's 230-package python 3.7/torch closure; anndatar's
  266-package R 4.5/Bioconductor closure; kb-python's 177-package python 3.8
  closure; and all other transitive dependencies (libgcc, openssl, etc.).
- Rules rely on realpath/mktemp/readlink from the environment, so specs whose
  shells invoke them pin conda-forge coreutils 9.5 (and findutils 4.10.0 for
  star_align) instead of assuming host utilities. test/env_audit.py enforces
  these required packages per spec.
