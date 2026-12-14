# PIPseq QC Nextflow Pipeline

This is a pipeline for processing single-cell QC metrics from PIPseq data using Nextflow. It runs Illumina DRAGEN's scRNA pipeline per subsample, generates per-subsample and supersample-level QC reports, and (optionally) performs CRISPR guide assignment using two independent methods: CRISPAT and a purity-based method.

The pipeline is designed to run on Illumina Connected Analytics (ICA) — DRAGEN is scheduled onto ICA's FPGA-preset pods (see `pod annotation:` lines in `modules/dragen_scrna.nf`) — but it is plain Nextflow DSL2 and can run anywhere a compatible executor and the required container images are available.

There are two entrypoints, sharing the same underlying engine (`workflows/pipseq_core.nf`):
- **`main.nf`** — production entrypoint. Describes potentially many subsamples via a `--fastq_list` CSV.
- **`main_simple.nf`** — for one-off runs with a single subsample, where hand-writing a `--fastq_list` CSV is unnecessary friction. Takes flat expression/feature/hashing FASTQ lists instead; see [Simple single-subsample entrypoint](#simple-single-subsample-entrypoint).

## Overview

### Terminology

Each **supersample** contains one or more **subsamples**. A **T100** supersample contains **one subsample**, an **M1** supersample contains **eight subsamples**. Each subsample consists of one or more sequencing libraries, typically at least one expression library and at least one feature library.

Subsamples are identified by `RGSM` in the fastq list. All subsamples are processed through DRAGEN scRNA in parallel and subsequently combined into one supersample, identified by `--supersample_id` / `--supersample_basename`.

### Pipeline Workflow

0. **Pre-flight checks** (`PREFLIGHT_CHECKS`, on by default): runs once per supersample before any DRAGEN job and checks from raw reads that the barcode sequence list fits the kit, that each subsample's feature library belongs to its GEX library, and that the feature reads contain the guides of `--scrna_feature_barcode_reference`. By default a problem stops the run before DRAGEN; see [Pre-flight checks](#pre-flight-checks).
1. **Run DRAGEN scRNA** (`DRAGEN_SCRNA`): runs once per subsample, producing per-subsample metrics, barcode summary, and filtered matrix/barcodes/features files.
2. **Generate per-subsample QC** (`GENERATE_SUBSAMPLE_QC`): always runs, one invocation per subsample, regardless of whether guide assignment is enabled.
3. **Concatenate subsamples** (`CONCATENATE`): always runs; merges all subsamples' matrices into one supersample-level AnnData (`.h5ad`) and extracts a CRISPR-features-only AnnData (`.crispr.h5ad`). Handles the single-subsample case automatically. Counts are streamed in bounded row blocks from the `.scRNA.filtered.h5ad` DRAGEN writes for each subsample (after checking it against DRAGEN's `.mtx.gz`), and the merge is done on disk (`anndata.experimental.concat_on_disk`), so peak memory stays at a few GB regardless of how large or how many the subsamples are.
4. **CRISPR guide assignment** (each method is optional and independently toggleable; `--run_crispat_guide_assignment` defaults to `false`, `--run_purity_guide_assignment` defaults to `true`): two independent methods run on the same concatenated CRISPR features and publish separately —
   - **`CRISPAT_GUIDE_ASSIGNMENT`** (runs only if `--run_crispat_guide_assignment` is `true`): CRISPAT's Poisson-Gaussian mixture model.
   - **`PURITY_BASED_GUIDE_ASSIGNMENT`** (runs only if `--run_purity_guide_assignment` is `true`): a simpler purity/count-threshold heuristic (see [Purity-Based Guide Assignment](#purity-based-guide-assignment) below).
5. **Generate supersample QC** (`GENERATE_SUPERSAMPLE_QC`): always runs; combines all per-subsample QC files with CRISPAT's guide assignment results (if available) into the final supersample-level report. The purity-based assignments are not folded into this report.

## Pipeline Structure

```
SingleCell/PIPseqPipeline/
├── main.nf                          # Production entrypoint (--fastq_list)
├── main_simple.nf                   # Simple single-subsample entrypoint (flat FASTQ params)
├── workflows/
│   └── pipseq_core.nf                # Shared engine called by both entrypoints
├── nextflow.config                  # Pipeline configuration (default params, resources, reports)
├── nextflow_schema.json             # Parameter schema for main.nf (drives the ICA-rendered input form)
├── nextflow_schema_simple.json      # Parameter schema for main_simple.nf
├── modules/
│   ├── preflight_checks.nf           # Pre-flight input checks, before DRAGEN
│   ├── dragen_scrna.nf               # Run DRAGEN scRNA for one subsample
│   ├── generate_subsample_qc.nf      # Generate per-subsample QC metrics
│   ├── concatenate.nf                # Concatenate subsamples into a supersample AnnData
│   ├── crispat_guide_assignment.nf   # CRISPAT guide assignment
│   ├── purity_based_guide_assignment.nf  # Purity-based guide assignment
│   └── generate_supersample_qc.nf    # Generate supersample-level QC report
├── bin/
│   ├── preflight_check_barcode_sequence_list.py     # Pre-flight: barcode list vs kit, GEX/feature pairing
│   ├── preflight_check_feature_barcode_reference.py # Pre-flight: feature barcode reference vs feature reads
│   ├── generate_subsample_qc.py      # Per-subsample QC metrics script
│   ├── concatenate_samples.py        # Concatenation script
│   ├── run_crispat_guide_assignment.py   # CRISPAT guide assignment script
│   ├── purity_based_guide_assignment.py  # Purity-based guide assignment script
│   └── generate_supersample_qc.py    # Supersample QC report script
├── docker/                          # Dockerfile/build scripts for the qc_container image
│   └── qc/barcode_lists/             # Pre-flight barcode lists go here before building (not in git)
├── stub_test/                       # Example inputs + `-stub-run` test setup
├── test/                            # Flat pipeline-inputs JSON for each entrypoint, used by ica_tools/start_analysis.py
├── ica_tools/                       # Scripts for publishing/running this pipeline on ICA
│   ├── export_pipeline_to_ica.py     # Imports the current commit into ICA as a git-backed pipeline
│   ├── start_analysis.py             # Interactively starts an ICA analysis run
│   ├── ica_common.py                 # Shared helpers (API key, project list, prompt_choice())
│   └── inputforms/<main|main_simple>/inputForm.json  # Hand-maintained ICA launch-form definitions
└── README.md                        # This file
```

## Quick Start

### Prerequisites

- Nextflow (>= 25.10.0 — required by the pinned `nf-schema` validation plugin; requires network access to the Nextflow plugin registry on first run)
- A DRAGEN container image (`--dragen_container`) — provided by Illumina, not built from this repo; defaults to the official DRAGEN 4.6.2 release image on ICA
- A QC container image (`--qc_container`) — built from `docker/qc/Dockerfile`, see `docker/SETUP.md`. The pre-flight checks need an image that contains the two PIPseq barcode lists (see `docker/qc/barcode_lists/README.md`); with an older image, run with `--run_preflight_checks false`
- An executor/environment that can run the `container` directive (e.g. Nextflow's k8s executor on ICA, or Docker/Singularity enabled locally via your own config)

There is no bundled Nextflow profile for local/container-less execution — every process declares a `container`, so running for real requires a container-capable executor.

### Stub run (no containers required)

Every process has a `stub:` block that just touches placeholder output files, so you can validate the pipeline's wiring without DRAGEN, CRISPAT, or any container:

```bash
cd stub_test
nextflow run ../main.nf -stub-run -params-file stub_inputs/pipeline_input.json

# Simple entrypoint
nextflow run ../main_simple.nf -stub-run -params-file stub_inputs/pipeline_input_simple.json
```

See `stub_test/stub_inputs/` for additional variants (no feature library, cell hashing).

### Running the Pipeline

```bash
nextflow run main.nf \
  --num_input_cells 10000 \
  --fastq_list fastq_list.csv \
  --supersample_id "Supersample_A" \
  --supersample_basename "supersample_a" \
  --min_valid_guides 1 \
  --max_valid_guides 2 \
  --ref_tar /path/to/reference.tar \
  --annotation_file /path/to/annotation.gtf \
  --dragen_container <dragen image> \
  --qc_container <qc image> \
  --outdir results
```

All resource params (CPU/memory/scratch-space allocations per process, plus `dragen_machine_type`) have defaults in `nextflow.config` and don't need to be passed unless you want to override them — see the **Optional** list under [Command-Line Options](#command-line-options).

### fastq_list format

CSV file with columns `RGID, RGSM, RGTY, Read1File, Read2File`:

```csv
RGID,RGSM,RGTY,Read1File,Read2File
lib1_expr,Subsample_001,expression,/path/to/lib1_R1.fastq.gz,/path/to/lib1_R2.fastq.gz
lib1_feat,Subsample_001,feature,/path/to/lib1_feat_R1.fastq.gz,/path/to/lib1_feat_R2.fastq.gz
lib2_expr,Subsample_002,expression,/path/to/lib2_R1.fastq.gz,/path/to/lib2_R2.fastq.gz
```

- `RGSM` values are subsample IDs — all rows with the same `RGSM` belong to the same subsample and are passed to DRAGEN together.
- `RGTY` indicates readgroup type: `expression`, `feature` (CRISPR/feature-barcode library), or `hashing` (cell-hashing library). A subsample can mix multiple `RGTY` values across rows.

### Simple single-subsample entrypoint

For one-off runs with a single subsample, `main_simple.nf` skips the `--fastq_list` CSV entirely — you pass expression/feature/hashing FASTQs directly, and `subsample_id` is set to `--supersample_id`:

```bash
nextflow run main_simple.nf \
  --num_input_cells 10000 \
  --expression_r1_fastqs r1_lane1.fastq.gz,r1_lane2.fastq.gz \
  --expression_r2_fastqs r2_lane1.fastq.gz,r2_lane2.fastq.gz \
  --supersample_id "Sample_A" \
  --supersample_basename "sample_a" \
  --min_valid_guides 1 \
  --max_valid_guides 2 \
  --ref_tar /path/to/reference.tar \
  --annotation_file /path/to/annotation.gtf \
  --dragen_container <dragen image> \
  --qc_container <qc image> \
  --outdir results
```

- `--expression_r1_fastqs` / `--expression_r2_fastqs` are **required** lists of files, matched by position (supports multiple lanes — just list multiple files).
- `--feature_r1_fastqs` / `--feature_r2_fastqs` are optional; if given, `--scrna_feature_barcode_reference` is required.
- `--hashing_r1_fastqs` / `--hashing_r2_fastqs` are optional; if given, `--scrna_cell_hashing_reference` is required.
- Every other param (`num_input_cells`, `min_valid_guides`/`max_valid_guides`, `ref_tar`, `annotation_file`, `dragen_container`, `qc_container`, `run_crispat_guide_assignment`, `run_purity_guide_assignment`, resource params, etc.) is identical to `main.nf` — see [Command-Line Options](#command-line-options) below.
- Internally, `main_simple.nf` synthesizes a DRAGEN-compatible fastq-list CSV from the given FASTQ lists and hands it to the same shared engine (`workflows/pipseq_core.nf`) `main.nf` uses — everything downstream of subsample discovery (DRAGEN, concatenation, guide assignment, QC) behaves identically either way.
- Validated against `nextflow_schema_simple.json` (a separate schema from `main.nf`'s `nextflow_schema.json`, since the input params differ).

### Parameter validation

Required/typed params (presence, type, allowed range/pattern) are validated against `nextflow_schema.json` via the [`nf-schema`](https://nextflow-io.github.io/nf-schema/) plugin as soon as the pipeline starts — a missing, mistyped, or out-of-range param fails immediately with a clear message rather than partway through the run.

A few checks that can't be expressed in JSON Schema are enforced separately, right after schema validation:
- `RGTY` values in `--fastq_list` must be exactly `expression`, `feature`, or `hashing` (case-sensitive) — a typo fails immediately instead of silently producing an empty feature/hashing group.
- If `--fastq_list` has any `feature` rows, `--scrna_feature_barcode_reference` must be set (and likewise `--scrna_cell_hashing_reference` for `hashing` rows).
- `--min_valid_guides` must be `<= --max_valid_guides`.

These only check the parameters. Whether the *data* fits them (barcode list vs kit, which feature library belongs to which GEX library, whether the feature reads contain the reference's guides) is checked by the [pre-flight checks](#pre-flight-checks), which read the FASTQs.

### Command-Line Options

For `main.nf` (`main_simple.nf` shares everything here except `--fastq_list`, which it replaces with the FASTQ-list params described in [Simple single-subsample entrypoint](#simple-single-subsample-entrypoint)):

**Required:**
- `--num_input_cells`: Number of input cells (integer)
- `--fastq_list`: CSV file described above
- `--fastq_files`: All FASTQ files referenced by `--fastq_list`'s CSV. Not read by the pipeline itself -- it's what makes ICA localize those files onto the compute node (ICA has no way to know the CSV references them otherwise). Required because this pipeline currently only runs on ICA.
- `--supersample_id`: Supersample identifier
- `--supersample_basename`: Supersample basename for output organization
- `--min_valid_guides` / `--max_valid_guides`: Guide-count thresholds used for guide assignment QC (integers; `0` is a valid value for `--min_valid_guides`)
- `--ref_tar`: DRAGEN reference genome tar file
- `--annotation_file`: Gene annotation file (GTF/GFF) for DRAGEN
- `--qc_container`: Container image for QC processing

**Optional:**
- `--dragen_container`: Container image for DRAGEN execution (default: the official DRAGEN 4.6.2 release, `079623148045.dkr.ecr.us-east-1.amazonaws.com/cp-prod/eed63783-a801-4697-9863-7ee44799be67:latest`)
- `--run_crispat_guide_assignment`: Whether to run CRISPAT guide assignment (default: `false`)
- `--run_purity_guide_assignment`: Whether to run purity-based guide assignment (default: `true`)
- `--use_direct_capture_mode`: Whether to use DRAGEN direct-capture mode for feature barcodes (default: `true`)
- `--scrna_feature_barcode_reference`: Feature barcode reference CSV for DRAGEN (only needed if the fastq_list has `feature` rows). The pre-flight checks verify that the feature reads contain its guides.
- `--scrna_barcode_sequence_list`: Barcode sequence list file for DRAGEN (`--scrna-barcode-sequence-list`). Leave unset for production PIPseq kits, including M1 (DRAGEN then uses its built-in list); set it to the early-access list (`whitelist_ealr_crispr_20241217.txt`) for early-access T100 kits. The pre-flight checks verify this choice.
- `--run_preflight_checks`: Whether to run the [pre-flight checks](#pre-flight-checks) before DRAGEN (default: `true`)
- `--preflight_stop_on_problems`: Whether a pre-flight `FAIL` stops the run before DRAGEN (default: `true`); if `false`, the problems are only logged as a warning and DRAGEN runs with the inputs as given
- `--scrna_cell_hashing_reference`: Cell hashing reference CSV for DRAGEN (only needed if the fastq_list has `hashing` rows)
- `--additional_dragen_args`: Extra raw arguments appended to the DRAGEN command line
- `--guide_assignment_num_processes`: Number of processes for CRISPAT guide assignment (default: all available cores)
- `--concatenate_cpus` / `--concatenate_memory_gb`: Resources for the `CONCATENATE` process (defaults: `16` / `16`). Concatenation streams every subsample from disk in bounded blocks, so memory needs are a few GB independent of subsample size. What grows with the data is disk in the task work directory: the uncompressed temporary per-subsample `.h5ad` files plus the uncompressed concatenated copy each take about 8 bytes per non-zero count summed over all subsamples (about 35 GB each for 7 M1-sized subsamples of ~630M non-zeros), on top of the staged DRAGEN `.h5ad` inputs.
- `--dragen_scratch_tb`: Scratch disk space (TiB) allocated to the DRAGEN pod (default: `2`)
- `--dragen_machine_type`: ICA pod preset size for the DRAGEN job (default: `fpga2-medium`)
- `--cpu_generate_subsample_qc` / `--memory_gb_generate_subsample_qc`: Resources for the `GENERATE_SUBSAMPLE_QC` process (defaults: `8` / `32`)
- `--cpu_generate_supersample_qc` / `--memory_gb_generate_supersample_qc`: Resources for the `GENERATE_SUPERSAMPLE_QC` process (defaults: `8` / `32`)
- `--cpu_crispat_guide_assignment` / `--memory_gb_crispat_guide_assignment`: Resources for the `CRISPAT_GUIDE_ASSIGNMENT` process (defaults: `8` / `32`)
- `--cpu_purity_based_guide_assignment` / `--memory_gb_purity_based_guide_assignment`: Resources for the `PURITY_BASED_GUIDE_ASSIGNMENT` process (defaults: `8` / `32`)
- `--cpu_preflight_checks` / `--memory_gb_preflight_checks`: Resources for the `PREFLIGHT_CHECKS` process (defaults: `1` / `4`; it's single-threaded and needs ~400 MB for an M1 run's 16 libraries)
- `--outdir`: Output directory (default: `out`)
- `--help`: Show help message

## Output

Results are organized under `${params.outdir}/${params.supersample_basename}/`:

- **`preflight/`**: pre-flight check results (only if `--run_preflight_checks true`; published even when the checks stop the run), see [Pre-flight checks](#pre-flight-checks)
  - `preflight_check_results.tsv` — `PASS`/`FAIL`/`SKIPPED` per check, with notes
  - `preflight_check_metrics.tsv` — the metrics behind the results
  - `<supersample_id>.preflight.corrected_fastq_list.csv` — only for an unambiguous swap of feature libraries
- **`<subsample_id>/dragen_output/`**: raw DRAGEN outputs for that subsample (metrics CSV, barcode summary, filtered matrix/barcodes/features)
- **`<subsample_id>/logs/`**: DRAGEN logs for that subsample
- **`<subsample_id>/qc/`**: per-subsample QC files
  - `<subsample_id>.qc_metrics.tsv`
  - `<subsample_id>.qc_barcode_metrics.tsv`
- **`adata/`**: concatenated AnnData files (always produced, independent of guide assignment)
  - `<supersample_basename>.h5ad` — full concatenated dataset
  - `<supersample_basename>.crispr.h5ad` — CRISPR-features-only subset

  Both files store `X` as a gzip-compressed **CSR** (compressed sparse row, i.e. cell-major) `float32` matrix of raw counts, cells × features. Cells are indexed as `<barcode>_<subsample_id>` with the subsample recorded in `obs['subsample_id']` (for a single-subsample run the barcodes are left unsuffixed and no `subsample_id` column is added); `var` carries DRAGEN's `gene_ids` and `feature_types` columns. CSR is the layout scanpy's preprocessing functions expect and makes per-cell operations cheap; if you do heavy per-gene work on the full matrix, convert once with `adata.X = adata.X.tocsc()`. (Versions of this pipeline before the on-disk concatenation wrote CSC.)
- **`crispat_ga/`**: CRISPAT guide assignment outputs (only if `--run_crispat_guide_assignment true`)
  - `poisson_gauss/assignments.csv`
- **`purity_ga/`**: purity-based guide assignment output (only if `--run_purity_guide_assignment true`)
  - `<supersample_id>.purity_based_guide_assignments.csv`
- **`supersample_qc/`**: final supersample-level report
  - `<supersample_basename>.supersample_qc_metrics.tsv`
  - `<supersample_basename>.guide_assignment_distribution.png` (only if guide assignment ran)
- **`pipeline_info/`**: Nextflow reports (`timeline.html`, `report.html`, `trace.txt`, `dag.svg`)

A `README.txt` describing this layout is written directly into `${params.outdir}/${params.supersample_basename}/` when the run finishes successfully.

## Pre-flight checks

`PREFLIGHT_CHECKS` (`modules/preflight_checks.nf`) runs once per supersample, before any DRAGEN job, on the same fastq list DRAGEN gets. It runs two checks, each from the first ~200,000 reads of each library (a library is all the `expression` rows, or all the `feature` rows, of one `RGSM`; `hashing` rows are ignored). Together they take seconds of CPU.

| Check (`preflight_check`) | Script | What it checks |
|---|---|---|
| `barcode_sequence_list` | `bin/preflight_check_barcode_sequence_list.py` | From R1 reads: the barcode sequence list fits the kit, and each subsample's feature library comes from the same emulsion as its GEX library. |
| `feature_barcode_reference` | `bin/preflight_check_feature_barcode_reference.py` | From feature R2 reads: most reads contain one of the guides of `--scrna_feature_barcode_reference`. `SKIPPED` if that param isn't set. |

DRAGEN jobs start only after both checks have finished. If either one is `FAIL`, the run stops before DRAGEN (default), with the notes in the error message. With `--preflight_stop_on_problems false`, the same message is only logged as a warning and DRAGEN runs with the inputs as given. The pipeline **never applies a fix by itself**: it says what to change, and a person decides and re-launches.

### Outputs

Under `<outdir>/<supersample_basename>/preflight/`, published even when the checks stop the run:

- **`preflight_check_results.tsv`**: one row per check.

  | Column | Content |
  |---|---|
  | `supersample_id` | The supersample (same in every row) |
  | `preflight_check` | `barcode_sequence_list` or `feature_barcode_reference` |
  | `preflight_check_result` | `PASS`, `FAIL`, or `SKIPPED` (check not run) |
  | `preflight_check_notes` | For `FAIL`: what's wrong, one short text per problem, separated by ` \| `. For `PASS`: warnings that don't fail the check, if any. For `SKIPPED`: why. |

- **`preflight_check_metrics.tsv`**: the numbers behind the results, one value per row: `supersample_id`, `subsample_id` (empty for supersample-level metrics), `preflight_check`, `metric_name`, `metric_value`. The metrics of each check are listed below.
- **`<supersample_id>.preflight.corrected_fastq_list.csv`**: only for an unambiguous swap of feature libraries (see below).

### What to do when a check fails

| Note starts with | Do this |
|---|---|
| `Wrong barcode sequence list` | Set or unset `--scrna_barcode_sequence_list` as the note says: the early-access list (`whitelist_ealr_crispr_20241217.txt`) for early-access T100 kits, unset for production kits (incl. M1). |
| `Sublibrary swap` | The named corrected fastq list is your fastq list with each `feature` row's `RGSM` changed to the subsample whose GEX library it matches; nothing else changes. Check it against the lab's records, then use it as `--fastq_list`. |
| `GEX/feature library pairing` | No safe automatic fix: a subsample's feature library isn't in this run, several match, or the reads don't look like PIPseq R1 reads (e.g. R2 listed as R1). `pairing_verdict` and `best_feature_library` in the metrics show what matches what. |
| `No known barcode sequence list fits the reads` | Unknown kit or list, or not PIPseq reads. |
| `Subsample(s) ...` (feature reference) | The feature reads don't contain the reference's guides; the note says why (wrong target, wrong position, reference for another guide library, other orientation, not a guide library). Fix the reference or the fastq list. |
| `Malformed feature barcode reference` | Fix the reference CSV at the named lines. |

A swap usually means the sample sheet/LIMS is wrong, and a wrong list means the kit type was recorded wrongly; both are worth reporting back to the lab.

An input error stops the run regardless of `--preflight_stop_on_problems`, and then nothing is published: a FASTQ file that can't be read, a malformed barcode list, or a QC container without the barcode lists. Skip the checks entirely with `--run_preflight_checks false`.

### `barcode_sequence_list`

Two input mistakes have happened in practice, and DRAGEN gives no warning for either. It finishes successfully, guides map at a normal rate ("CRISPR tag mapping rate" ~0.8–0.9), but almost no feature reads land in called cells ("Fraction of feature reads in passing cells" ~0.001, "Median feature molecules per passing cell" 0):

- **Wrong barcode sequence list.** DRAGEN maps each feature-read barcode to a GEX cell barcode by position in the barcode sequence list. A list that doesn't match the kit puts every feature read into the wrong cell. Production PIPseq kits, including M1, need DRAGEN's built-in list (leave `--scrna_barcode_sequence_list` unset). Some T100 kits are early-access ("ealr") kits that need `whitelist_ealr_crispr_20241217.txt`. Example: a production-kit T100 run with the ealr list put 0.0018 of feature reads into cells; with the built-in list, 0.77.
- **Swapped GEX/feature libraries.** The feature library listed under a subsample comes from another emulsion (swapped tube, plate loaded the wrong way round, sample-sheet/LIMS mistake). Example: in one M1 sample, all 8 sublibraries had their feature libraries reversed within groups of four. Re-paired, 0.96 of feature reads landed in cells.

**How it works.** The cell barcode is four blocks (8/6/6/8 bp) behind a 0–3 bp stagger. GEX and feature R1 use different linkers (GEX `ATG`/`GAG`/`TCGAG`, feature `TAC`/`CTC`/`CAT`); a read counts as *barcoded* if the linkers are found. A feature read carries, in each block, the "mirror" entry of the barcode list (entry *n−1−i* instead of *i* in a block of *n* entries), which DRAGEN translates using the list it's given; the check does the same. Both known lists are always tried; they're baked into the QC container (see `docker/qc/barcode_lists/README.md`):

| Name | File | Entries per block | For |
|---|---|---|---|
| `production` | `pipseq_barcode_sequence.txt` (DRAGEN's built-in list) | 96/96/96/96 | production kits, incl. M1 |
| `ealr` | `whitelist_ealr_crispr_20241217.txt` | 96/96/96/80 | early-access T100 kits |

The ealr list is the production list reversed, with 16 block-4 entries removed, so every block-4 entry translates differently under the two lists. The configured list (the `--scrna_barcode_sequence_list` file, matched to a known list by content, or `production` if unset) is compared with the one the reads need:

- A list **fits** if, in every block of every library, ≥ 0.9 of barcoded reads have an entry in the list (≥ 0.98 when it's right).
- The **pairing score** of a (GEX, feature) library pair is the fraction of the feature library's translated reads whose barcode is among the GEX library's barcodes. A score ≥ 0.05 is a match: true pairs score ~0.2–0.8, unrelated pairs (or a true pair under the wrong list) ~0.000–0.004.
- Among the lists that fit, the one under which the most GEX libraries have a matching feature library is the one the reads need. Ties (or GEX-only runs) go to the list with fewer unused entries, then to the configured list.

Per subsample, `pairing_verdict` in the metrics is one of:

| `pairing_verdict` | Meaning |
|---|---|
| `PASS` | Its own feature library matches, and no other one does. |
| `SWAPPED` | Its own feature library doesn't match, but exactly one other one does (`best_feature_library`). |
| `MULTIPLE` | More than one feature library matches: pooled/mixed libraries, or the same feature FASTQs listed under several subsamples. |
| `NO_MATCH` | No feature library in this run matches. |
| `READ_STRUCTURE` | Fewer than half of its GEX or feature reads are barcoded (wrong read, e.g. R2 listed as R1, or not a PIPseq library). |
| `NO_FEATURE` | GEX-only subsample; nothing to check. |

The check `FAIL`s if the configured list isn't the one the reads need, if no list fits, or if any subsample's `pairing_verdict` isn't `PASS`/`NO_FEATURE`. When every non-`PASS` subsample is `SWAPPED` and the swaps form a one-to-one re-pairing, the corrected fastq list is written. Warnings on `PASS`: a best pairing score below 0.3 (a partial mix-up or very shallow input; expected for large T100 runs, ~0.25), and, in GEX-only runs, GEX reads that fit another list better (doesn't affect DRAGEN without feature libraries).

Metrics: supersample level `configured_barcode_sequence_list`, `detected_barcode_sequence_list` (the list the reads need, `production`/`ealr`; `NA` if none fits), `barcode_sequence_list_verdict` (`OK`, `WRONG_BARCODE_LIST`, `OTHER_LIST_FITS_BETTER`, `NO_LIST_FITS`), and per candidate list `list_fits_reads_<list>`, `list_unused_entries_<list>`, `list_matched_gex_libraries_<list>`. Per subsample: `gex_`/`feature_reads_sampled`, `_barcoded_fraction`, `_in_list_fraction`, `pairing_verdict`, `own_feature_library_score`, `best_feature_library`, `best_feature_library_score`.

### `feature_barcode_reference`

A feature barcode reference for another guide library, or with a wrong `target` or `position`, makes DRAGEN assign (almost) no feature reads to a guide, again without an error. The check finds guides the way DRAGEN does ("hook and grab"): in the read named by the `read` column (R2 in every reference so far), it looks for the `target` sequence (the hook, e.g. the guide scaffold). Where it's found, it takes the bases at `position` relative to the target's first base (negative = upstream), as many as `sequence` has (the grab), and looks them up among that target's `sequence`s. Matching is exact, so the fractions are a lower bound of what DRAGEN assigns. Correct references get a guide in 0.67–0.78 of reads; a reference for another guide library, 0.000.

A subsample's feature library fails if:

- **Wrong target**: the target's guides are in the reads, but mostly (≥ 50%) without the target next to them. The note shows the sequence the reads have there.
- **Wrong position, or another guide library**: a target found in ≥ 5% of reads has one of its guides at `position` in fewer than half of them. If the guides sit at one other offset, the note names it.
- **No target**: fewer than 25% of reads contain a target (reference for another construct, reference in the other orientation, or not a guide library, e.g. GEX FASTQs listed as `feature`).
- **Too few guides**: a guide is found in fewer than 25% of reads.
- **Too few reads**: fewer than 1,000 reads.

The first two are checked per target, so a dual-guide reference that is wrong for only one of its two targets fails, even though about half of the reads still match. Not caught: a target whose target sequence *and* guide sequences are both wrong. A `PASS` with guides in fewer than 50% of reads gets a warning. A malformed reference (missing column `id`/`read`/`target`/`position`/`sequence`, bad row, duplicate id, two ids for the same read/target/position/sequence) fails too. If the fastq list has no `feature` rows, the check is `SKIPPED`.

Metrics: supersample level `reference_rows`, `reference_targets`. Per subsample: `reads_sampled`, `target_found_fraction`, `guide_found_fraction`, `guides_detected`, `result`, and per target (suffix `_<target sequence>`) `target_found_fraction`, `guide_given_target_fraction`, `guide_without_target_fraction`.

### Limitations

The pairing check can only tell whether a feature library belongs to a GEX library that is **in the same run**; a feature library from a different run looks like `NO_MATCH`. Only the two known barcode lists can be recognized; a new kit type with a new list shows up as "No known barcode sequence list fits the reads" until the list is added to the QC container and `bin/preflight_check_barcode_sequence_list.py`. Both checks run at a fixed depth of 200,000 reads per library (`READS_PER_LIBRARY` in each script), which their thresholds are calibrated at (on two T100 runs, one production and one early-access kit, and several M1 samples); the scripts' docstrings have the reference values.

## CRISPR Guide Assignment

Guide assignment adds two independent steps on top of the concatenation that always happens, both consuming the same `<supersample_basename>.crispr.h5ad`. Each method can be enabled/disabled independently of the other; purity-based guide assignment is **enabled by default** (`--run_purity_guide_assignment true`), while CRISPAT is **disabled by default** (`--run_crispat_guide_assignment false`).

1. **Concatenate**: merge all subsamples and extract CRISPR Direct Capture features into `<supersample_basename>.crispr.h5ad` (`bin/concatenate_samples.py`) — this always runs.
2. **CRISPAT guide assignment**: run CRISPAT's Poisson-Gaussian mixture model on the CRISPR AnnData (`bin/run_crispat_guide_assignment.py`) — only if `--run_crispat_guide_assignment` is `true`. Feeds into the final supersample QC report.
3. **Purity-based guide assignment**: an independent, simpler heuristic (`bin/purity_based_guide_assignment.py`) — only if `--run_purity_guide_assignment` is `true`. Published on its own; not folded into the supersample QC report.
4. **Supersample report**: fold CRISPAT's guide assignment results into the final QC report (`bin/generate_supersample_qc.py`) — always runs, with or without guide assignment data.

Adjust which method(s) run with:
```bash
nextflow run main.nf ... --run_crispat_guide_assignment true                                         # also enable CRISPAT (on top of the default purity-based run)
nextflow run main.nf ... --run_purity_guide_assignment false                                          # disable purity-based only (default: no guide assignment at all)
nextflow run main.nf ... --run_crispat_guide_assignment true --run_purity_guide_assignment true       # enable both
nextflow run main.nf ... --run_purity_guide_assignment false --run_crispat_guide_assignment false     # disable both
```

### Purity-Based Guide Assignment

For each cell, `bin/purity_based_guide_assignment.py` looks at the CRISPR guide UMI counts and computes:
- `total_count`: sum of all guide counts for that cell
- `count_1st` / `count_2nd`: the highest and second-highest guide counts for that cell
- `purity_1st_vs_2nd`: `count_1st / (count_1st + count_2nd)`

A cell is assigned to its top guide (`gRNA`) only if `total_count > 10` **and** `purity_1st_vs_2nd > 0.75`; otherwise `gRNA` is left empty. Output columns: `cell, gRNA, purity_1st_vs_2nd, total_count, count_1st, count_2nd`.

## Resuming Failed Runs

Nextflow caches completed tasks. Resume a failed pipeline with `-resume`:
```bash
nextflow run main.nf ... -resume
```

## Troubleshooting

**Error**: `Pre-flight checks: FAIL` before any DRAGEN job
- **Solution**: The inputs don't match the reads (wrong barcode list, GEX/feature libraries paired wrongly, or a feature barcode reference that doesn't fit the feature reads). The message lists each problem; the results and metrics are in `<outdir>/<supersample_basename>/preflight/`. See [What to do when a check fails](#what-to-do-when-a-check-fails).

**Error**: `/opt/pipseq_barcode_lists/... not found in the QC container`
- **Solution**: The `qc_container` image predates the pre-flight checks. Rebuild it with the barcode lists (`docker/qc/barcode_lists/README.md`), or run with `--run_preflight_checks false`.

**Error**: `ModuleNotFoundError` / missing Python package inside a process
- **Solution**: The package needs to be added to `docker/qc/Dockerfile` (or `docker/qc/requirements.txt`) and the `qc_container` image rebuilt/pushed — pipeline processes run inside the container, not your local environment.

**Error**: CRISPR features extraction fails / no CRISPR features found
- **Solution**: Verify your `scrna_feature_barcode_reference` and fastq_list `feature` rows are correct, and that DRAGEN's features output actually contains a "CRISPR Direct Capture" feature type.

**Error**: Pipeline exits immediately with a parameter validation error
- **Solution**: Required/typed params are validated against `nextflow_schema.json` via the `nf-schema` plugin (see [Parameter validation](#parameter-validation)); a few additional business-logic checks (RGTY values, guide-count range) run right after. Check the exact list of required flags above.

**Out of memory / timeout**: Adjust resource allocations in `nextflow.config` for specific processes, e.g.:
  ```groovy
  process {
      withName: CRISPAT_GUIDE_ASSIGNMENT {
          memory = 64.GB
          time = 24.h
      }
  }
  ```

## Additional Resources

- [Nextflow Configuration Reference](https://www.nextflow.io/docs/latest/config.html)
- [Nextflow Container Documentation](https://www.nextflow.io/docs/latest/container.html)
- [CRISPAT Documentation](https://github.com/pinellolab/CRISPAT)
