/*
 * Shared pipeline engine, called by both entrypoints (main.nf for --fastq_list-described
 * runs, main_simple.nf for flat-FASTQ single-subsample runs). Everything here is agnostic
 * to how `subsample_info` was built -- it only cares that it's a list of
 * [rgsm, feature_rgids, hashing_rgids, fastq_files] maps, one per subsample.
 */

include { PREFLIGHT_CHECKS } from '../modules/preflight_checks'
include { DRAGEN_SCRNA } from '../modules/dragen_scrna'
include { GENERATE_SUBSAMPLE_QC } from '../modules/generate_subsample_qc'
include { GENERATE_SUPERSAMPLE_QC } from '../modules/generate_supersample_qc'
include { CRISPAT_GUIDE_ASSIGNMENT } from '../modules/crispat_guide_assignment'
include { PURITY_BASED_GUIDE_ASSIGNMENT } from '../modules/purity_based_guide_assignment'
include { CONCATENATE } from '../modules/concatenate'

// Every param this file reads, declared here too so Nextflow doesn't warn about "access to
// undefined parameter" -- the entrypoint (main.nf / main_simple.nf) is what actually sets
// these; these declarations just mirror them for this included module's own scope.
//
// NOTE: params set via CLI/--params-file/nextflow_schema.json at session startup ARE shared
// across included modules like this one, but a plain runtime `params.x = ...` assignment made
// by an entrypoint script does NOT propagate across the include boundary -- Nextflow binds
// each script/module's own `params` view independently after session startup. That's why the
// fastq-list path is threaded through explicitly via `take:` below instead of `params.fastq_list`.
params.num_input_cells = null
params.ref_tar = null
params.annotation_file = null
params.supersample_id = null
params.supersample_basename = null
params.min_valid_guides = null
params.max_valid_guides = null
params.scrna_feature_barcode_reference = null
params.scrna_barcode_sequence_list = null
params.scrna_cell_hashing_reference = null
params.run_crispat_guide_assignment = false
params.run_purity_guide_assignment = true
params.outdir = "out"
params.use_direct_capture_mode = true
params.additional_dragen_args = null
params.run_preflight_checks = true
params.preflight_stop_on_problems = true

workflow PIPSEQ_CORE {
    take:
    subsample_info   // channel of maps: [rgsm, feature_rgids, hashing_rgids, fastq_files]
    fastq_list_path  // path to the fastq-list CSV DRAGEN itself reads via --fastq-list

    main:
    // --- Business-logic checks that can't be expressed in JSON Schema ---
    // (Entrypoint-specific checks -- e.g. RGTY validation, or FASTQ-list-length pairing --
    // are the caller's responsibility; these are the ones shared by every entrypoint.)

    if (params.min_valid_guides > params.max_valid_guides) {
        log.error "ERROR: --min_valid_guides (${params.min_valid_guides}) must be <= --max_valid_guides (${params.max_valid_guides})"
        exit 1
    }

    // --- Pre-flight checks (barcode list vs kit, GEX/feature pairing, feature barcode reference
    // vs feature reads), before any DRAGEN job ---
    // preflight_gate_ch emits once the checks are done and acceptable; DRAGEN's input channel is
    // combined with it below, so no DRAGEN job starts before that. On a problem with
    // --preflight_stop_on_problems true, checkPreflightResult() throws and the run stops here.
    if (params.run_preflight_checks) {
        log.info "Running pre-flight checks (barcode list vs kit, GEX/feature library pairing, feature barcode reference)..."
        preflight_input_ch = subsample_info
            .toList()
            .map { infos ->
                tuple(
                    [supersample_id: params.supersample_id],
                    file(fastq_list_path),
                    params.scrna_barcode_sequence_list ? file(params.scrna_barcode_sequence_list) : file('NO_BARCODE_SEQ_LIST'),
                    params.scrna_feature_barcode_reference ? file(params.scrna_feature_barcode_reference) : file('NO_FEATURE_BARCODE_REF'),
                    infos.collectMany { it.fastq_files }.unique()
                )
            }
        PREFLIGHT_CHECKS(preflight_input_ch)
        preflight_gate_ch = PREFLIGHT_CHECKS.out.results.map { results -> checkPreflightResult(results); true }
    } else {
        log.warn "Pre-flight checks disabled (--run_preflight_checks false): barcode list, GEX/feature pairing and feature barcode reference are NOT checked."
        preflight_gate_ch = Channel.value(true)
    }

    log.info "Running DRAGEN scRNA for each subsample..."

    // Prepare DRAGEN inputs. Nextflow path inputs can't be cleanly optional, so a 'NO_*'
    // placeholder filename stands in for "not provided" -- DRAGEN_SCRNA and its stub check
    // `.name != 'NO_*'` to tell a real reference apart from this placeholder.
    dragen_input_ch = subsample_info.combine(preflight_gate_ch).map { info, _preflight_ok ->
        tuple(
            [
                subsample_id: info.rgsm,
                feature_barcode_groups: info.feature_rgids,
                hto_barcode_groups: info.hashing_rgids,
                use_direct_capture_mode: params.use_direct_capture_mode,
                additional_dragen_args: params.additional_dragen_args ?: ''
            ],
            file(params.ref_tar),
            file(fastq_list_path),
            file(params.annotation_file),
            params.scrna_feature_barcode_reference ? file(params.scrna_feature_barcode_reference) : file('NO_FEATURE_BARCODE_REF'),
            params.scrna_barcode_sequence_list ? file(params.scrna_barcode_sequence_list) : file('NO_BARCODE_SEQ_LIST'),
            params.scrna_cell_hashing_reference ? file(params.scrna_cell_hashing_reference) : file('NO_CELL_HASHING_REF'),
            info.fastq_files
        )
    }

    // Run DRAGEN
    DRAGEN_SCRNA(dragen_input_ch)

    // Rejoin DRAGEN's named per-file-type outputs by subsample_id. Each of these channels
    // already carries (subsample_id, file) pairs (see modules/dragen_scrna.nf), so this
    // replaces the previous approach of flattening the whole output glob and re-deriving
    // subsample_id/file-type from filenames.
    all_subsamples = DRAGEN_SCRNA.out.metrics
        .join(DRAGEN_SCRNA.out.barcode_summary)
        .join(DRAGEN_SCRNA.out.matrix)
        .join(DRAGEN_SCRNA.out.barcodes)
        .join(DRAGEN_SCRNA.out.features)
        .join(DRAGEN_SCRNA.out.h5ad)
        .map { subsample_id, metrics, barcode_summary, matrix, barcodes, features, h5ad ->
            [
                subsample_id: subsample_id,
                metrics: metrics,
                barcode_summary: barcode_summary,
                matrix: matrix,
                barcodes: barcodes,
                features: features,
                h5ad: h5ad
            ]
        }

    // Generate per-subsample QC reports
    qc_input_ch = all_subsamples.map { s ->
        tuple(
            [
                subsample_id: s.subsample_id,
                supersample_id: params.supersample_id,
                num_input_cells: params.num_input_cells
            ],
            s.metrics,
            s.barcode_summary
        )
    }

    GENERATE_SUBSAMPLE_QC(qc_input_ch)

    log.info "Concatenating subsamples into supersample AnnData..."

    // Collect all subsample data for concatenation. Counts are streamed from DRAGEN's h5ad;
    // the .mtx.gz is only used to cross-check it, barcodes/features to build obs/var.
    // Sorted by subsample ID: a plain toList() follows DRAGEN completion order, which varies
    // between runs, so the concatenated cells (and subsample_id categories) would be ordered
    // differently every time.
    concatenate_input_ch = all_subsamples
        .toSortedList { a, b -> a.subsample_id <=> b.subsample_id }
        .map { subsamples ->
            tuple(
                subsamples.collect { it.h5ad },
                subsamples.collect { it.matrix },
                subsamples.collect { it.barcodes },
                subsamples.collect { it.features },
                subsamples.collect { it.subsample_id }
            )
        }

    CONCATENATE(concatenate_input_ch)

    // Both methods run independently on the same concatenated CRISPR AnnData, are each
    // independently toggleable, and both feed into GENERATE_SUPERSAMPLE_QC below (as separate
    // N4 metrics); the purity-based assignments are also published on their own (see purity_ga/).
    if (params.run_crispat_guide_assignment) {
        log.info "Running CRISPAT guide assignment..."
        CRISPAT_GUIDE_ASSIGNMENT(CONCATENATE.out.concatenated_crispr_adata)
        crispat_guide_assignments_ch = CRISPAT_GUIDE_ASSIGNMENT.out.guide_assignments
    } else {
        // Use placeholder for guide assignments -- see the NO_* placeholder note above. Needs a
        // name distinct from purity's placeholder below: if both are ever NO_FILE at once (i.e.
        // both methods disabled), GENERATE_SUPERSAMPLE_QC would otherwise get two same-named
        // 'NO_FILE' path inputs in the same task, which Nextflow rejects as a file name collision.
        crispat_guide_assignments_ch = Channel.of(file('NO_CRISPAT_FILE'))
    }

    if (params.run_purity_guide_assignment) {
        log.info "Running purity-based guide assignment..."
        PURITY_BASED_GUIDE_ASSIGNMENT(CONCATENATE.out.concatenated_crispr_adata)
        purity_guide_assignments_ch = PURITY_BASED_GUIDE_ASSIGNMENT.out.guide_assignments
    } else {
        purity_guide_assignments_ch = Channel.of(file('NO_PURITY_FILE'))
    }

    // Generate supersample QC (always runs)
    supersample_qc_input = GENERATE_SUBSAMPLE_QC.out.qc_metrics
        .collect()
        .map { qc_metrics_list -> [qc_metrics_list] }  // Wrap list in tuple to preserve it
        .combine(crispat_guide_assignments_ch)
        .combine(purity_guide_assignments_ch)
        .map { qc_metrics_list, guide_assignments, purity_guide_assignments ->
            // qc_metrics_list is the collected list of qc files
            // guide_assignments / purity_guide_assignments are the guide assignment files (or their NO_*_FILE sentinel)
            tuple(
                [
                    num_input_cells: params.num_input_cells,
                    supersample_basename: params.supersample_basename,
                    supersample_id: params.supersample_id,
                    min_valid_guides: params.min_valid_guides,
                    max_valid_guides: params.max_valid_guides
                ],
                qc_metrics_list,
                guide_assignments,
                purity_guide_assignments
            )
        }

    GENERATE_SUPERSAMPLE_QC(supersample_qc_input)
}

// Reads PREFLIGHT_CHECKS' preflight_check_results.tsv (one row per check; see README.md,
// "Pre-flight checks") and decides whether DRAGEN may run. No FAIL: log (with any warnings from
// the notes) and continue. A FAIL: stop the run (error) with each failed check's notes, or, with
// --preflight_stop_on_problems false, log them as a warning and continue with the inputs as
// configured. The fixes are never applied automatically.
def checkPreflightResult(results_tsv) {
    def lines = results_tsv.readLines()
    def header = lines[0].split('\t', -1) as List
    def rows = lines.drop(1).findAll { it }.collect { line ->
        [header, line.split('\t', -1) as List].transpose().collectEntries()
    }
    def report_dir = "${params.outdir}/${params.supersample_basename}/preflight/"
    def failed = rows.findAll { it.preflight_check_result == 'FAIL' }
    if (!failed) {
        def notes = rows.findAll { it.preflight_check_result == 'PASS' && it.preflight_check_notes }
            .collectMany { row -> row.preflight_check_notes.split(' \\| ').collect { "${row.preflight_check}: ${it}" } }
        def skipped = rows.findAll { it.preflight_check_result == 'SKIPPED' }.collect { it.preflight_check }
        def pass_message = ["Pre-flight checks: PASS" + (skipped ? " (skipped: ${skipped.join(', ')})" : "")]
        pass_message += notes.collect { "  warning: ${it}" }
        if (notes) pass_message << "  See ${report_dir}"
        log.info pass_message.join('\n')
        return
    }
    def message = ["Pre-flight checks: FAIL"]
    // a check's notes hold one text per problem, separated by ' | ': one line each
    message += failed.collectMany { row -> row.preflight_check_notes.split(' \\| ').collect { "  ${row.preflight_check}: ${it}" } }
    message << "  Details: ${report_dir}preflight_check_metrics.tsv"
    if (params.preflight_stop_on_problems) {
        message << "  Stopping before DRAGEN. Fix the inputs and re-run, or re-run with --preflight_stop_on_problems false to run DRAGEN with the inputs as configured anyway."
        error(message.join('\n'))
    }
    message << "  Continuing anyway (--preflight_stop_on_problems false): DRAGEN runs with the inputs as configured."
    log.warn message.join('\n')
}

// Write a short manifest describing the output layout. Called from each entrypoint's own
// `workflow.onComplete` block (onComplete is a session-level hook tied to the launched
// script, so it can't live inside this included named workflow itself).
def writeOutputManifest() {
    def manifest = file("${params.outdir}/${params.supersample_basename}/README.txt")
    manifest.text = """
        Output layout for supersample '${params.supersample_id}' (${params.supersample_basename}):

          preflight/                      Pre-flight check results (preflight_check_results.tsv:
                                           PASS/FAIL/SKIPPED per check, with notes) and metrics
                                           (preflight_check_metrics.tsv), plus a corrected fastq
                                           list if feature libraries were swapped; only if
                                           --run_preflight_checks true
          <subsample_id>/dragen_output/  Raw DRAGEN scRNA outputs for that subsample (metrics, barcode
                                           summary, filtered matrix/barcodes/features, and any other files
                                           DRAGEN produced for it)
          <subsample_id>/logs/            DRAGEN logs for that subsample
          <subsample_id>/qc/              Per-subsample QC metrics (qc_metrics.tsv, qc_barcode_metrics.tsv)
          adata/                          Concatenated supersample AnnData (<basename>.h5ad) and CRISPR-
                                           features-only subset (<basename>.crispr.h5ad) -- always produced
          crispat_ga/                     CRISPAT guide assignment output (only if --run_crispat_guide_assignment true)
          purity_ga/                      Purity-based guide assignment output (only if --run_purity_guide_assignment true)
          supersample_qc/                 Final supersample-level QC report, and (if guide assignment ran)
                                           the guide-assignment distribution plot
          pipeline_info/                  Nextflow execution reports (timeline, report, trace, DAG)

        See README.md in the pipeline repository for parameter and output details.
        """.stripIndent()
}
