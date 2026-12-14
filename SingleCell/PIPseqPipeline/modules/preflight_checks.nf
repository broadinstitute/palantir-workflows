/*
 * Pre-flight input checks, run once per supersample before DRAGEN_SCRNA on the same fastq-list
 * CSV DRAGEN will get. Two scripts, one per check:
 *   - barcode_sequence_list (bin/preflight_check_barcode_sequence_list.py) reads ~200k R1 reads
 *     per (subsample, RGTY) library and checks
 *       1. that the barcode sequence list DRAGEN will use fits the kit (production vs
 *          early-access "ealr" T100 kits), and
 *       2. that each subsample's feature library comes from the same emulsion as its GEX library.
 *   - feature_barcode_reference (bin/preflight_check_feature_barcode_reference.py; SKIPPED unless
 *     --scrna_feature_barcode_reference is set) reads ~200k reads per feature library (R2, or
 *     whichever read the reference names) and checks that most of them contain one of the
 *     reference's guides, found the way DRAGEN does it (hook: the `target` column; grab: the
 *     `sequence` column at `position`).
 * See README.md ("Pre-flight checks") for criteria and outcomes.
 *
 * Each script writes one results row and its metrics rows; they're merged here into
 *   preflight_check_results.tsv  supersample_id, preflight_check, preflight_check_result
 *                                (PASS/FAIL/SKIPPED), preflight_check_notes
 *   preflight_check_metrics.tsv  supersample_id, subsample_id, preflight_check, metric_name,
 *                                metric_value
 * plus <supersample_id>.preflight.corrected_fastq_list.csv for an unambiguous swap of feature
 * libraries. workflows/pipseq_core.nf reads preflight_check_results.tsv to decide whether DRAGEN
 * may run. The scripts exit 0 for any completed check, FAIL included: exiting non-zero would keep
 * Nextflow from publishing the files that explain the problem. Input/usage errors (unreadable
 * FASTQ, malformed barcode list, ...) still exit 1 and fail the task.
 *
 * The two candidate barcode lists are baked into the QC container (docker/qc/barcode_lists/).
 */

process PREFLIGHT_CHECKS {
    tag "${meta.supersample_id}"
    publishDir "${params.outdir}/${params.supersample_basename}/preflight", mode: 'copy'
    container "${params.qc_container}"
    cpus params.cpu_preflight_checks
    memory "${params.memory_gb_preflight_checks}.GB"

    input:
        // meta: [supersample_id]
        // fastq_files: every FASTQ referenced by the fastq list, staged by basename next to the
        // CSV, where the scripts look for them (whatever paths the CSV itself uses)
        // scrna_feature_barcode_reference: the --scrna_feature_barcode_reference file, or a
        // NO_FEATURE_BARCODE_REF placeholder (then that check is SKIPPED)
        tuple val(meta), path(fastq_list), path(scrna_barcode_sequence_list), path(scrna_feature_barcode_reference), path(fastq_files)

    output:
        path "preflight_check_results.tsv", emit: results
        path "preflight_check_metrics.tsv", emit: metrics
        path "${meta.supersample_id}.preflight.corrected_fastq_list.csv", optional: true, emit: corrected_fastq_list

    script:
        def id = meta.supersample_id
        def lists_dir = '/opt/pipseq_barcode_lists'   // where docker/qc/Dockerfile puts the candidate lists
        // no --configured-list = DRAGEN's built-in (production) list
        def configured_arg = scrna_barcode_sequence_list.name != 'NO_BARCODE_SEQ_LIST'
            ? "--configured-list ${scrna_barcode_sequence_list}"
            : ""
        def feature_reference_check = scrna_feature_barcode_reference.name != 'NO_FEATURE_BARCODE_REF'
            ? """
        preflight_check_feature_barcode_reference.py \\
            --supersample-id ${id} \\
            --reference ${scrna_feature_barcode_reference} \\
            --fastq-list ${fastq_list} \\
            --out-prefix feature_barcode_reference
        """
            : """
        printf 'supersample_id\\tpreflight_check\\tpreflight_check_result\\tpreflight_check_notes\\n%s\\tfeature_barcode_reference\\tSKIPPED\\tNo --scrna_feature_barcode_reference given\\n' '${id}' \\
            > feature_barcode_reference.results.tsv
        printf 'supersample_id\\tsubsample_id\\tpreflight_check\\tmetric_name\\tmetric_value\\n' > feature_barcode_reference.metrics.tsv
        """
        """
        set -euo pipefail
        for f in ${lists_dir}/pipseq_barcode_sequence.txt ${lists_dir}/whitelist_ealr_crispr_20241217.txt; do
            if [ ! -s "\$f" ]; then
                echo "ERROR: \$f not found in the QC container. Rebuild the QC container with the barcode lists" >&2
                echo "(see docker/qc/barcode_lists/README.md), or run with --run_preflight_checks false." >&2
                exit 1
            fi
        done

        # the out-prefix makes the corrected fastq list <id>.preflight.corrected_fastq_list.csv
        preflight_check_barcode_sequence_list.py \\
            --supersample-id ${id} \\
            --barcodes production=${lists_dir}/pipseq_barcode_sequence.txt \\
                       ealr=${lists_dir}/whitelist_ealr_crispr_20241217.txt \\
            ${configured_arg} \\
            --fastq-list ${fastq_list} \\
            --out-prefix ${id}.preflight
        ${feature_reference_check}

        # one header, then each check's rows
        for kind in results metrics; do
            { cat ${id}.preflight.\$kind.tsv; tail -n +2 feature_barcode_reference.\$kind.tsv; } > preflight_check_\$kind.tsv
        done
        """

    stub:
        def id = meta.supersample_id
        def feature_result = scrna_feature_barcode_reference.name != 'NO_FEATURE_BARCODE_REF'
            ? "PASS\\t" : "SKIPPED\\tNo --scrna_feature_barcode_reference given"
        """
        echo "[STUB] Would run pre-flight checks on ${fastq_list} (configured barcode list: ${scrna_barcode_sequence_list.name}, feature barcode reference: ${scrna_feature_barcode_reference.name})"
        printf 'supersample_id\\tpreflight_check\\tpreflight_check_result\\tpreflight_check_notes\\n${id}\\tbarcode_sequence_list\\tPASS\\t\\n${id}\\tfeature_barcode_reference\\t${feature_result}\\n' > preflight_check_results.tsv
        printf 'supersample_id\\tsubsample_id\\tpreflight_check\\tmetric_name\\tmetric_value\\n${id}\\t\\tbarcode_sequence_list\\tdetected_barcode_sequence_list\\tproduction\\n' > preflight_check_metrics.tsv
        """
}
