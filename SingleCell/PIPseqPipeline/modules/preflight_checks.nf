/*
 * Pre-flight input checks (wraps bin/preflight_checks.py), run once per supersample before
 * DRAGEN_SCRNA. Reads ~200k R1 reads per (subsample, RGTY) library of the same fastq-list CSV
 * DRAGEN will get and checks
 *   1. that the barcode sequence list DRAGEN will use fits the kit (production vs early-access
 *      "ealr" T100 kits), and
 *   2. that each subsample's feature library comes from the same emulsion as its GEX library.
 * See README.md ("Pre-flight checks") for criteria and outcomes.
 *
 * The script exits 0 for any completed check: the verdict is in the JSON's `status`, which
 * workflows/pipseq_core.nf reads to decide whether DRAGEN may run. Exiting non-zero here would
 * keep Nextflow from publishing the report that explains the problem. Input/usage errors
 * (unreadable FASTQ, malformed barcode list, ...) still exit 1 and fail the task.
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
        // CSV, where the script looks for them (whatever paths the CSV itself uses)
        tuple val(meta), path(fastq_list), path(scrna_barcode_sequence_list), path(fastq_files)

    output:
        path "${meta.supersample_id}.preflight.json", emit: json
        path "${meta.supersample_id}.preflight_report.txt", emit: report
        path "${meta.supersample_id}.preflight_scores.tsv", emit: scores
        path "${meta.supersample_id}.preflight.corrected_fastq_list.csv", optional: true, emit: corrected_fastq_list
        // --barcodes name of the list the reads need ("production"/"ealr"); missing only if no list fits
        path "${meta.supersample_id}.preflight.detected_barcode_sequence_list_name.txt", optional: true, emit: detected_barcode_sequence_list_name

    script:
        def prefix = "${meta.supersample_id}.preflight"
        def lists_dir = '/opt/pipseq_barcode_lists'   // where docker/qc/Dockerfile puts the candidate lists
        // no --configured-list = DRAGEN's built-in (production) list
        def configured_arg = scrna_barcode_sequence_list.name != 'NO_BARCODE_SEQ_LIST'
            ? "--configured-list ${scrna_barcode_sequence_list}"
            : ""
        """
        set -euo pipefail
        for f in ${lists_dir}/pipseq_barcode_sequence.txt ${lists_dir}/whitelist_ealr_crispr_20241217.txt; do
            if [ ! -s "\$f" ]; then
                echo "ERROR: \$f not found in the QC container. Rebuild the QC container with the barcode lists" >&2
                echo "(see docker/qc/barcode_lists/README.md), or run with --run_preflight_checks false." >&2
                exit 1
            fi
        done

        # stdout (verdicts) and stderr (per-library QC lines) both go into the published report
        PYTHONUNBUFFERED=1 preflight_checks.py \\
            --barcodes production=${lists_dir}/pipseq_barcode_sequence.txt \\
                       ealr=${lists_dir}/whitelist_ealr_crispr_20241217.txt \\
            ${configured_arg} \\
            --fastq-list ${fastq_list} \\
            --out-prefix ${prefix} \\
            2>&1 | tee ${prefix}_report.txt
        """

    stub:
        def prefix = "${meta.supersample_id}.preflight"
        """
        echo "[STUB] Would run pre-flight checks on ${fastq_list} (configured barcode list: ${scrna_barcode_sequence_list.name})"
        echo '{"status": "PASS", "problems": [], "fixes": [], "barcode_list": {"verdict": "OK"}, "subsamples": {}}' > ${prefix}.json
        echo "status: PASS" > ${prefix}_report.txt
        echo "gex" > ${prefix}_scores.tsv
        echo "production" > ${prefix}.detected_barcode_sequence_list_name.txt
        """
}
