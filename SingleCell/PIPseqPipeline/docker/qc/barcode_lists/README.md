# PIPseq barcode sequence lists (QC container build input, not in git)

The `PREFLIGHT_CHECKS` process (`bin/preflight_check_barcode_sequence_list.py`) compares the reads against both known
PIPseq barcode sequence lists, which are baked into the QC container at `/opt/pipseq_barcode_lists/`.
They're vendor files and this repository is public, so they're **not committed** (everything in
this folder except this README and `.gitignore` is ignored). Before building the QC container
(`docker/build_and_push.sh`), put these two files here, with exactly these names:

| File | md5 | Where to get it |
|---|---|---|
| `pipseq_barcode_sequence.txt` | `cb16bd781b8b3759995099b0c3951d21` | DRAGEN's built-in production list: `/opt/edico/resources/single_cell/pipseq_barcode_sequence.txt` inside the DRAGEN container (the list DRAGEN uses when `--scrna-barcode-sequence-list` isn't given) |
| `whitelist_ealr_crispr_20241217.txt` | `dd93afa3bdb27724540c0b6900a6beb2` | The early-access T100 ("ealr") list, as provided by Fluent/Illumina (the same file passed as `--scrna_barcode_sequence_list` for early-access kits) |

`docker/qc/Dockerfile` checks both md5s, so the build fails if either file is missing or differs.
`build_and_push.sh` checks them up front, before logging in to ECR.
