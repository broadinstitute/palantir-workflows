#!/usr/bin/env python3
"""preflight_check_barcode_sequence_list.py: check PIPseq runs with feature (CRISPR/guide)
libraries from raw R1 reads, before DRAGEN runs. Two checks:

  1. BARCODE LIST: does the barcode sequence list DRAGEN will use match the kit? (production kits
     need DRAGEN's built-in list, early-access T100 kits need the "ealr" list)
  2. PAIRING: is each feature library paired with the GEX library from the same emulsion?

Python 3.8+, standard library only. Run with `python3 -I` when running it by hand next to
untrusted FASTQs. In the PIPseq pipeline this runs as the PREFLIGHT_CHECKS process
(modules/preflight_checks.nf), before DRAGEN_SCRNA; see "INTEGRATION" below and README.md.
(Originally dragen_pre_flight_checks.py, which grew out of tools/pipseq_feature_match.py; then
preflight_checks.py. The same process also runs preflight_check_feature_barcode_reference.py.)

==================================================================================================
WHY THIS EXISTS
==================================================================================================
Both failures look the same in DRAGEN's output. DRAGEN exits successfully, guides map at a normal
rate ("CRISPR tag mapping rate" ~0.8-0.9), but almost no feature reads land in called cells:
"Fraction of feature reads in passing cells" ~0.001-0.002, "Median feature molecules per passing
cell" 0. Nothing in the output says why, and the two need different fixes:

  * Wrong barcode list. DRAGEN translates feature barcodes to GEX barcodes using the order of
    entries in the barcode sequence list (see BACKGROUND). A list that doesn't match the kit puts
    every feature read in the wrong cell.
    Real case: run A, a production-kit T100 run (2026-08). The same inputs, run twice:
        --scrna-barcode-sequence-list whitelist_ealr_crispr_20241217.txt -> 0.0018 feature reads in cells
        DRAGEN default list (no argument)                                -> 0.7696
    The opposite also happens. Early-access kits (e.g. run B, an early-access T100 run) need the ealr
    list; with the default list they would fail the same way. (Shown here from reads; their DRAGEN
    run used ealr and worked.)
    Fix: pass the right list as --scrna-barcode-sequence-list.
  * Wrong pairing. The feature library comes from another emulsion (swapped tube, plate loaded in
    the wrong orientation, sample-sheet/LIMS mistake).
    Real case: run C, an M1 sample (2026-09). In all 8 sublibraries the feature rows were
    reversed within groups of four (GEX A-D paired with feature D-A, E-H with H-E). DRAGEN confirmed
    the swap (re-paired: 0.964 of feature reads in cells).
    Fix: re-pair the FASTQ list.

This script reads ~200k R1 reads per library (seconds of CPU), says which barcode list the reads
need and which feature library belongs to each GEX library, and can write the fixed inputs
(corrected FASTQ list) when the fix is unambiguous.

==================================================================================================
BACKGROUND: PIPseq READ 1 LAYOUT AND THE FEATURE->GEX BARCODE TRANSLATION
==================================================================================================
The cell (bead) barcode is four blocks: B1 (8 bp), B2 (6 bp), B3 (6 bp), B4 (8 bp). Each block's
sequence comes from that block's section of the barcode list. R1 starts with a 0-3 bp stagger. GEX
and feature R1 use different linkers between the blocks:

    GEX R1:      [stagger 0-3][B1 8] ATG [B2 6] GAG [B3 6] TCGAG [B4 8] [UMI ...]
    feature R1:  [stagger 0-3][B1 8] TAC [B2 6] CTC [B3 6] CAT   [B4 8] GATAA...

(Offsets from the start of the barcode with stagger s: GEX B1 s+0, ATG s+8, B2 s+11, GAG s+17,
B3 s+20, TCGAG s+26, B4 s+31. Feature: same up to B3, then CAT s+26, B4 s+29. These match
DRAGEN's `--scrna-barcode-position 0_7+11_16+20_25+31_38` for GEX.)

The feature R1 does NOT carry the cell's GEX barcode. Each block holds the "mirror" entry: if a
block of the list has n entries and the GEX barcode uses entry i, the feature read shows entry
n-1-i (first <-> last, second <-> second-to-last, ...). The mapping is its own inverse. DRAGEN
applies it internally, using whichever list it was given, when it assigns feature reads to cells.
This script applies the same translation, then looks the translated barcodes up among the
barcodes seen in GEX reads.

The two known lists (both: four sections, each a header line starting with '#' such as '#-Block1',
then one sequence per line):

  name        file                                   blocks         md5
  production  pipseq_barcode_sequence.txt            96/96/96/96    cb16bd781b8b3759995099b0c3951d21
              (DRAGEN built-in: /opt/edico/resources/single_cell/pipseq_barcode_sequence.txt;
               used when --scrna-barcode-sequence-list is not given)
  ealr        whitelist_ealr_crispr_20241217.txt     96/96/96/80    dd93afa3bdb27724540c0b6900a6beb2
              (early-access T100 kits)

The ealr list is the production list in REVERSE order with 16 block-4 entries missing (production
block-4 indices 10, 17, 24, 27, 31, 33, 48, 63, 66, 68, 70, 81, 82, 90, 93, 95; 0-based). Reversing
a block keeps its mirror pairs, so blocks 1-3 translate identically under both lists. Block 4 is
mirrored within 80 entries instead of 96, so EVERY block-4 entry translates differently. That is
the whole difference between the kits as far as DRAGEN is concerned:
  * production kit: beads use all 96 block-4 entries; block 4 pairs by the production mirror.
  * early-access kit: beads use only the 80 ealr block-4 entries; block 4 pairs by the ealr mirror.

Validation from reads (block-4 feature->GEX mapping learned without any list: translate blocks 1-3,
then for each feature block-4 entry take the GEX block-4 entry that most often completes a GEX
barcode with the same B1-B3):
  * Run A (production kit): all 96 entries used; learned map = production mirror 96/96, ealr 0.
  * Run B (early-access kit): 80 entries used; learned map = ealr mirror 80/80, production 0.
  * Run C (production kit): the full 4 x 96 map learned from ~8,300 cells of a
    confirmed pair equals the production mirror (99.2% of cell pairs consistent).
Blocks may have any length; the mirror is always i <-> n-1-i within a block.

==================================================================================================
WHAT THE SCRIPT COMPUTES
==================================================================================================
Libraries: one per (RGSM, RGTY) of the fastq list (all lanes/wells of that subsample and type
pooled). For each library it reads up to 200,000 R1 reads (READS_PER_LIBRARY), split evenly across
the library's R1 files (.gz or plain). A read is "barcoded" if the linkers sit at some stagger 0-3.
Reads are scanned ONCE; every candidate list is then evaluated on the same barcodes.

Per candidate list (--barcodes; production and ealr):
  * Block fit: for each library and block, the fraction of barcoded reads whose entry is in the
    list. >= 0.98 when the list fits. A production-kit library under the ealr list drops to
    ~0.81-0.83 in block 4 (the 16 missing entries carry ~1/6 of reads). Below 0.9 in any block of
    any library = the list doesn't fit the reads.
  * Unused entries: list entries that get < 10% of a uniform share of their block's reads, pooled
    over all libraries (needs >= 50 reads per entry on average; otherwise not judged). An
    early-access kit under the production list leaves exactly the 16 entries above unused. Under
    the right list this is 0.
  * Pairing scores: GEX library -> set G of in-list barcodes; feature library -> in-list barcodes
    translated with this list's mirror, counted per read.
        score(GEX g, feature f) = fraction of f's translated reads whose barcode is in G_g.
    NaN if f has < 1000 translated reads or G_g is empty (NaN never counts as a match; NA in
    the metrics). score >= 0.05 (MIN_SCORE) is a match.
  * matched = number of GEX libraries with at least one matching feature library (whatever the
    declared pairing, so a swap still counts as evidence for the list).

Choosing the list (barcode_list.selected):
  1. Only lists that fit the reads (block fit) are eligible. None -> NO_LIST_FITS.
  2. If there are feature libraries: the list with the most matched GEX libraries wins. This is the
     decisive test, because it is exactly what DRAGEN will do with the list.
  3. Ties (or no feature libraries): fewer unused entries wins (identifies early-access kits from
     GEX reads alone); then the configured list; then --barcodes order.

Score reference values (200k R1 reads per library, correct list):
    same emulsion, production-kit M1 samples, 80-190k cells/sublibrary        0.51 - 0.83
    same emulsion, T100 run A (4 GEX wells pooled, 1 feature library)          0.39
    same emulsion, T100 run B (~170k cells, 4 GEX wells pooled)                0.25 (LOW)
    partly affected sublibrary, cause unknown (DRAGEN: 0.25 in cells)          0.21
    different emulsion, or right pair under the WRONG list (background)        0.000 - 0.004
  The score scales with how many of the cells the GEX sample covers: more GEX reads or fewer cells
  give a higher score. That's why the threshold sits far below the true-pair range and far above
  background (chance barcode collisions, ~ GEX barcodes sampled / 96^4). Run A vs reads per
  library:
      100k 0.25 | 200k 0.39 | 400k 0.56 | 800k 0.71 | 1.6M 0.80     (background stays ~0.001)
  200k separates true pairs from background clearly. Raising READS_PER_LIBRARY to 1M would cost a
  few seconds for a T100 run and get rid of its low-score warnings (memory grows with libraries x
  reads).

==================================================================================================
VERDICTS
==================================================================================================
Barcode list (metric barcode_sequence_list_verdict):
    OK                      the configured list is the selected one.
    WRONG_BARCODE_LIST      the reads need another list (metric detected_barcode_sequence_list).
                            FAIL; the notes say which list to give DRAGEN.
    OTHER_LIST_FITS_BETTER  no feature libraries, and another list fits the reads better (e.g. GEX
                            from an early-access kit under the production list). Informational
                            only: the list only matters for translating feature barcodes.
    NO_LIST_FITS            no candidate list fits the reads (unknown kit/list, or not PIPseq
                            reads). FAIL.

Per subsample (metric pairing_verdict, under the selected list; subsamples with a GEX library):
    PASS      its own feature library scores >= 0.05, and no other feature library does.
    SWAPPED   its own feature library scores < 0.05, but exactly one other feature library
              scores >= 0.05 (metric best_feature_library: the RGSM that feature library is
              listed under).
    MULTIPLE  more than one feature library scores >= 0.05 (pooled or mixed libraries; or the
              same feature FASTQs listed under several subsamples).
    NO_MATCH  no feature library scores >= 0.05. The right one isn't in this run. (A wrong
              barcode list also causes this, but the list check catches that first.)
    READ_STRUCTURE  library QC failed for its GEX or feature library (checked before the above):
              fewer than 0.5 of reads barcoded (wrong read, e.g. R2 given as R1, or not a PIPseq
              library), or the selected list doesn't fit a block (only if NO_LIST_FITS). The
              notes say which.
    NO_FEATURE  GEX-only subsample; not checked.
    low score  PASS/SWAPPED with best score < 0.3 (WARN_SCORE), a warning in the notes: possibly a partial mix-up or very
              shallow input; worth a look, not fatal. Expected for big T100 runs at 200k reads
              (run B: 0.25).

==================================================================================================
RESULT
==================================================================================================
    PASS   ready to run as configured. Low pairing scores and OTHER_LIST_FITS_BETTER don't fail
           the check; they're written as warnings into the notes.
    FAIL   anything else: WRONG_BARCODE_LIST, NO_LIST_FITS, or any checked subsample that isn't
           PASS. The notes say what's wrong, in one short text per problem ("Wrong barcode
           sequence list: ...", "Sublibrary swap: see preflight/<file>", "GEX/feature library
           pairing: Subsample X: ...").
The exit code doesn't depend on the result: 0 when the check completed, 1 on an input error
(missing/unreadable file, bad list format, no GEX libraries).

PREFIX.corrected_fastq_list.csv is written only for an unambiguous swap: every checked subsample
is PASS/SWAPPED, at least one is SWAPPED, the pairing is one-to-one, and some list fits the reads.
It's the fastq list with each feature row's RGSM set to the subsample of the GEX library it
matches. Nothing else changes: same columns, order and line endings. (A wrong list may be
reported at the same time; that fix is in the notes.)
A swap or a wrong list is still worth reporting to the lab: a swap usually means the sample
sheet/LIMS is wrong; a wrong list means the kit type was recorded wrongly.

==================================================================================================
USAGE
==================================================================================================
     python3 -I preflight_check_barcode_sequence_list.py --supersample-id ID \\
         --barcodes production=pipseq_barcode_sequence.txt ealr=whitelist_ealr_crispr_20241217.txt \\
         [--configured-list my_list.txt] \\
         --fastq-list fastq_list.csv \\
         --out-prefix ID.preflight

--barcodes: the candidate lists as NAME=PATH; must include `production` (DRAGEN's built-in list).
--configured-list: the list file the run will pass to DRAGEN as --scrna-barcode-sequence-list;
  omit it if DRAGEN will use its built-in list (then `production` is the configured list). The
  file is matched by content against --barcodes, so a renamed copy of the ealr list counts as
  "ealr"; a file matching neither is added as one more candidate, named after its file.
--fastq-list: a DRAGEN fastq-list CSV (the PIPseq pipeline's `--fastq_list`; columns RGID, RGSM,
  RGTY, Read1File[, Read2File, ...]; RGTY expression|feature|hashing, case-insensitive). Hashing
  rows are ignored, as are rows with an empty RGSM, RGTY or Read1File, like the pipeline does.
  Read1File paths are resolved as given, then relative to the CSV's directory, then by basename
  in the CSV's directory (ICA/Nextflow stage files by basename, next to the CSV).
One GEX + one feature library (T100) works the same way: a 1x1 matrix. Several GEX wells of one
sample sharing one feature library: put them under one RGSM.

==================================================================================================
OUTPUTS
==================================================================================================
  * PREFIX.results.tsv: one row (supersample_id, preflight_check = barcode_sequence_list,
    preflight_check_result PASS/FAIL, preflight_check_notes; see RESULT).
  * PREFIX.metrics.tsv: supersample_id, subsample_id, preflight_check, metric_name, metric_value.
    Supersample level (empty subsample_id): configured_barcode_sequence_list,
    detected_barcode_sequence_list (the --barcodes name of the list the reads need; NA if no list
    fits), barcode_sequence_list_verdict, and per candidate list (suffix _<name>):
    list_fits_reads, list_unused_entries (NA if too few reads to judge),
    list_matched_gex_libraries (only with feature libraries). Per subsample (RGSM):
    gex_/feature_reads_sampled, gex_/feature_barcoded_fraction, gex_/feature_in_list_fraction
    (under the selected list), pairing_verdict and, with feature libraries,
    own_feature_library_score, best_feature_library (the RGSM it's listed under),
    best_feature_library_score.
  * PREFIX.corrected_fastq_list.csv: see RESULT.
  * stderr/stdout (task log, not published): per-library QC lines, one line per candidate list,
    the score matrix under the selected list (rows GEX, columns feature; both named by RGSM), one
    line per subsample saying which feature library matches it (with the feature RGIDs to move for
    a swap), "problem:" lines and a final "result: ..." line.

Runtime/memory: reads are scanned once; each extra list costs a pass over the distinct barcodes.
Two lists x 16 libraries (8 subsamples, .fastq.gz, 200k reads each): 5.6 s single-threaded,
~400 MB peak RSS. Memory grows roughly linearly with libraries x reads (barcode sets of all
libraries are held at once).

==================================================================================================
INTEGRATION (how the PIPseq pipeline runs this: modules/preflight_checks.nf)
==================================================================================================
  * Runs once per supersample, before DRAGEN, on the same fastq list CSV DRAGEN gets, with that
    CSV's FASTQs staged next to it in the task directory. Only R1 files are read, and reading
    stops after 200k reads per library (a .fastq.gz isn't decompressed in full).
  * Both candidate lists are baked into the QC container (production = copy of DRAGEN's built-in
    list, ealr; see docker/qc/barcode_lists/README.md) and always passed via --barcodes. The run's
    --scrna_barcode_sequence_list, if set, is passed as --configured-list.
  * The module merges PREFIX.results.tsv/.metrics.tsv with the feature barcode reference check's
    into preflight/preflight_check_results.tsv and preflight/preflight_check_metrics.tsv; the
    corrected fastq list (if any) is published next to them.
  * The pipeline reads preflight_check_results.tsv. If every check is PASS (or SKIPPED), DRAGEN
    runs as configured. On a FAIL the pipeline stops before DRAGEN (--preflight_stop_on_problems
    true, the default) or logs a warning and runs DRAGEN as configured (false). It never applies
    the fixes itself: the notes and the corrected fastq list say what to change for a re-run.
  * GEX-only runs: the list check still runs (OTHER_LIST_FITS_BETTER is only a warning); PASS.

==================================================================================================
PROVENANCE
==================================================================================================
Written while troubleshooting (sc_stuff workspace, 2026-12):
  * Run C (M1): the full 8x8 matrix found the A-D/E-H reversal (true pairs 0.80-0.83, all others
    <= 0.004); DRAGEN agreed on the pair it tested. Correct pairs from three other M1 samples
    scored 0.51-0.72; a partly affected sublibrary of another M1 sample (cause not investigated)
    0.21 (DRAGEN 0.25).
  * Run A (production T100): production list 0.39-0.40, ealr list 0.001 with block 4 at
    0.81-0.83 in list -> WRONG_BARCODE_LIST when configured as ealr. Matches DRAGEN (0.77 vs 0.0018).
  * Run B (early-access T100): ealr list 0.25, production list 0.001 with 16 unused
    block-4 entries -> WRONG_BARCODE_LIST when configured as production.
  * Combined: run C configured with ealr -> WRONG_BARCODE_LIST + 8 SWAPPED -> FAIL, with the
    same corrected fastq list as under the production list.
"""
import argparse
import collections
import csv
import gzip
import os
import sys

GEX_LINKERS = ("ATG", "GAG", "TCGAG")   # after B1, after B2, after B3
FEAT_LINKERS = ("TAC", "CTC", "CAT")
QC_MIN_BARCODED = 0.5        # fraction of reads with linkers found; below -> READ_STRUCTURE
QC_MIN_BLOCK_IN_LIST = 0.9   # per block, fraction of barcoded reads in the list; below -> list doesn't fit
MIN_FEATURE_READS = 1000     # fewer translated feature reads -> score is NaN
UNUSED_ENTRY_SHARE = 0.1     # entry with < 10% of a uniform share of its block's reads counts as unused
MIN_READS_PER_ENTRY = 50     # judge unused entries only with >= 50 reads per entry on average
READS_PER_LIBRARY = 200000   # R1 reads read per library (the thresholds below are calibrated at this)
MIN_SCORE = 0.05             # pairing score counted as a match
WARN_SCORE = 0.3             # PASS/SWAPPED with a best score below this is flagged low
PRODUCTION_LIST_NAME = "production"   # --barcodes name of DRAGEN's built-in list (the default)
CHECK = "barcode_sequence_list"   # preflight_check value in the output TSVs
RESULTS_COLUMNS = ("supersample_id", "preflight_check", "preflight_check_result", "preflight_check_notes")
METRICS_COLUMNS = ("supersample_id", "subsample_id", "preflight_check", "metric_name", "metric_value")


# ------------------------------------------------------------------------------------- inputs --
def read_barcode_list(path):
    """Parse a DRAGEN PIPseq barcode sequence list: '#...' header per block, then sequences."""
    blocks = []
    with open(path, encoding="utf-8-sig") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                blocks.append([])
            else:
                if not blocks:
                    raise ValueError(f"{path}: sequence before the first '#' block header")
                blocks[-1].append(line.upper())
    if len(blocks) != 4:
        raise ValueError(f"{path}: expected 4 blocks, found {len(blocks)}")
    for j, b in enumerate(blocks):
        if not b:
            raise ValueError(f"{path}: block {j + 1} is empty")
        if len(set(b)) != len(b):
            raise ValueError(f"{path}: block {j + 1} has duplicate entries")
        want = 8 if j in (0, 3) else 6
        if any(len(s) != want or set(s) - set("ACGT") for s in b):
            raise ValueError(f"{path}: block {j + 1} entries must be {want} bp of ACGT")
    return blocks


def mirror_table(blocks):
    """Per block: feature entry -> GEX entry, entry i <-> entry n-1-i."""
    return [{b[i]: b[len(b) - 1 - i] for i in range(len(b))} for b in blocks]


def parse_lists(items):
    """--barcodes items (NAME=PATH) -> OrderedDict name -> (path, blocks)."""
    lists = collections.OrderedDict()
    for it in items:
        name, _, path = it.partition("=")
        if not name or not path:
            raise ValueError(f"--barcodes: expected NAME=PATH, got {it!r}")
        if name in lists:
            raise ValueError(f"--barcodes: duplicate list name {name!r}")
        lists[name] = (path, read_barcode_list(path))
    if PRODUCTION_LIST_NAME not in lists:
        raise ValueError(f"--barcodes must include {PRODUCTION_LIST_NAME}=<DRAGEN's built-in list>")
    return lists


def open_fastq(path):
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path)


def iter_r1_seqs(paths, max_reads):
    """Yield up to max_reads sequences, split evenly across the files (a short file's remainder
    goes to the files after it)."""
    left = max_reads
    for k, p in enumerate(paths):
        quota = -(-left // (len(paths) - k))  # ceil
        n = 0
        with open_fastq(p) as fh:
            for i, line in enumerate(fh):
                if i % 4 == 1:
                    yield line.strip()
                    n += 1
                    if n >= quota:
                        break
        left -= n
        if left <= 0:
            return


def parse_barcode(seq, linkers):
    """Return (B1, B2, B3, B4) if the linkers are found at stagger 0-3, else None."""
    l1, l2, l3 = linkers
    for st in range(4):
        if seq[8 + st:11 + st] == l1 and seq[17 + st:20 + st] == l2 and seq[26 + st:26 + st + len(l3)] == l3:
            b4 = 26 + st + len(l3)
            bc = (seq[st:8 + st], seq[11 + st:17 + st], seq[20 + st:26 + st], seq[b4:b4 + 8])
            if len(bc[3]) == 8:
                return bc
    return None


def scan_library(kind, paths, max_reads):
    """Read one library's R1 once (list-independent): raw barcode counts."""
    linkers = GEX_LINKERS if kind == "gex" else FEAT_LINKERS
    counts = collections.Counter()
    reads = 0
    for seq in iter_r1_seqs(paths, max_reads):
        reads += 1
        bc = parse_barcode(seq, linkers)
        if bc is not None:
            counts[bc] += 1
    return {"type": kind, "files": list(paths), "reads": reads,
            "barcoded_reads": sum(counts.values()), "counts": counts}


# ----------------------------------------------------------------------------- per-list analysis --
def evaluate_library(raw, blocks, table):
    """Apply one list to one library. Returns (GEX set | feature Counter, qc dict, per-block usage)."""
    sets = [set(b) for b in blocks]
    usage = [collections.Counter() for _ in range(4)]
    in_list = 0
    gex_set, feat_counts = set(), collections.Counter()
    is_gex = raw["type"] == "gex"
    for bc, c in raw["counts"].items():
        hit = [bc[j] in sets[j] for j in range(4)]
        for j in range(4):
            if hit[j]:
                usage[j][bc[j]] += c
        if all(hit):
            in_list += c
            if is_gex:
                gex_set.add(bc)
            else:
                feat_counts[tuple(table[j][bc[j]] for j in range(4))] += c
    reads, barcoded = raw["reads"], raw["barcoded_reads"]
    qc = {"in_list": round(in_list / reads, 4) if reads else 0.0,
          # barcoded reads with a block entry not in the list (feature reads: can't be translated)
          "untranslatable": round((barcoded - in_list) / reads, 4) if reads else 0.0,
          # per block: fraction of barcoded reads whose entry is in the list (>= 0.98 if the list fits)
          "block_in_list": [round(sum(u.values()) / barcoded, 4) if barcoded else 0.0 for u in usage],
          "distinct_barcodes": len(gex_set) if is_gex else len(feat_counts)}
    return (gex_set if is_gex else feat_counts), qc, usage


def barcoded_fraction(raw):
    return raw["barcoded_reads"] / raw["reads"] if raw["reads"] else 0.0


def unused_entries(blocks, usage_total):
    """Per block: 0-based indices of entries with < UNUSED_ENTRY_SHARE of a uniform share, or None
    if the block has too few reads to judge."""
    out = []
    for j, b in enumerate(blocks):
        tot = sum(usage_total[j].values())
        if tot < MIN_READS_PER_ENTRY * len(b):
            out.append(None)
            continue
        thr = UNUSED_ENTRY_SHARE * tot / len(b)
        out.append([i for i, s in enumerate(b) if usage_total[j][s] < thr])
    return out


def score(gex_set, feat_counts):
    tot = sum(feat_counts.values())
    if tot < MIN_FEATURE_READS or not gex_set:
        return float("nan")
    return sum(v for k, v in feat_counts.items() if k in gex_set) / tot


def verdicts(scores, pairs, lib_problems, min_score, warn_score):
    """pairs: {subsample: (gex lib, feature lib or None)}. Returns {subsample: dict}."""
    out = {}
    for s, (g, f) in pairs.items():
        if f is None:
            out[s] = {"verdict": "NO_FEATURE"}
            continue
        row = scores[g]
        matches = sorted([fn for fn, v in row.items() if v == v and v >= min_score], key=lambda fn: -row[fn])
        best = max(row, key=lambda fn: row[fn] if row[fn] == row[fn] else -1)
        rec = {"own_feature": f, "own_score": round(row[f], 4), "best_feature": best,
               "best_score": round(row[best], 4), "matches": matches}
        reasons = lib_problems[g] + lib_problems[f]
        if reasons:
            rec["verdict"] = "READ_STRUCTURE"
            rec["reason"] = "; ".join(reasons)
        elif len(matches) > 1:
            rec["verdict"] = "MULTIPLE"
        elif not matches:
            rec["verdict"] = "NO_MATCH"
        elif matches[0] == f:
            rec["verdict"] = "PASS"
        else:
            rec["verdict"] = "SWAPPED"
        rec["low"] = rec["verdict"] in ("PASS", "SWAPPED") and row[best] < warn_score
        out[s] = rec
    return out


def evaluate_list(name, path, blocks, raws, pairs):
    table = mirror_table(blocks)
    data, qc = {}, {}
    usage_total = [collections.Counter() for _ in range(4)]
    for lib, raw in raws.items():
        data[lib], qc[lib], usage = evaluate_library(raw, blocks, table)
        for j in range(4):
            usage_total[j].update(usage[j])
    # list-independent structure problems vs list fit problems
    lib_problems, fit_problems = {}, []
    for lib, raw in raws.items():
        frac = barcoded_fraction(raw)
        if frac < QC_MIN_BARCODED:
            lib_problems[lib] = [f"{lib}: only {frac:.2f} of reads have the PIPseq linkers (wrong read or not PIPseq?)"]
            continue
        bad = [j + 1 for j, x in enumerate(qc[lib]["block_in_list"]) if x < QC_MIN_BLOCK_IN_LIST]
        lib_problems[lib] = []
        if bad:
            msg = (f"{lib}: block(s) {bad} mostly not in list {name} "
                   f"(fraction in list per block {qc[lib]['block_in_list']})")
            fit_problems.append(msg)
            lib_problems[lib].append(msg)
    gex = [n for n, r in raws.items() if r["type"] == "gex"]
    feat = [n for n, r in raws.items() if r["type"] == "feat"]
    scores = {g: {f: score(data[g], data[f]) for f in feat} for g in gex}
    v = verdicts(scores, pairs, lib_problems, MIN_SCORE, WARN_SCORE)
    # for the list choice: GEX libraries with at least one matching feature library (any pairing)
    matched = sum(1 for g in gex if any(x == x and x >= MIN_SCORE for x in scores[g].values()))
    return {"name": name, "path": path, "block_sizes": [len(b) for b in blocks], "qc": qc,
            "fits_reads": not fit_problems, "fit_problems": fit_problems,
            "unused": unused_entries(blocks, usage_total), "scores": scores, "verdicts": v,
            "matched": matched, "checked": len(gex) if feat else 0}


def choose_list(results, configured, has_feat):
    """Returns (selected name or None, verdict, evidence lines). See the module docstring."""
    names = list(results)
    evidence = []
    for n in names:
        r = results[n]
        bits = ["fits the reads" if r["fits_reads"] else "does NOT fit the reads (" + "; ".join(r["fit_problems"]) + ")"]
        bits.append("unused entries per block " + str([len(x) if x is not None else "n/a" for x in r["unused"]]))
        if has_feat:
            bits.append(f"{r['matched']}/{r['checked']} GEX libraries have a matching feature library")
        evidence.append(f"{n}: " + ", ".join(bits))
    fitting = [n for n in names if results[n]["fits_reads"]]
    if not fitting:
        return None, "NO_LIST_FITS", evidence

    def key(n):
        r = results[n]
        unused = sum(len(x) for x in r["unused"] if x)
        return (r["matched"] if has_feat else 0, -unused, n == configured, -names.index(n))

    best = max(fitting, key=key)
    if best == configured:
        return best, "OK", evidence
    return best, ("WRONG_BARCODE_LIST" if has_feat else "OTHER_LIST_FITS_BETTER"), evidence


def barcode_list_fix(name, path):
    """Note for WRONG_BARCODE_LIST, phrased for the PIPseq pipeline's params."""
    if name == PRODUCTION_LIST_NAME:
        return ("Wrong barcode sequence list: the reads need DRAGEN's built-in (production) list; "
                "leave --scrna_barcode_sequence_list unset")
    return (f"Wrong barcode sequence list: the reads need the '{name}' list; set --scrna_barcode_sequence_list "
            f"to {os.path.basename(path)}")


def resolve_configured(lists, configured_list):
    """--configured-list PATH (or nothing: DRAGEN's built-in production list) -> configured list name.
    A file whose blocks equal a known list's is that list; otherwise it's added as a new candidate
    named after its file."""
    if configured_list is None:
        return PRODUCTION_LIST_NAME
    blocks = read_barcode_list(configured_list)
    for name, (_, b) in lists.items():
        if b == blocks:
            print(f"configured list {configured_list} has the same entries as list {name}", file=sys.stderr)
            return name
    name = os.path.splitext(os.path.basename(configured_list))[0] or "configured"
    while name in lists:
        name += "_configured"
    print(f"configured list {configured_list} matches none of {list(lists)}; added as candidate {name}",
          file=sys.stderr)
    lists[name] = (configured_list, blocks)
    return name


# ------------------------------------------------------------------------------------ fastq list --
def load_fastq_list(path):
    """-> (fields, rows, crlf, libs, rgids); libs: (rgsm, 'gex'|'feat') -> [R1 paths], rgids: same
    key -> [RGIDs of those rows]."""
    with open(path, "rb") as fh:
        raw = fh.read()
    crlf = b"\r\n" in raw
    reader = csv.DictReader(raw.decode("utf-8-sig").splitlines())
    fields = reader.fieldnames or []
    for col in ("RGID", "RGSM", "RGTY", "Read1File"):
        if col not in fields:
            raise ValueError(f"{path}: missing column {col}")
    rows = list(reader)
    # abspath, not realpath: Nextflow stages the CSV as a symlink next to the staged FASTQs, and
    # that directory (not the symlink target's) is where they are.
    base = os.path.dirname(os.path.abspath(path))

    def resolve(p):
        for cand in (p, os.path.join(base, p), os.path.join(base, os.path.basename(p))):
            if os.path.exists(cand):
                return cand
        raise FileNotFoundError(f"R1 file not found: {p} (also tried under {base})")

    libs, rgids = collections.OrderedDict(), collections.defaultdict(list)
    for r in rows:
        # skip incomplete/blank rows (main.nf drops them too, so DRAGEN never sees them)
        if not all((r.get(c) or "").strip() for c in ("RGSM", "RGTY", "Read1File")):
            continue
        ty = r["RGTY"].strip().lower()
        if ty not in ("expression", "feature"):
            continue
        key = (r["RGSM"].strip(), "gex" if ty == "expression" else "feat")
        libs.setdefault(key, []).append(resolve(r["Read1File"].strip()))
        rgids[key].append((r.get("RGID") or "").strip())
    return fields, rows, crlf, libs, rgids


def write_corrected(path, fields, rows, crlf, assignment):
    """assignment: {feature RGSM (original) -> GEX RGSM it belongs to}."""
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\r\n" if crlf else "\n")
        w.writeheader()
        for r in rows:
            r = dict(r)
            if (r.get("RGTY") or "").strip().lower() == "feature" and (r.get("RGSM") or "").strip() in assignment:
                r["RGSM"] = assignment[r["RGSM"].strip()]
            w.writerow(r)


# ------------------------------------------------------------------------------------------ main --
def lab(n):
    """Library name without its ':gex'/':feat' suffix."""
    for suf in (":gex", ":feat"):
        if n.endswith(suf):
            return n[:-len(suf)]
    return n


def describe_subsample(s, rec, feat_rgids):
    """One stdout line saying which feature library matches subsample s's GEX library."""
    v = rec["verdict"]
    if v == "NO_FEATURE":
        return f"{s}: NO_FEATURE (GEX only, not checked)"
    own, best = lab(rec["own_feature"]), lab(rec["best_feature"])
    low = " (LOW)" if rec["low"] else ""
    if v == "PASS":
        text = f"its own feature library matches (score {rec['own_score']:.3f})"
    elif v == "SWAPPED":
        text = (f"its own feature library scores {rec['own_score']:.3f}; the feature library listed under {best} "
                f"matches (score {rec['best_score']:.3f}) -> its rows {', '.join(feat_rgids.get(best, []))} belong to {s}")
    elif v == "MULTIPLE":
        text = f"several feature libraries match: those listed under {', '.join(lab(m) for m in rec['matches'])}"
    elif v == "NO_MATCH":
        text = f"no feature library matches (own {rec['own_score']:.3f}, best: listed under {best}, {rec['best_score']:.3f})"
    else:  # READ_STRUCTURE
        text = rec["reason"]
    return f"{s}: {v}{low}  {text}"


def fmt(v):
    """TSV value: 4 decimals for floats, NA for NaN/None, true/false for booleans."""
    if v is None or (isinstance(v, float) and v != v):
        return "NA"
    if isinstance(v, bool):
        return str(v).lower()
    if isinstance(v, float):
        return f"{v:.4f}"
    return str(v)


def group_by_text(per_subsample):
    """{subsample: text} -> 'Subsamples A, B: text1 | Subsample C: text2' (same text grouped)."""
    groups = collections.OrderedDict()
    for sub, text in per_subsample.items():
        groups.setdefault(text, []).append(sub)
    return " | ".join(f"{'Subsamples' if len(subs) > 1 else 'Subsample'} {', '.join(subs)}: {text}"
                      for text, subs in groups.items())


def write_tsv(path, columns, rows):
    with open(path, "w", newline="") as fh:
        fh.write("\t".join(columns) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(x).replace("\t", " ").replace("\n", " ") for x in r) + "\n")


PAIRING_PROBLEM_TEXT = {
    "SWAPPED": "its feature library is listed under another subsample (best_feature_library in the metrics)",
    "MULTIPLE": "several feature libraries match its GEX library",
    "NO_MATCH": "no feature library in this run matches its GEX library",
}


def metrics_rows(raws, results, shown, sel, list_verdict, configured, has_feat):
    """-> [(subsample_id or '', metric_name, value)] for preflight_check_metrics.tsv."""
    rows = [("", "configured_barcode_sequence_list", configured),
            ("", "detected_barcode_sequence_list", sel),
            ("", "barcode_sequence_list_verdict", list_verdict)]
    for n, r in results.items():
        rows.append(("", f"list_fits_reads_{n}", r["fits_reads"]))
        rows.append(("", f"list_unused_entries_{n}",
                     None if any(x is None for x in r["unused"]) else sum(len(x) for x in r["unused"])))
        if has_feat:
            rows.append(("", f"list_matched_gex_libraries_{n}", r["matched"]))
    for lib, raw in raws.items():
        kind = "gex" if raw["type"] == "gex" else "feature"
        rows += [(lab(lib), f"{kind}_reads_sampled", raw["reads"]),
                 (lab(lib), f"{kind}_barcoded_fraction", barcoded_fraction(raw)),
                 (lab(lib), f"{kind}_in_list_fraction", shown["qc"][lib]["in_list"])]
    for sub, rec in shown["verdicts"].items():
        rows.append((sub, "pairing_verdict", rec["verdict"]))
        if "best_feature" in rec:
            rows += [(sub, "own_feature_library_score", rec["own_score"]),
                     (sub, "best_feature_library", lab(rec["best_feature"])),
                     (sub, "best_feature_library_score", rec["best_score"])]
    return sorted(rows, key=lambda r: (r[0] != "", r[0]))   # supersample level first, then by subsample


def run(supersample_id, libs, pairs, feat_rgids, lists, configured, fastq_list, out_prefix):
    raws = collections.OrderedDict((name, scan_library(kind, paths, READS_PER_LIBRARY))
                                   for name, (kind, paths) in libs.items())
    results = collections.OrderedDict((n, evaluate_list(n, p, b, raws, pairs)) for n, (p, b) in lists.items())
    has_feat = any(r["type"] == "feat" for r in raws.values())
    sel, list_verdict, evidence = choose_list(results, configured, has_feat)
    shown = results[sel or configured]

    # ---- task log (stdout/stderr; not published)
    for lib, raw in raws.items():
        fits = ", ".join(f"{n} {results[n]['qc'][lib]['block_in_list']}" for n in results)
        print(f"[{raw['type']:4s}] {lib}: {raw['reads']} reads, barcoded {barcoded_fraction(raw):.3f}; "
              f"fraction in list per block: {fits}", file=sys.stderr)
    print("barcode lists:")
    for line in evidence:
        print("  " + line)
    print(f"barcode list: {list_verdict}  configured {configured}, selected {sel}")
    gex = [n for n, r in raws.items() if r["type"] == "gex"]
    feat = [n for n, r in raws.items() if r["type"] == "feat"]
    scores = shown["scores"]
    if feat:
        w = max([len(lab(n)) for n in gex + feat] + [8]) + 2
        print(f"scores under list {shown['name']} (rows: GEX library of RGSM, columns: feature library listed under RGSM):")
        print("GEX \\ feature".ljust(w) + "".join(lab(f).rjust(w) for f in feat))
        for g in gex:
            print(lab(g).ljust(w) + "".join(f"{scores[g][f]:{w}.3f}" for f in feat))
    v = shown["verdicts"]
    for sub, rec in v.items():
        print(describe_subsample(sub, rec, feat_rgids))

    # ---- result: PASS/FAIL, and the notes saying why (or the warnings, on PASS)
    problems, fixable = [], True
    if list_verdict == "WRONG_BARCODE_LIST":
        problems.append(barcode_list_fix(sel, lists[sel][0]))
    elif list_verdict == "NO_LIST_FITS":
        problems.append("No known barcode sequence list fits the reads: unknown kit, or not PIPseq reads?")
        fixable = False
    checked = {sub: r for sub, r in v.items() if r["verdict"] != "NO_FEATURE"}
    assignment = None   # feature RGSM -> GEX RGSM it belongs to, if the pairing is one-to-one
    if all(r["verdict"] in ("PASS", "SWAPPED") for r in checked.values()):
        claimed = [lab(r["matches"][0]) for r in checked.values()]
        if len(set(claimed)) == len(claimed):
            assignment = {lab(r["matches"][0]): sub for sub, r in checked.items()}
    bad = {sub: r for sub, r in checked.items() if r["verdict"] != "PASS"}
    moved = {}
    if bad and assignment is not None and fixable:
        # unambiguous re-pairing: write the corrected fastq list
        moved = {k: sub for k, sub in assignment.items() if k != sub}
        corrected = f"{out_prefix}.corrected_fastq_list.csv"
        fields, rows, crlf = fastq_list
        write_corrected(corrected, fields, rows, crlf, assignment)
        problems.append(f"Sublibrary swap: see preflight/{os.path.basename(corrected)}")
    elif bad:
        texts = {}
        for sub, r in bad.items():
            if r["verdict"] == "READ_STRUCTURE":
                texts[sub] = ("its reads don't have the PIPseq barcode structure (R2 listed as R1, or not PIPseq?)"
                              if "linkers" in r["reason"] else "its reads don't fit any barcode sequence list")
            else:
                texts[sub] = PAIRING_PROBLEM_TEXT[r["verdict"]]
        problems.append("GEX/feature library pairing: " + group_by_text(texts))
    warnings = []
    low = {sub: "low pairing score (still a clear match)" for sub, r in checked.items() if r.get("low")}
    if low:
        warnings.append(group_by_text(low))
    if list_verdict == "OTHER_LIST_FITS_BETTER":
        warnings.append(f"The GEX reads fit the '{sel}' barcode list better (no feature libraries, so DRAGEN "
                        "isn't affected)")
    result = "FAIL" if problems else "PASS"
    notes = " | ".join(problems if problems else warnings)
    for line in problems:
        print(f"problem: {line}")
    print(f"result: {result}" + (f" ({notes})" if notes else ""))
    if moved:
        print("re-pairing (feature library listed under -> subsample it belongs to): "
              + ", ".join(f"{k} -> {sub}" for k, sub in moved.items()))

    write_tsv(f"{out_prefix}.results.tsv", RESULTS_COLUMNS, [(supersample_id, CHECK, result, notes)])
    write_tsv(f"{out_prefix}.metrics.tsv", METRICS_COLUMNS,
              [(supersample_id, sub, CHECK, name, value)
               for sub, name, value in metrics_rows(raws, results, shown, sel, list_verdict, configured, has_feat)])


def main(argv=None):
    ap = argparse.ArgumentParser(description="Pre-flight checks for PIPseq DRAGEN runs: barcode sequence list vs "
                                             "kit, and GEX/feature library pairing, from R1 reads (see the module "
                                             "docstring for details).")
    ap.add_argument("--supersample-id", required=True, help="written into the supersample_id column of the outputs")
    ap.add_argument("--barcodes", nargs="+", required=True, metavar="NAME=PATH",
                    help=f"candidate barcode sequence lists, including {PRODUCTION_LIST_NAME}=<DRAGEN's built-in "
                         "list>, e.g. production=pipseq_barcode_sequence.txt ealr=whitelist_ealr_crispr_20241217.txt")
    ap.add_argument("--configured-list", metavar="PATH",
                    help="the list file the run passes to DRAGEN (--scrna-barcode-sequence-list); omit if DRAGEN "
                         "uses its built-in production list")
    ap.add_argument("--fastq-list", required=True, help="DRAGEN fastq-list CSV (RGID, RGSM, RGTY, Read1File, ...)")
    ap.add_argument("--out-prefix", required=True,
                    help="writes PREFIX.results.tsv, PREFIX.metrics.tsv and, for an unambiguous swap of feature "
                         "libraries, PREFIX.corrected_fastq_list.csv")
    args = ap.parse_args(argv)
    try:
        lists = parse_lists(args.barcodes)
        configured = resolve_configured(lists, args.configured_list)
        fields, rows, crlf, raw, rgids = load_fastq_list(args.fastq_list)
        libs, pairs = collections.OrderedDict(), collections.OrderedDict()
        for (rgsm, kind), paths in sorted(raw.items()):
            libs[f"{rgsm}:{kind}"] = (kind, paths)
        for rgsm in sorted(dict.fromkeys(r for r, _ in raw)):
            if (rgsm, "gex") in raw:
                pairs[rgsm] = (f"{rgsm}:gex", f"{rgsm}:feat" if (rgsm, "feat") in raw else None)
        if not pairs:
            raise ValueError("no GEX (expression) libraries found")
        feat_rgids = {rgsm: ids for (rgsm, kind), ids in rgids.items() if kind == "feat"}
        run(args.supersample_id, libs, pairs, feat_rgids, lists, configured, (fields, rows, crlf), args.out_prefix)
        return 0
    except (ValueError, OSError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
