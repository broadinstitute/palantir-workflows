#!/usr/bin/env python3
"""preflight_checks.py: check PIPseq runs with feature (CRISPR/guide) libraries from raw R1
reads, before DRAGEN runs. Two checks:

  1. BARCODE LIST: does the barcode sequence list DRAGEN will use match the kit? (production kits
     need DRAGEN's built-in list, early-access T100 kits need the "ealr" list)
  2. PAIRING: is each feature library paired with the GEX library from the same emulsion?

Python 3.8+, standard library only. Run with `python3 -I` when running it by hand next to
untrusted FASTQs. In the PIPseq pipeline this runs as the PREFLIGHT_CHECKS process
(modules/preflight_checks.nf), before DRAGEN_SCRNA; see "INTEGRATION" below and README.md.
(Originally dragen_pre_flight_checks.py, which grew out of tools/pipseq_feature_match.py.)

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
    Real case: PotC Pilot 14 (production T100 kit, 2026-08). The same inputs, run twice:
        --scrna-barcode-sequence-list whitelist_ealr_crispr_20241217.txt -> 0.0018 feature reads in cells
        DRAGEN default list (no argument)                                -> 0.7696
    The opposite also happens. Early-access kits (e.g. PotC pilot 19, sample 716068) need the ealr
    list; with the default list they would fail the same way. (Shown here from reads; their DRAGEN
    run used ealr and worked.)
    Fix: pass the right list as --scrna-barcode-sequence-list.
  * Wrong pairing. The feature library comes from another emulsion (swapped tube, plate loaded in
    the wrong orientation, sample-sheet/LIMS mistake).
    Real case: Academic Atlas M1 sample 40163 (2026-09). In all 8 sublibraries the feature rows were
    reversed within groups of four (GEX A-D paired with feature D-A, E-H with H-E). DRAGEN confirmed
    the swap (re-paired: 0.964 of feature reads in cells).
    Fix: re-pair the FASTQ list.

This script reads ~200k R1 reads per library (seconds of CPU), says which barcode list the reads
need and which feature library belongs to each GEX library, and can write the fixed inputs
(corrected FASTQ list, selected barcode list) when the fix is unambiguous.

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
  * Pilot 14 (production kit): all 96 entries used; learned map = production mirror 96/96, ealr 0.
  * Pilot 19 (early-access kit): 80 entries used; learned map = ealr mirror 80/80, production 0.
  * Academic Atlas 40163 (production kit): the full 4 x 96 map learned from ~8,300 cells of a
    confirmed pair equals the production mirror (99.2% of cell pairs consistent).
Blocks may have any length; the mirror is always i <-> n-1-i within a block.

==================================================================================================
WHAT THE SCRIPT COMPUTES
==================================================================================================
Libraries: one per (RGSM, RGTY) in --fastq-list mode (all lanes/wells of that subsample and type
pooled), or one per --gex/--feat argument. For each library it reads up to --reads R1 reads
(default 200,000), split evenly across the library's R1 files (.gz or plain). A read is "barcoded"
if the linkers sit at some stagger 0-3. Reads are scanned ONCE; every candidate list is then
evaluated on the same barcodes.

Per candidate list (--barcodes, any number; typically production and ealr):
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
    NaN if f has < 1000 translated reads or G_g is empty (NaN never counts as a match; JSON null,
    TSV nan). score >= --min-score (default 0.05) is a match.
  * matched = number of GEX libraries with at least one matching feature library (whatever the
    declared pairing, so a swap still counts as evidence for the list).

Choosing the list (barcode_list.selected):
  1. Only lists that fit the reads (block fit) are eligible. None -> NO_LIST_FITS.
  2. If there are feature libraries: the list with the most matched GEX libraries wins. This is the
     decisive test, because it is exactly what DRAGEN will do with the list.
  3. Ties (or no feature libraries): fewer unused entries wins (identifies early-access kits from
     GEX reads alone); then the configured list (--configured, default: the first --barcodes);
     then --barcodes order.

Score reference values (200k R1 reads per library, correct list):
    same emulsion, production kit, 80-190k cells/sublibrary (Academic Atlas)   0.51 - 0.83
    same emulsion, T100 Pilot 14 (4 GEX wells pooled, 1 feature library)       0.39
    same emulsion, T100 pilot 19 (~170k cells, 4 GEX wells pooled)             0.25 (LOW)
    partly affected sublibrary, cause unknown (DRAGEN: 0.25 in cells)          0.21
    different emulsion, or right pair under the WRONG list (background)        0.000 - 0.004
  The score scales with how many of the cells the GEX sample covers: more GEX reads or fewer cells
  give a higher score. That's why the threshold sits far below the true-pair range and far above
  background (chance barcode collisions, ~ GEX barcodes sampled / 96^4). Pilot 14 vs --reads:
      100k 0.25 | 200k 0.39 | 400k 0.56 | 800k 0.71 | 1.6M 0.80     (background stays ~0.001)
  The default separates true pairs from background clearly. For runs with few libraries (T100),
  --reads 1000000 costs a few seconds and gets rid of LOW flags.

==================================================================================================
VERDICTS
==================================================================================================
Barcode list (barcode_list.verdict):
    OK                      the configured list is the selected one.
    WRONG_BARCODE_LIST      the reads need another list (barcode_list.selected). Problem, fixable:
                            give DRAGEN that list.
    OTHER_LIST_FITS_BETTER  no feature libraries, and another list fits the reads better (e.g. GEX
                            from an early-access kit under the production list). Informational
                            only: the list only matters for translating feature barcodes.
    NO_LIST_FITS            no candidate list fits the reads (unknown kit/list, or not PIPseq
                            reads). Problem, not fixable here.

Per subsample (under the selected list; subsamples with both GEX and feature libraries):
    PASS      its own feature library scores >= min-score, and no other feature library does.
    SWAPPED   its own feature library scores < min-score, but exactly one other feature library
              scores >= min-score (reported as best_feature).
    MULTIPLE  more than one feature library scores >= min-score (pooled or mixed libraries; or the
              same feature FASTQs listed under several subsamples).
    NO_MATCH  no feature library scores >= min-score. The right one isn't in this run. (A wrong
              barcode list also causes this, but the list check catches that first.)
    READ_STRUCTURE  library QC failed for its GEX or feature library (checked before the above):
              fewer than 0.5 of reads barcoded (wrong read, e.g. R2 given as R1, or not a PIPseq
              library), or the selected list doesn't fit a block (only if NO_LIST_FITS). `reason`
              says which.
    NO_FEATURE  GEX-only subsample; not checked.
    low = true  PASS/SWAPPED with best score < --warn-score (default 0.3): possibly a partial
              mix-up or very shallow input; worth a look, not fatal. Expected for big T100 runs
              at default depth (pilot 19: 0.25); see --reads above.

==================================================================================================
OVERALL STATUS AND EXIT CODES
==================================================================================================
    status    exit  meaning
    PASS      0     ready to run as configured (LOW and OTHER_LIST_FITS_BETTER are reported but OK).
    FIXABLE   3     problems found, and every one has an unambiguous fix: WRONG_BARCODE_LIST and/or
                    SWAPPED subsamples that form a one-to-one re-pairing. The fixed inputs are
                    written if --selected-barcode-list / --corrected-fastq-list are given.
    FAIL      2     at least one problem without a safe automatic fix (NO_MATCH, MULTIPLE,
                    READ_STRUCTURE, NO_LIST_FITS, or SWAPPED that isn't one-to-one).
    (error)   1     usage or input error (missing file, bad list format, no GEX libraries).
--no-fail makes PASS/FIXABLE/FAIL all exit 0 (read `status` from the JSON instead).

Fix outputs are written only when status is FIXABLE, and only the ones that fix something (so
their presence alone says what has to change):
  * --selected-barcode-list FILE: a copy of the selected list file (barcode list verdict
    WRONG_BARCODE_LIST only).
  * --corrected-fastq-list FILE (check mode): the FASTQ list with each feature row's RGSM set to
    the subsample of the GEX library it matches. Nothing else changes: same columns, order and
    line endings. Written only if every checked subsample is PASS/SWAPPED, the pairing is
    one-to-one, and at least one subsample is SWAPPED.
The JSON's `fixes` (and the "fix:" lines on stdout) say in words what to change.
A swap or a wrong list is still worth reporting to the lab: a swap usually means the sample
sheet/LIMS is wrong; a wrong list means the kit type was recorded wrongly.

==================================================================================================
USAGE
==================================================================================================
--barcodes takes one or more NAME=PATH (or just PATH; the name is then the file name without
extension). The list the run is set up to use (the one that would be passed to DRAGEN; DRAGEN's
default = the production list) is given either by name, --configured NAME (default: the first
--barcodes entry), or as a file, --configured-list PATH: if that file has the same blocks as one
of the --barcodes lists, that list counts as configured (so a user-supplied copy of the ealr list
is recognized as "ealr" whatever it is called); otherwise it is added as one more candidate, named
after its file.

1) Check a DRAGEN FASTQ list (the PIPseq pipeline's `--fastq_list` CSV; columns RGID, RGSM, RGTY,
   Read1File[, Read2File, ...]; RGTY expression|feature|hashing, case-insensitive; hashing rows
   are ignored, as are rows with an empty RGSM, RGTY or Read1File, like the pipeline does).
   Read1File paths are resolved as given, then relative to --fastq-dir (default: the CSV's
   directory), then by basename in --fastq-dir (ICA/Nextflow stage files by basename).

     python3 -I preflight_checks.py check \\
         --barcodes production=pipseq_barcode_sequence.txt ealr=whitelist_ealr_crispr_20241217.txt \\
         [--configured production | --configured-list my_list.txt] \\
         --fastq-list fastq_list.csv [--fastq-dir .] \\
         [--reads 200000] [--min-score 0.05] [--warn-score 0.3] \\
         [--out-tsv scores.tsv] [--out-json result.json] \\
         [--selected-barcode-list barcodes.txt] [--corrected-fastq-list fixed.csv] [--no-fail]

2) Explicit files (any number of each). Comma-separate several R1 files of one library (lanes, or
   GEX wells of one sample, e.g. the 4 GEX wells + 1 feature library of a T100 run):

     python3 -I preflight_checks.py match \\
         --barcodes production=pipseq_barcode_sequence.txt ealr=whitelist_ealr_crispr_20241217.txt \\
         --gex S=gexA_R1.fq.gz,gexB_R1.fq.gz,gexC_R1.fq.gz,gexD_R1.fq.gz --feat S=feat_R1.fq.gz \\
         [--configured NAME] [--reads N] [--out-tsv ...] [--out-json ...] [--selected-barcode-list ...]

   GEX and feature arguments with the same NAME form a subsample. Unpaired names are scored but
   get no verdict. --feat may be omitted (list check only).

3) Print the feature->GEX translation of a list (debugging):

     python3 -I preflight_checks.py table --barcodes pipseq_barcode_sequence.txt

==================================================================================================
OUTPUTS
==================================================================================================
  * stderr: per-library QC lines (reads, barcoded fraction, per-list block fit).
  * stdout: one line per candidate list (fit, unused entries, matched GEX libraries), the
    barcode-list verdict, the score matrix under the selected list (rows GEX, columns feature),
    one verdict line per subsample, and a final "status: ..." line.
  * --out-tsv: the score matrix under the selected list (header: gex, then feature names).
  * --out-json (strict JSON; NaN written as null):
      {"parameters": {...},
       "barcode_list": {"configured", "selected" (null if NO_LIST_FITS), "selected_path",
                        "verdict", "evidence": [str, ...],
                        "lists": {name: {"path", "block_sizes", "fits_reads", "fit_problems",
                                         "unused_entries" (per block: [0-based indices] or null),
                                         "matched_gex_libraries", "gex_libraries"}}},
       "libraries": {lib: {"type", "files", "reads", "barcoded",
                           "lists": {name: {"in_list", "untranslatable", "block_in_list",
                                            "distinct_barcodes"}}}},
       "scores": {gex: {feat: score}}            (selected list),
       "scores_by_list": {name: {gex: {feat: score}}},
       "subsamples": {rgsm: {"verdict", "own_feature", "own_score", "best_feature", "best_score",
                             "matches", "low", "reason"?}},
       "problems": [str, ...], "fixes": [str, ...], "status": "PASS"|"FIXABLE"|"FAIL",
       "corrected_fastq_list": path|null, "selected_barcode_list_file": path|null}
    Library names are "<name>:gex" / "<name>:feat"; scores and subsamples use bare names.

Runtime/memory: reads are scanned once; each extra list costs a pass over the distinct barcodes.
Two lists x 16 libraries (8 subsamples, .fastq.gz, 200k reads each): 5.6 s single-threaded,
~400 MB peak RSS. Memory grows roughly linearly with libraries x --reads (barcode sets of all
libraries are held at once). Pilot 14 (10 R1 files, 2 libraries) at 1.6M reads: 3 s.

==================================================================================================
INTEGRATION (how the PIPseq pipeline runs this: modules/preflight_checks.nf)
==================================================================================================
  * Runs once per supersample, before DRAGEN, on the same FASTQ list CSV DRAGEN gets, with that
    CSV's FASTQs staged into the task directory (--fastq-dir .). Only R1 files are read, and
    reading stops after --reads reads per library (a .fastq.gz isn't decompressed in full).
  * Both candidate lists are baked into the QC container (production = copy of DRAGEN's built-in
    list, ealr; see docker/qc/barcode_lists/README.md) and always passed via --barcodes. The run's
    --scrna_barcode_sequence_list, if set, is passed as --configured-list; otherwise
    --configured production (DRAGEN's default).
  * Runs with --no-fail; the pipeline reads `status` from the JSON. On PASS, DRAGEN runs as
    configured. On FIXABLE/FAIL the pipeline stops before DRAGEN (--preflight_stop_on_problems
    true, the default) or logs a warning and runs DRAGEN as configured (false). It never applies
    the fixes itself: the published report, `fixes`, and fix files say what to change for a re-run.
  * One GEX + one feature (T100) works the same way: a 1x1 matrix. Several GEX wells of one sample
    sharing one feature library: put them under one RGSM (check mode) or one NAME (match mode).
  * GEX-only runs: the list check still runs (OTHER_LIST_FITS_BETTER is informational); status
    PASS.
  * --out-json/--out-tsv and stdout/stderr are published under <supersample_basename>/preflight/.

==================================================================================================
PROVENANCE
==================================================================================================
Written while troubleshooting (sc_stuff workspace, 2026-12):
  * Academic Atlas M1 40163: the full 8x8 matrix found the A-D/E-H reversal (true pairs 0.80-0.83,
    all others <= 0.004); DRAGEN agreed on the pair it tested. Correct pairs from three other
    samples scored 0.51-0.72; a partly affected sublibrary (40063 A01, cause not investigated)
    0.21 (DRAGEN 0.25).
  * PotC Pilot 14 (production T100): production list 0.39-0.40, ealr list 0.001 with block 4 at
    0.81-0.83 in list -> WRONG_BARCODE_LIST when configured as ealr. Matches DRAGEN (0.77 vs 0.0018).
  * PotC pilot 19 (early-access T100): ealr list 0.25, production list 0.001 with 16 unused
    block-4 entries -> WRONG_BARCODE_LIST when configured as production.
  * Combined: 40163 configured with ealr -> WRONG_BARCODE_LIST + 8 SWAPPED -> FIXABLE, with the
    same corrected FASTQ list as under the production list.
"""
import argparse
import collections
import csv
import gzip
import json
import os
import shutil
import sys

GEX_LINKERS = ("ATG", "GAG", "TCGAG")   # after B1, after B2, after B3
FEAT_LINKERS = ("TAC", "CTC", "CAT")
QC_MIN_BARCODED = 0.5        # fraction of reads with linkers found; below -> READ_STRUCTURE
QC_MIN_BLOCK_IN_LIST = 0.9   # per block, fraction of barcoded reads in the list; below -> list doesn't fit
MIN_FEATURE_READS = 1000     # fewer translated feature reads -> score is NaN
UNUSED_ENTRY_SHARE = 0.1     # entry with < 10% of a uniform share of its block's reads counts as unused
MIN_READS_PER_ENTRY = 50     # judge unused entries only with >= 50 reads per entry on average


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
    """--barcodes items (NAME=PATH or PATH) -> OrderedDict name -> (path, blocks)."""
    lists = collections.OrderedDict()
    for it in items:
        name, sep, path = it.partition("=")
        if not sep:
            path, name = it, os.path.splitext(os.path.basename(it))[0]
        if not name or not path:
            raise ValueError(f"--barcodes: expected NAME=PATH or PATH, got {it!r}")
        if name in lists:
            raise ValueError(f"--barcodes: duplicate list name {name!r}")
        lists[name] = (path, read_barcode_list(path))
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


def evaluate_list(name, path, blocks, raws, pairs, args):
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
    v = verdicts(scores, pairs, lib_problems, args.min_score, args.warn_score)
    # for the list choice: GEX libraries with at least one matching feature library (any pairing)
    matched = sum(1 for g in gex if any(x == x and x >= args.min_score for x in scores[g].values()))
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


PRODUCTION_LIST_NAME = "production"   # the --barcodes name of DRAGEN's built-in list


def barcode_list_fix(name, path):
    """Human-readable fix for WRONG_BARCODE_LIST, phrased for the PIPseq pipeline's params."""
    if name == PRODUCTION_LIST_NAME:
        return ("use DRAGEN's built-in (production) barcode list: leave --scrna_barcode_sequence_list "
                "unset (DRAGEN option --scrna-barcode-sequence-list not given)")
    return (f"pass the '{name}' barcode list ({os.path.basename(path)}) as --scrna_barcode_sequence_list "
            f"(DRAGEN option --scrna-barcode-sequence-list)")


def resolve_configured(lists, configured, configured_list):
    """--configured NAME or --configured-list PATH -> name of the configured list (may add a list).
    A --configured-list file whose blocks equal a known list's is that list; otherwise it's added
    as a new candidate named after its file."""
    if configured_list is None:
        configured = configured or next(iter(lists))
        if configured not in lists:
            raise ValueError(f"--configured {configured!r} is not one of the --barcodes names {list(lists)}")
        return configured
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
def load_fastq_list(path, fastq_dir):
    with open(path, "rb") as fh:
        raw = fh.read()
    crlf = b"\r\n" in raw
    text = raw.decode("utf-8-sig")
    reader = csv.DictReader(text.splitlines())
    fields = reader.fieldnames or []
    for col in ("RGID", "RGSM", "RGTY", "Read1File"):
        if col not in fields:
            raise ValueError(f"{path}: missing column {col}")
    rows = list(reader)
    base = fastq_dir or os.path.dirname(os.path.abspath(path))

    def resolve(p):
        for cand in (p, os.path.join(base, p), os.path.join(base, os.path.basename(p))):
            if os.path.exists(cand):
                return cand
        raise FileNotFoundError(f"R1 file not found: {p} (also tried under {base})")

    libs = collections.OrderedDict()  # (rgsm, type) -> [R1 paths]
    for r in rows:
        # skip incomplete/blank rows (main.nf drops them too, so DRAGEN never sees them)
        if not all((r.get(c) or "").strip() for c in ("RGSM", "RGTY", "Read1File")):
            continue
        ty = r["RGTY"].strip().lower()
        if ty not in ("expression", "feature"):
            continue
        key = (r["RGSM"].strip(), "gex" if ty == "expression" else "feat")
        libs.setdefault(key, []).append(resolve(r["Read1File"].strip()))
    return fields, rows, crlf, libs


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


def no_nan(x):
    """Strict JSON for jq/Groovy: NaN -> null."""
    if isinstance(x, float) and x != x:
        return None
    if isinstance(x, dict):
        return {k: no_nan(v) for k, v in x.items()}
    if isinstance(x, list):
        return [no_nan(v) for v in x]
    return x


def run(libs, pairs, args, lists, configured, fastq_list=None):
    raws = collections.OrderedDict((name, scan_library(kind, paths, args.reads)) for name, (kind, paths) in libs.items())
    results = collections.OrderedDict((n, evaluate_list(n, p, b, raws, pairs, args)) for n, (p, b) in lists.items())
    has_feat = any(r["type"] == "feat" for r in raws.values())
    sel, list_verdict, evidence = choose_list(results, configured, has_feat)
    shown = results[sel or configured]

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
        print(f"scores under list {shown['name']}:")
        print("GEX \\ feature".ljust(w) + "".join(lab(f).rjust(w) for f in feat))
        for g in gex:
            print(lab(g).ljust(w) + "".join(f"{scores[g][f]:{w}.3f}" for f in feat))
    if args.out_tsv:
        with open(args.out_tsv, "w") as fh:
            fh.write("gex\t" + "\t".join(lab(f) for f in feat) + "\n")
            for g in gex:
                fh.write(lab(g) + "\t" + "\t".join(f"{scores[g][f]:.5f}" for f in feat) + "\n")

    v = shown["verdicts"]
    for s, rec in v.items():
        if rec["verdict"] == "NO_FEATURE":
            print(f"{s}: NO_FEATURE (GEX only, not checked)")
            continue
        extra = f"; matches {[lab(m) for m in rec['matches']]}" if rec["matches"] else ""
        if rec.get("reason"):
            extra += f"; {rec['reason']}"
        print(f"{s}: {rec['verdict']}{' (LOW)' if rec['low'] else ''}  own {rec['own_score']:.3f}, "
              f"best {lab(rec['best_feature'])} {rec['best_score']:.3f}{extra}")

    # ---- overall status
    problems, fixable = [], True
    if list_verdict == "WRONG_BARCODE_LIST":
        problems.append(f"barcode list: run is configured with {configured}, reads need {sel} ({lists[sel][0]})")
    elif list_verdict == "NO_LIST_FITS":
        problems.append("barcode list: none of the candidate lists fits the reads")
        fixable = False
    checked = {s: r for s, r in v.items() if r["verdict"] != "NO_FEATURE"}
    assignment = None
    if all(r["verdict"] in ("PASS", "SWAPPED") for r in checked.values()):
        claimed = [lab(r["matches"][0]) for r in checked.values()]
        if len(set(claimed)) == len(claimed):
            assignment = {lab(r["matches"][0]): s for s, r in checked.items()}
    bad = {s: r["verdict"] for s, r in checked.items() if r["verdict"] != "PASS"}
    if bad:
        problems.append("pairing: " + ", ".join(f"{s} {x}" for s, x in bad.items()))
        if assignment is None:
            fixable = False
    status = "PASS" if not problems else ("FIXABLE" if fixable else "FAIL")

    # ---- fixes (status FIXABLE only): in words, plus fix files for the ones that apply
    fixes = []
    moved = {k: s for k, s in (assignment or {}).items() if k != s}
    corrected = selected_file = None
    if status == "FIXABLE":
        if list_verdict == "WRONG_BARCODE_LIST":
            fixes.append(barcode_list_fix(sel, lists[sel][0]))
            if args.selected_barcode_list:
                shutil.copyfile(lists[sel][0], args.selected_barcode_list)
                selected_file = args.selected_barcode_list
                print(f"wrote selected barcode list {selected_file} ({sel})")
        if moved:
            fixes.append("re-pair the FASTQ list: set the RGSM of the feature rows currently under "
                         + ", ".join(f"{k} to {s}" for k, s in moved.items()))
            if fastq_list and args.corrected_fastq_list:
                fields, rows, crlf = fastq_list
                write_corrected(args.corrected_fastq_list, fields, rows, crlf, assignment)
                corrected = args.corrected_fastq_list
                print(f"wrote corrected FASTQ list {corrected}: feature rows reassigned {moved}")
    elif status == "FAIL" and (args.corrected_fastq_list or args.selected_barcode_list):
        print("fix outputs NOT written: status FAIL (no safe automatic fix)", file=sys.stderr)
    for p in problems:
        print(f"problem: {p}")
    for f in fixes:
        print(f"fix: {f}")
    print(f"status: {status}")

    if args.out_json:
        sub_out = {}
        for s, r in v.items():
            r = dict(r)
            if "best_feature" in r:
                r.update(best_feature=lab(r["best_feature"]), own_feature=lab(r["own_feature"]),
                         matches=[lab(m) for m in r["matches"]])
            sub_out[s] = r
        doc = {
            "parameters": {"barcodes": {n: p for n, (p, _) in lists.items()}, "configured": configured,
                           "reads": args.reads, "min_score": args.min_score, "warn_score": args.warn_score},
            "barcode_list": {
                "configured": configured, "selected": sel, "selected_path": lists[sel][0] if sel else None,
                "verdict": list_verdict, "evidence": evidence,
                "lists": {n: {"path": r["path"], "block_sizes": r["block_sizes"], "fits_reads": r["fits_reads"],
                              "fit_problems": r["fit_problems"], "unused_entries": r["unused"],
                              "matched_gex_libraries": r["matched"], "gex_libraries": r["checked"]}
                          for n, r in results.items()}},
            "libraries": {lib: {"type": raw["type"], "files": raw["files"], "reads": raw["reads"],
                                "barcoded": round(barcoded_fraction(raw), 4),
                                "lists": {n: results[n]["qc"][lib] for n in results}}
                          for lib, raw in raws.items()},
            "scores": {lab(g): {lab(f): round(x, 5) for f, x in row.items()} for g, row in scores.items()},
            "scores_by_list": {n: {lab(g): {lab(f): round(x, 5) for f, x in row.items()} for g, row in r["scores"].items()}
                               for n, r in results.items()},
            "subsamples": sub_out,
            "problems": problems, "fixes": fixes, "status": status,
            "corrected_fastq_list": corrected, "selected_barcode_list_file": selected_file,
        }
        with open(args.out_json, "w") as fh:
            json.dump(no_nan(doc), fh, indent=1, allow_nan=False)
    if args.no_fail:
        return 0
    return {"PASS": 0, "FIXABLE": 3, "FAIL": 2}[status]


def main(argv=None):
    ap = argparse.ArgumentParser(description="Pre-flight checks for PIPseq DRAGEN runs with feature libraries: "
                                             "barcode list vs kit, and GEX/feature pairing, from R1 reads "
                                             "(see the module docstring for details).")
    sub =ap.add_subparsers(dest="cmd", required=True)

    def common(p):
        p.add_argument("--barcodes", nargs="+", required=True, metavar="NAME=PATH",
                       help="candidate barcode sequence lists, e.g. production=pipseq_barcode_sequence.txt "
                            "ealr=whitelist_ealr_crispr_20241217.txt")
        cfg = p.add_mutually_exclusive_group()
        cfg.add_argument("--configured", help="name of the list the run is set up to use (default: the first)")
        cfg.add_argument("--configured-list", metavar="PATH",
                         help="the list file the run is set up to use; matched by content against --barcodes "
                              "(added as an extra candidate if it matches none)")
        p.add_argument("--reads", type=int, default=200000, help="R1 reads per library (default 200000)")
        p.add_argument("--min-score", type=float, default=0.05, help="score counted as a match (default 0.05)")
        p.add_argument("--warn-score", type=float, default=0.3, help="flag LOW if best match is below (default 0.3)")
        p.add_argument("--out-tsv", help="write the score matrix (selected list) as TSV")
        p.add_argument("--out-json", help="write the full result as JSON")
        p.add_argument("--selected-barcode-list", help="copy the selected list here (status PASS/FIXABLE only)")
        p.add_argument("--no-fail", action="store_true", help="exit 0 whatever the status (errors still exit 1)")

    pc = sub.add_parser("check", help="check a DRAGEN FASTQ list")
    common(pc)
    pc.add_argument("--fastq-list", required=True)
    pc.add_argument("--fastq-dir", help="where R1 files are (default: the FASTQ list's directory)")
    pc.add_argument("--corrected-fastq-list", help="write a re-paired FASTQ list (status PASS/FIXABLE only)")

    pm = sub.add_parser("match", help="check explicit GEX and feature R1 files")
    common(pm)
    pm.add_argument("--gex", nargs="+", required=True, metavar="NAME=R1[,R1...]")
    pm.add_argument("--feat", nargs="*", default=[], metavar="NAME=R1[,R1...]")

    pt = sub.add_parser("table", help="print the feature->GEX translation of a list")
    pt.add_argument("--barcodes", required=True, metavar="[NAME=]PATH")

    args = ap.parse_args(argv)
    try:
        if args.cmd == "table":
            (_, (_, blocks)), = parse_lists([args.barcodes]).items()
            print("block\tindex\tfeature\tgex")
            for j, t in enumerate(mirror_table(blocks)):
                for i, s in enumerate(blocks[j]):
                    print(f"{j + 1}\t{i}\t{s}\t{t[s]}")
            return 0
        if args.reads <= 0:
            raise ValueError("--reads must be positive")
        lists = parse_lists(args.barcodes)
        configured = resolve_configured(lists, args.configured, args.configured_list)
        libs, pairs, fl = collections.OrderedDict(), collections.OrderedDict(), None
        if args.cmd == "check":
            fields, rows, crlf, raw = load_fastq_list(args.fastq_list, args.fastq_dir)
            for (rgsm, kind), paths in sorted(raw.items()):
                libs[f"{rgsm}:{kind}"] = (kind, paths)
            for rgsm in sorted(dict.fromkeys(r for r, _ in raw)):
                if (rgsm, "gex") in raw:
                    pairs[rgsm] = (f"{rgsm}:gex", f"{rgsm}:feat" if (rgsm, "feat") in raw else None)
            fl = (fields, rows, crlf)
        else:
            for kind, items in (("gex", args.gex), ("feat", args.feat)):
                for it in items:
                    name, _, paths = it.partition("=")
                    if not name or not paths:
                        raise ValueError(f"expected NAME=R1[,R1...], got {it}")
                    if f"{name}:{kind}" in libs:
                        raise ValueError(f"duplicate {kind} name {name}")
                    for p in paths.split(","):
                        if not os.path.exists(p):
                            raise FileNotFoundError(p)
                    libs[f"{name}:{kind}"] = (kind, paths.split(","))
            for n in dict.fromkeys(lab(k) for k in libs):
                if f"{n}:gex" in libs:
                    pairs[n] = (f"{n}:gex", f"{n}:feat" if f"{n}:feat" in libs else None)
            args.corrected_fastq_list = None
        if not any(k == "gex" for k, _ in libs.values()):
            raise ValueError("no GEX (expression) libraries found")
        return run(libs, pairs, args, lists, configured, fl)
    except (ValueError, FileNotFoundError, OSError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
