#!/usr/bin/env python3
"""preflight_check_feature_barcode_reference.py: check, before DRAGEN runs, that the feature
(CRISPR guide) reads of a PIPseq run contain the guides of the feature barcode reference DRAGEN
will be given (--scrna_feature_barcode_reference).

Python 3.8+, standard library only. Run with `python3 -I` when running it by hand next to
untrusted FASTQs. In the PIPseq pipeline this runs in the PREFLIGHT_CHECKS process
(modules/preflight_checks.nf), next to preflight_check_barcode_sequence_list.py, before
DRAGEN_SCRNA; see README.md ("Pre-flight checks").

==================================================================================================
WHY THIS EXISTS
==================================================================================================
A feature barcode reference for another guide library, or with a wrong `target` or `position`,
makes DRAGEN assign (almost) no feature reads to a guide. DRAGEN still finishes; the feature
counts are just empty. Reading a few hundred thousand feature reads up front says so in seconds.

==================================================================================================
HOW DRAGEN FINDS A GUIDE ("HOOK AND GRAB")
==================================================================================================
The reference is a CSV with (at least) the columns id, read, target, position, sequence:

    id,name,read,target,position,sequence,feature_type
    SNAPC1_1_...,SNAPC1_1_...,R2,GACTGCTTAGCAAGT,-12,TCTCACTAACTC,CRISPR Direct Capture

For each row, DRAGEN looks for `target` (the hook: a constant part of the construct, e.g. the
guide scaffold) in read `read` (R1 or R2) of a feature read pair. Where it's found, it takes the
bases at `position` relative to the target's first base (negative: upstream of the target),
as many as `sequence` has (the grab), and assigns the read to the row whose `sequence` they are.
Every reference seen so far uses position = -len(sequence): the guide/iBAR sequence sits right
before the target. Reads from the correct reference confirm this offset: the grabbed sequence is
found at exactly that offset (and almost never at a neighbouring one).

This script does the same with exact matches (first occurrence of the target; no mismatches in
the target or the sequence), so its fractions are a lower bound of what DRAGEN assigns.

==================================================================================================
WHAT THE SCRIPT CHECKS
==================================================================================================
Libraries: one per RGSM of the fastq list's `feature` rows (all lanes/wells of that subsample
pooled). For each, it reads up to 200,000 read pairs (READS_PER_LIBRARY; only the read(s) the
reference's `read` column names, usually R2 only), split evenly across the library's files.

A library FAILs for any of these reasons (checked per target first, because with several targets,
e.g. dual-guide constructs, a reference that is wrong for only one of them still gets about half
of the reads assigned):
  1. Wrong target: of the reads that contain one of a target's sequences (anywhere), >= 0.5
     (MIN_GUIDE_WITHOUT_TARGET_SHARE) don't contain the target, and those are >= 0.05 of all reads
     (MIN_TARGET_FOUND). The note shows the sequence the reads have where the target should be.
  2. Wrong position, or another guide library: a target found in >= 0.05 of reads has one of its
     sequences at `position` in < 0.5 of those reads (MIN_GUIDE_GIVEN_TARGET). If most of them
     have a reference sequence at one other offset, the note names it.
  3. No target: targets found in < 0.25 of reads (MIN_GUIDE_FOUND) and none of the above:
     another construct, the reference in the other orientation (the note says so if
     reverse-complemented reads match), or not a guide library (e.g. GEX FASTQs listed as feature).
  4. Too few guides: a guide is found in < 0.25 of reads, and none of the above.
  5. Too few reads: fewer than 1,000 reads (MIN_READS) in the library's files.
A PASSing library with a guide in < 0.5 of its reads (WARN_GUIDE_FOUND) gets a warning note.
The reference itself FAILs (whatever the reads say) if a required column is missing, a row has
`read` not R1/R2, an empty or non-ACGT target/sequence or a non-integer position, ids repeat, or
the same (read, target, position, sequence) has more than one id (DRAGEN can't tell those apart).
Rows with a problem are left out; the others are still checked against the reads.

Reference values (200k reads per library, exact matching):
                                     guide found   guide given target   guide without target
    T100 run, 200-guide reference    0.67 - 0.77   0.97 - 0.98          0.007 - 0.018 (share)
      with 2 targets
    M1 run, 63k-guide reference      0.75 - 0.78   0.85                 0.015 (share)
      with 1 target
    reference for another library    0.000         0.000                -
      (targets can still be found when both share part of the construct: 0.43-0.92)
    GEX R2 listed as feature         0.000         (no target found)    -
    T100 reference, one target with  0.43 - 0.50   0.000 for that one   -
      -10 instead of -12
    T100 reference, one target's     0.43 - 0.50   (not found)          1.0 for that one
      target sequence mutated
The most common target in the T100 run carries 0.52 of reads, so a reference that is wrong for the
other target would still pass on guide_found alone; the per-target checks catch it. Not caught: a
target whose target AND sequences are both wrong (nothing of the reference is in its reads).

==================================================================================================
OUTPUTS
==================================================================================================
     python3 -I preflight_check_feature_barcode_reference.py --supersample-id ID \\
         --reference guides.csv --fastq-list fastq_list.csv --out-prefix PREFIX

  * PREFIX.results.tsv: one row (supersample_id, preflight_check = feature_barcode_reference,
    preflight_check_result, preflight_check_notes). The result is PASS, FAIL, or SKIPPED if the
    fastq list has no feature rows. The notes say what's wrong on FAIL, and carry warnings on
    PASS (empty if there are none).
  * PREFIX.metrics.tsv: supersample_id, subsample_id, preflight_check, metric_name, metric_value.
    Supersample level (empty subsample_id): reference_rows, reference_targets. Per subsample (its
    feature library): reads_sampled, target_found_fraction, guide_found_fraction,
    guides_detected, result, and per target (metric name suffixed with _<target sequence>):
    target_found_fraction, guide_given_target_fraction, guide_without_target_fraction.
    Fractions are of the reads sampled; guide_given_target_fraction is of the reads with that
    target (NA if none).
  * stdout: one line per library, for the task log.
The exit code is 0 when the check completed (whatever the result), 1 on an input error
(missing/unreadable file, fastq list without the Read1File/Read2File columns the reference needs).

--fastq-list: a DRAGEN fastq-list CSV (columns RGSM, RGTY, Read1File/Read2File; RGTY
  case-insensitive). Only `feature` rows are read, and only rows with RGSM and the needed read
  file(s) set. File paths are resolved as given, then relative to the CSV's directory, then by
  basename in the CSV's directory (ICA/Nextflow stage files by basename, next to the CSV).

Runtime/memory: one pass over the reads; a few seconds per library. The reference is held in
memory (63k rows: ~20 MB).
"""
import argparse
import collections
import csv
import gzip
import os
import sys

CHECK = "feature_barcode_reference"   # preflight_check value in the output TSVs
READS_PER_LIBRARY = 200000   # reads per feature library (thresholds calibrated at this depth)
MIN_READS = 1000             # fewer reads in a library -> FAIL
MIN_GUIDE_FOUND = 0.25       # guides (or targets) found in fewer of the reads -> FAIL
WARN_GUIDE_FOUND = 0.5       # PASS with guides found in fewer of the reads -> warning
MIN_TARGET_FOUND = 0.05      # per target: judged only if this fraction of reads has it (or its guides)
MIN_GUIDE_GIVEN_TARGET = 0.5             # per target: fewer of its reads with a guide -> FAIL
MIN_GUIDE_WITHOUT_TARGET_SHARE = 0.5     # per target: this share of its guides without it -> FAIL
OFFSET_SEARCH = 50           # wrong-position diagnosis: try offsets within +-50 bp of the target
REQUIRED_COLUMNS = ("id", "read", "target", "position", "sequence")
RESULTS_COLUMNS = ("supersample_id", "preflight_check", "preflight_check_result", "preflight_check_notes")
METRICS_COLUMNS = ("supersample_id", "subsample_id", "preflight_check", "metric_name", "metric_value")
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(s):
    return s.translate(COMPLEMENT)[::-1]


# ------------------------------------------------------------------------------------ reference --
def read_reference(path):
    """-> (hooks, n_rows, problems). hooks: {(read, target): {(position, length): {sequence: id}}},
    valid rows only; problems: short strings."""
    with open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        missing = [c for c in REQUIRED_COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            return {}, 0, [f"missing column(s) {', '.join(missing)}"]
        rows = list(reader)
    bad_rows = collections.defaultdict(list)
    hooks = collections.OrderedDict()
    seen_ids, seen_keys = set(), set()
    for n, r in enumerate(rows, start=2):   # line 1 is the header
        rid = (r["id"] or "").strip()
        read = (r["read"] or "").strip().upper()
        target = (r["target"] or "").strip().upper()
        seq = (r["sequence"] or "").strip().upper()
        try:
            pos = int((r["position"] or "").strip())
        except ValueError:
            pos = None
        if not rid:
            bad_rows["empty id"].append(n)
        elif read not in ("R1", "R2"):
            bad_rows["read not R1/R2"].append(n)
        elif not target or set(target) - set("ACGT"):
            bad_rows["target empty or not ACGT"].append(n)
        elif not seq or set(seq) - set("ACGT"):
            bad_rows["sequence empty or not ACGT"].append(n)
        elif pos is None:
            bad_rows["position not an integer"].append(n)
        elif rid in seen_ids:
            bad_rows["duplicate id"].append(n)
        elif (read, target, pos, seq) in seen_keys:
            bad_rows["same read/target/position/sequence as an earlier row"].append(n)
        else:
            seen_ids.add(rid)
            seen_keys.add((read, target, pos, seq))
            hooks.setdefault((read, target), collections.OrderedDict()).setdefault((pos, len(seq)), {})[seq] = rid
    problems = []
    for what, lines in bad_rows.items():
        shown = ", ".join(map(str, lines[:5])) + (f", ... ({len(lines)} rows)" if len(lines) > 5 else "")
        problems.append(f"{what} on line(s) {shown}")
    if not hooks:
        problems.append("no usable rows")
    return hooks, len(rows), problems


# ------------------------------------------------------------------------------------ fastq list --
def load_feature_libraries(path, reads_needed):
    """-> OrderedDict rgsm -> {read ('R1'/'R2'): [paths]} for the fastq list's feature rows."""
    col = {"R1": "Read1File", "R2": "Read2File"}
    with open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        fields = reader.fieldnames or []
        rows = list(reader)
    for c in ["RGSM", "RGTY"] + [col[r] for r in reads_needed]:
        if c not in fields:
            raise ValueError(f"{path}: missing column {c}")
    # abspath, not realpath: Nextflow stages the CSV as a symlink next to the staged FASTQs
    base = os.path.dirname(os.path.abspath(path))

    def resolve(p):
        for cand in (p, os.path.join(base, p), os.path.join(base, os.path.basename(p))):
            if os.path.exists(cand):
                return cand
        raise FileNotFoundError(f"FASTQ not found: {p} (also tried under {base})")

    libs = collections.OrderedDict()
    for r in rows:
        if (r.get("RGTY") or "").strip().lower() != "feature":
            continue
        rgsm = (r.get("RGSM") or "").strip()
        files = {rd: (r.get(col[rd]) or "").strip() for rd in reads_needed}
        if not rgsm or not all(files.values()):
            continue   # incomplete rows: the pipeline drops them too
        lib = libs.setdefault(rgsm, {rd: [] for rd in reads_needed})
        for rd, f in files.items():
            lib[rd].append(resolve(f))
    return collections.OrderedDict(sorted(libs.items()))


def open_fastq(path):
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path)


def iter_seqs(paths, max_reads):
    """Yield up to max_reads sequences, split evenly across the files (a short file's remainder
    goes to the files after it). Same split for R1 and R2 lists of equal-length files, so the
    two stay in step."""
    left = max_reads
    for k, p in enumerate(paths):
        quota = -(-left // (len(paths) - k))  # ceil
        n = 0
        with open_fastq(p) as fh:
            for i, line in enumerate(fh):
                if i % 4 == 1:
                    yield line.strip().upper()
                    n += 1
                    if n >= quota:
                        break
        left -= n
        if left <= 0:
            return


# ------------------------------------------------------------------------------------- analysis --
def grab(s, i, groups):
    """The reference id whose sequence sits at `position` from a target found at s[i], or None."""
    for (pos, length), table in groups.items():
        start = i + pos
        if 0 <= start and start + length <= len(s):
            rid = table.get(s[start:start + length])
            if rid is not None:
                return rid
    return None


def assign(seqs, hooks):
    """Hook and grab. seqs: {'R1'/'R2': sequence}. -> reference id or None."""
    for (read, target), groups in hooks.items():
        i = seqs[read].find(target)
        if i >= 0:
            rid = grab(seqs[read], i, groups)
            if rid is not None:
                return rid
    return None


def find_guide(s, groups):
    """First of a target's sequences anywhere in s -> (start, its position) or None."""
    for (pos, length), table in groups.items():
        for j in range(len(s) - length + 1):
            if s[j:j + length] in table:
                return j, pos
    return None


def scan_library(files, hooks, max_reads):
    """One pass over a library's reads: overall and per-target counts, plus diagnostics."""
    reads_needed = sorted(files)
    all_seqs = collections.defaultdict(set)   # length -> every reference sequence of that length
    for groups in hooks.values():
        for (_, length), table in groups.items():
            all_seqs[length].update(table)
    c = collections.Counter()   # reads, hooked, assigned, rc_assigned
    guides = set()
    found, grabbed, orphan = collections.Counter(), collections.Counter(), collections.Counter()   # per target
    offsets = collections.defaultdict(collections.Counter)    # target -> offset of a reference sequence
    at_target = collections.defaultdict(collections.Counter)  # target -> what reads have in its place
    for pair in zip(*[iter_seqs(files[rd], max_reads) for rd in reads_needed]):
        seqs = dict(zip(reads_needed, pair))
        c["reads"] += 1
        read_rid, read_hooked = None, False
        for (read, target), groups in hooks.items():
            s = seqs[read]
            i = s.find(target)
            if i < 0:
                # one of this target's guides without the target: is the target wrong?
                hit = find_guide(s, groups)
                if hit is not None:
                    orphan[target] += 1
                    start = hit[0] - hit[1]
                    if 0 <= start and start + len(target) <= len(s):
                        at_target[target][s[start:start + len(target)]] += 1
                continue
            read_hooked = True
            found[target] += 1
            rid = grab(s, i, groups)
            if rid is not None:
                grabbed[target] += 1
                read_rid = read_rid or rid
                continue
            # target found, no guide at `position`: where (if anywhere) is a reference sequence?
            for o in range(max(-OFFSET_SEARCH, -i), OFFSET_SEARCH + 1):
                if any(s[i + o:i + o + length] in seqs_l for length, seqs_l in all_seqs.items()):
                    offsets[target][o] += 1
        c["hooked"] += read_hooked
        if read_rid is not None:
            c["assigned"] += 1
            guides.add(read_rid)
        elif not read_hooked and assign({rd: reverse_complement(x) for rd, x in seqs.items()}, hooks) is not None:
            c["rc_assigned"] += 1   # would be assigned if the read were reverse complemented
    return {"counts": c, "guides_detected": len(guides), "found": found, "grabbed": grabbed, "orphan": orphan,
            "offsets": offsets, "at_target": at_target}


def judge(raw, hooks):
    """-> (problems: [short reason], warnings: [short text], metrics: [(name, value)])."""
    n = raw["counts"]["reads"]
    frac = (lambda x: x / n) if n else (lambda x: 0.0)
    target_found, guide_found = frac(raw["counts"]["hooked"]), frac(raw["counts"]["assigned"])
    metrics = [("reads_sampled", n), ("target_found_fraction", target_found),
               ("guide_found_fraction", guide_found), ("guides_detected", raw["guides_detected"])]
    problems = []
    for (_, t), groups in hooks.items():
        found, grabbed, orphan = raw["found"][t], raw["grabbed"][t], raw["orphan"][t]
        metrics += [(f"target_found_fraction_{t}", frac(found)),
                    (f"guide_given_target_fraction_{t}", grabbed / found if found else None),
                    (f"guide_without_target_fraction_{t}", frac(orphan))]
        if n < MIN_READS:
            continue
        positions = sorted({p for (p, _) in groups})
        if frac(orphan) >= MIN_TARGET_FOUND and orphan / (orphan + grabbed) >= MIN_GUIDE_WITHOUT_TARGET_SHARE:
            actual = raw["at_target"][t].most_common(1)
            problems.append(f"the guides of target {t} are in the reads, but without it: wrong target sequence?"
                            + (f" (the reads have {actual[0][0]} there)" if actual else ""))
        elif frac(found) >= MIN_TARGET_FOUND and grabbed / found < MIN_GUIDE_GIVEN_TARGET:
            best = raw["offsets"][t].most_common(1)
            if best and best[0][0] not in positions and best[0][1] >= 0.5 * (found - grabbed):
                problems.append(f"target {t}: its sequences are at position {best[0][0]}, not "
                                f"{'/'.join(map(str, positions))}: wrong position?")
            else:
                problems.append(f"target {t} is in the reads, but not with the reference's sequences: "
                                "reference for another guide library?")
    if n < MIN_READS:
        problems.append(f"too few reads (fewer than {MIN_READS})")
    elif not problems and target_found < MIN_GUIDE_FOUND:
        if frac(raw["counts"]["rc_assigned"]) >= MIN_GUIDE_FOUND:
            problems.append("the reads match only when reverse complemented: reference in the other orientation?")
        else:
            problems.append("the reads don't contain the reference's target(s): reference for another construct, "
                            "or not a guide library?")
    elif not problems and guide_found < MIN_GUIDE_FOUND:
        problems.append(f"a guide is found in under {MIN_GUIDE_FOUND:.0%} of reads")
    warnings = [] if problems or guide_found >= WARN_GUIDE_FOUND else [
        f"guides found in under {WARN_GUIDE_FOUND:.0%} of the feature reads (still above {MIN_GUIDE_FOUND:.0%})"]
    metrics.append(("result", "FAIL" if problems else "PASS"))
    return problems, warnings, metrics


# ------------------------------------------------------------------------------------------ main --
def fmt(v):
    if v is None:
        return "NA"
    if isinstance(v, float):
        return f"{v:.4f}"
    return str(v)


def group_by_text(per_subsample):
    """{subsample: [text, ...]} -> 'Subsample(s) A, B: text1; text2 | Subsample C: text3'."""
    groups = collections.OrderedDict()
    for s, texts in per_subsample.items():
        if texts:
            groups.setdefault(tuple(texts), []).append(s)
    return " | ".join(f"{'Subsamples' if len(ss) > 1 else 'Subsample'} {', '.join(ss)}: {'; '.join(texts)}"
                      for texts, ss in groups.items())


def write_tsv(path, columns, rows):
    with open(path, "w", newline="") as fh:
        fh.write("\t".join(columns) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(x).replace("\t", " ").replace("\n", " ") for x in r) + "\n")


def run(supersample_id, reference, fastq_list, out_prefix):
    hooks, n_rows, ref_problems = read_reference(reference)
    metrics = [("", "reference_rows", n_rows), ("", "reference_targets", len(hooks))]
    libs = load_feature_libraries(fastq_list, sorted({read for read, _ in hooks})) if hooks else {}
    problems, warnings = collections.OrderedDict(), collections.OrderedDict()
    for rgsm, files in libs.items():
        problems[rgsm], warnings[rgsm], lib_metrics = judge(scan_library(files, hooks, READS_PER_LIBRARY), hooks)
        metrics += [(rgsm, name, value) for name, value in lib_metrics]
        print(f"{rgsm}: " + ", ".join(f"{name} {fmt(value)}" for name, value in lib_metrics[:5])
              + "".join(f"; {p}" for p in problems[rgsm] + warnings[rgsm]))
    notes = ([f"Malformed feature barcode reference: {'; '.join(ref_problems)}"] if ref_problems else [])
    if ref_problems or any(problems.values()):
        result = "FAIL"
        notes += [group_by_text(problems)] if any(problems.values()) else []
    elif not libs:
        result, notes = "SKIPPED", ["No feature rows in the fastq list"]
    else:
        result = "PASS"
        notes += [group_by_text(warnings)] if any(warnings.values()) else []
    print(f"result: {result}" + (f" ({' | '.join(notes)})" if notes else ""))
    write_tsv(f"{out_prefix}.results.tsv", RESULTS_COLUMNS, [(supersample_id, CHECK, result, " | ".join(notes))])
    write_tsv(f"{out_prefix}.metrics.tsv", METRICS_COLUMNS,
              [(supersample_id, sub, CHECK, name, value) for sub, name, value in metrics])


def main(argv=None):
    ap = argparse.ArgumentParser(description="Pre-flight check for PIPseq DRAGEN runs: do the feature reads contain "
                                             "the guides of the feature barcode reference (hook and grab)? See the "
                                             "module docstring for details.")
    ap.add_argument("--supersample-id", required=True, help="written into the supersample_id column of the outputs")
    ap.add_argument("--reference", required=True,
                    help="feature barcode reference CSV (id, read, target, position, sequence, ...), as passed to "
                         "DRAGEN")
    ap.add_argument("--fastq-list", required=True, help="DRAGEN fastq-list CSV (RGSM, RGTY, Read1File, Read2File, ...)")
    ap.add_argument("--out-prefix", required=True, help="writes PREFIX.results.tsv and PREFIX.metrics.tsv")
    args = ap.parse_args(argv)
    try:
        run(args.supersample_id, args.reference, args.fastq_list, args.out_prefix)
        return 0
    except (ValueError, OSError, EOFError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
