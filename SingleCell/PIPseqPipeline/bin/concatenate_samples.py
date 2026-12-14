#!/usr/bin/env python3
"""Concatenate per-subsample DRAGEN scRNA matrices into supersample-level AnnData files.

Memory strategy
---------------
No subsample's matrix is ever loaded whole. Each subsample's counts are streamed, in row
blocks of bounded size, out of the cells x features CSR matrix DRAGEN already writes as
``<subsample>.scRNA.filtered.h5ad`` into an uncompressed temporary .h5ad (plus a
CRISPR-features-only temporary .h5ad). The temporary files are then concatenated with
``anndata.experimental.concat_on_disk``, which also streams row blocks, and finally re-written
gzip-compressed in bounded slices. Peak memory is therefore a small constant (a few GB), not a
function of subsample size or count. (Parsing the 10x ``.mtx.gz`` with scanpy/scipy instead, as
this script used to, costs ~76 bytes per non-zero for the largest subsample: ~55 GB for a
712M-non-zero M1 subsample.)

``obs``/``var`` are still built by ``sc.read_10x_mtx`` from DRAGEN's barcodes/features files, so
feature names, ``gene_ids``/``feature_types`` and the de-duplication of repeated gene symbols are
unchanged; DRAGEN's h5ad has no ``feature_types`` and de-duplicates names differently. Only
``X`` comes from the h5ad, and only after it is checked against the ``.mtx.gz`` (see
``check_dragen_h5ad``): DRAGEN 4.6.0 pre-release builds wrote that h5ad with 1-based column
indices, silently shifting every count one feature to the right.

The resulting files are identical (obs, var, X) to what ``anndata.concat(..., join='outer',
merge='same', label='subsample_id', keys=..., index_unique='_')`` followed by ``write_h5ad``
would produce from the 10x triplets; this equivalence was verified on the CRISPR
sublibraries of a T100 run and, for the h5ad-streaming read, on DRAGEN 4.6.2 output.
"""

import argparse
import gzip
import itertools
import shutil
import sys
import tempfile
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import scanpy as sc
import scipy.sparse as sp
from anndata.experimental import concat_on_disk
from anndata.io import read_elem, sparse_dataset, write_elem

sc.settings.n_jobs = -1

CRISPR_FEATURE_TYPE = 'CRISPR Direct Capture'
SUBSAMPLE_LABEL = 'subsample_id'
INDEX_UNIQUE = '_'
# Number of array elements copied per slice when recompressing X (~80-160 MB per slice).
RECOMPRESS_CHUNK_ELEMS = 20_000_000
# Cells per block when streaming a DRAGEN h5ad (~25M non-zeros, ~200 MB, for M1-depth cells).
STREAM_BLOCK_CELLS = 5_000
# Number of leading .mtx.gz entries that every DRAGEN h5ad is cross-checked against.
MTX_CROSSCHECK_ENTRIES = 200_000


def parse_args():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Concatenate multiple subsamples using AnnData"
    )
    parser.add_argument(
        "--h5ads",
        type=str,
        nargs='+',
        required=True,
        help="Paths to DRAGEN's filtered .h5ad files (the counts are read from these)"
    )
    parser.add_argument(
        "--matrices",
        type=str,
        nargs='+',
        required=True,
        help="Paths to filtered .mtx.gz files (only their header and first entries are read, "
             "to check the corresponding .h5ad)"
    )
    parser.add_argument(
        "--barcodes",
        type=str,
        nargs='+',
        required=True,
        help="Paths to filtered barcodes files"
    )
    parser.add_argument(
        "--features",
        type=str,
        nargs='+',
        required=True,
        help="Paths to filtered features files"
    )
    parser.add_argument(
        "--subsample-ids",
        type=str,
        required=True,
        help="Comma-separated list of subsample IDs"
    )
    parser.add_argument(
        "--supersample-basename",
        type=str,
        required=True,
        help="Basename for output files"
    )
    return parser.parse_args()


def read_mtx_header(matrix):
    """Return (banner line, n_features, n_cells, nnz) of a 10x features x cells .mtx.gz."""
    with gzip.open(matrix, 'rt') as f:
        banner = f.readline()
        for line in f:
            if not line.startswith('%'):
                n_features, n_cells, nnz = (int(v) for v in line.split())
                return banner, n_features, n_cells, nnz
    raise ValueError(f"{matrix}: no dimension line found")


def read_obs_var(matrix, barcodes, features):
    """Build obs/var exactly as ``sc.read_10x_mtx`` would for this 10x triplet, without reading
    any counts: read_10x_mtx is handed the real barcodes/features files plus a header-only
    .mtx with the real dimensions and zero entries. Returns (obs, var, nnz from the header)."""
    banner, n_features, n_cells, nnz = read_mtx_header(matrix)
    # scanpy expects the three files in one directory with these exact names
    with tempfile.TemporaryDirectory() as tmpdir:
        with gzip.open(f"{tmpdir}/matrix.mtx.gz", 'wt') as f:
            f.write(banner)
            f.write(f"{n_features} {n_cells} 0\n")
        shutil.copy(barcodes, f"{tmpdir}/barcodes.tsv.gz")
        shutil.copy(features, f"{tmpdir}/features.tsv.gz")
        adata = sc.read_10x_mtx(tmpdir, var_names='gene_symbols', gex_only=False, cache=False)
    return adata.obs, adata.var, nnz


def check_dragen_h5ad(X, src, obs, var, mtx_nnz, h5ad, matrix, n_entries=MTX_CROSSCHECK_ENTRIES):
    """Fail unless DRAGEN's h5ad holds the same matrix as its 10x triplet: same shape, cell
    barcodes, feature IDs and number of non-zeros, and the same counts for the cells covered by
    the first `n_entries` .mtx.gz entries. DRAGEN 4.6.0 pre-releases wrote this h5ad with
    1-based feature indices, which shifts every count one feature to the right and fails the
    count comparison on the first cell."""
    if X.shape != (len(obs), len(var)):
        raise ValueError(f"{h5ad}: X shape {X.shape} != {(len(obs), len(var))} from the 10x triplet")
    if not np.array_equal(read_elem(src['obs']).index, obs.index):
        raise ValueError(f"{h5ad}: cell barcodes differ from the 10x barcodes file")
    if not np.array_equal(read_elem(src['var'])['gene_ids'], var['gene_ids']):
        raise ValueError(f"{h5ad}: feature IDs differ from the 10x features file")
    if src['X/indices'].shape[0] != mtx_nnz:
        raise ValueError(f"{h5ad}: {src['X/indices'].shape[0]} non-zeros, but {matrix} has {mtx_nnz}")

    # The .mtx is features x cells, 1-based, and DRAGEN writes it sorted by cell, so the
    # first entries cover the first few cells completely (all but the last one seen).
    with gzip.open(matrix, 'rt') as f:
        lines = list(itertools.islice((l for l in f if not l.startswith('%')), 1, n_entries + 1))
    feature, cell, count = np.loadtxt(lines, ndmin=2).T
    if np.any(np.diff(cell) < 0):
        raise ValueError(f"{matrix} is not sorted by cell; can't compare it with {h5ad}")
    n_cells = int(cell[-1]) - 1
    complete = cell <= n_cells
    expected = sp.csr_matrix(
        (count[complete], (cell[complete].astype(int) - 1, feature[complete].astype(int) - 1)),
        shape=(n_cells, len(var)),
    )
    if (X[:n_cells] != expected).nnz:
        raise ValueError(f"{h5ad}: counts of the first {n_cells} cells differ from {matrix} "
                         "(e.g. 1-based feature indices)")


def stream_subsample(h5ad, matrix, barcodes, features, full_out, crispr_out):
    """Write one subsample as an uncompressed .h5ad (`full_out`) plus its CRISPR-features-only
    subset (`crispr_out`), copying X from DRAGEN's h5ad STREAM_BLOCK_CELLS cells at a time.
    Returns (n_obs, n_vars)."""
    obs, var, mtx_nnz = read_obs_var(matrix, barcodes, features)
    crispr_mask = (var['feature_types'] == CRISPR_FEATURE_TYPE).values

    # anndata writes everything but X (and, as before, turns string columns such as
    # feature_types into categoricals); X is then appended block by block.
    ad.AnnData(obs=obs, var=var).write_h5ad(full_out)
    ad.AnnData(obs=obs, var=var[crispr_mask]).write_h5ad(crispr_out)

    with h5py.File(h5ad, 'r') as src, h5py.File(full_out, 'a') as fo, h5py.File(crispr_out, 'a') as co:
        X = sparse_dataset(src['X'])
        check_dragen_h5ad(X, src, obs, var, mtx_nnz, h5ad, matrix)
        for start in range(0, len(obs), STREAM_BLOCK_CELLS):
            block = X[start:start + STREAM_BLOCK_CELLS].astype(np.float32)
            block.check_format(full_check=True)  # indices in range, consistent indptr
            if not block.has_canonical_format:
                raise ValueError(f"{h5ad}: unsorted or duplicate feature indices near cell {start}")
            for out, b in ((fo, block), (co, block[:, crispr_mask])):
                if start == 0:
                    write_elem(out, 'X', b)
                else:
                    sparse_dataset(out['X']).append(b)
    return len(obs), len(var)


def concat_h5ad_files_on_disk(in_files, keys, out_file):
    """On-disk equivalent of
    ad.concat(adatas, join='outer', merge='same', label=SUBSAMPLE_LABEL, keys=keys, index_unique=INDEX_UNIQUE).

    A single input is copied through unchanged (no label column, no index suffix), matching
    what the in-memory code path used to do when it skipped concatenation for one subsample.

    anndata 0.11.x has a bug in concat_on_disk(merge='same'): it re-reads `var` as a mapping and
    overwrites `/var` in the output with a broken object. So we concatenate with merge=None (which
    writes a `var` with the right index but no columns) and then compute the merged `var` columns
    ourselves, with the exact same semantics, by running the in-memory ad.concat on var-only
    AnnData objects (tiny: no X) and writing the result into the output file.
    """
    if len(in_files) == 1:
        shutil.copy(in_files[0], out_file)
        return

    concat_on_disk(
        in_files, out_file,
        join='outer', merge=None, label=SUBSAMPLE_LABEL, keys=keys, index_unique=INDEX_UNIQUE,
    )

    var_only = []
    for f in in_files:
        with h5py.File(f, 'r') as h:
            var_only.append(ad.AnnData(var=read_elem(h['var'])))
    merged_var = ad.concat(var_only, join='outer', merge='same').var

    with h5py.File(out_file, 'a') as h:
        out_var_names = read_elem(h['var']).index
        del h['var']
        write_elem(h, 'var', merged_var.loc[out_var_names])


def write_compressed_copy(src, dst, chunk=RECOMPRESS_CHUNK_ELEMS):
    """Copy h5ad `src` to `dst`, gzip-compressing the sparse X arrays slice by slice.

    concat_on_disk has no compression option, so its output is written uncompressed; this pass
    produces the same gzip-compressed file layout that write_h5ad(compression='gzip') used to,
    without ever loading X into memory (the CSR data/indices/indptr arrays are copied in bounded
    slices). Everything other than X (obs, var, ...) is small, so it is simply read and re-written
    through anndata's own element writer with compression.
    """
    dataset_kwargs = dict(compression='gzip')
    with h5py.File(src, 'r') as fi, h5py.File(dst, 'w') as fo:
        fo.attrs.update(fi.attrs)
        for key in fi:
            if key != 'X':
                write_elem(fo, key, read_elem(fi[key]), dataset_kwargs=dataset_kwargs)
        x_in = fi['X']
        x_out = fo.create_group('X')
        x_out.attrs.update(x_in.attrs)
        for name in x_in:
            d_in = x_in[name]
            d_out = x_out.create_dataset(
                name, shape=d_in.shape, dtype=d_in.dtype, maxshape=(None,), **dataset_kwargs
            )
            d_out.attrs.update(d_in.attrs)
            for start in range(0, d_in.shape[0], chunk):
                d_out[start:start + chunk] = d_in[start:start + chunk]


def main():
    """Main execution function."""
    args = parse_args()
    try:
        print(f"Concatenating {len(args.matrices)} subsamples...")

        subsample_ids = args.subsample_ids.split(',')

        if not (len(args.h5ads) == len(args.matrices) == len(args.barcodes) == len(args.features)):
            raise ValueError("Number of h5ad, matrix, barcode, and feature files must match")

        if len(args.matrices) != len(subsample_ids):
            raise ValueError("Number of files must match number of subsample IDs")

        if len(subsample_ids) == 0:
            raise ValueError("No subsamples found")

        output_path = f"{args.supersample_basename}.h5ad"
        crispr_output_path = f"{args.supersample_basename}.crispr.h5ad"

        # Temporary files go into the task's working directory (not /tmp), which is where the
        # scratch space allocated to this process lives.
        with tempfile.TemporaryDirectory(dir='.', prefix='concat_tmp_') as tmpdir:
            tmpdir = Path(tmpdir)
            full_files, crispr_files = [], []

            # Stream each subsample from DRAGEN's h5ad into temporary full and CRISPR-only files
            for subsample_id, h5ad, matrix, barcode, feature in zip(
                subsample_ids, args.h5ads, args.matrices, args.barcodes, args.features
            ):
                print(f"Reading subsample {subsample_id} from {h5ad}...")
                full_file = tmpdir / f"{subsample_id}.h5ad"
                crispr_file = tmpdir / f"{subsample_id}.crispr.h5ad"
                n_obs, n_vars = stream_subsample(h5ad, matrix, barcode, feature, full_file, crispr_file)
                print(f"subsample {subsample_id}: {n_obs} cells, {n_vars} features")
                full_files.append(full_file)
                crispr_files.append(crispr_file)

            print(f"\nConcatenating {len(full_files)} subsamples on disk...")
            concat_file = tmpdir / "concatenated.h5ad"
            concat_crispr_file = tmpdir / "concatenated.crispr.h5ad"
            concat_h5ad_files_on_disk(full_files, subsample_ids, concat_file)
            concat_h5ad_files_on_disk(crispr_files, subsample_ids, concat_crispr_file)

            with h5py.File(concat_file, 'r') as h:
                n_obs, n_vars = h['X'].attrs['shape']
            print(f"Concatenated dataset: {n_obs} cells, {n_vars} features")

            print(f"Writing data to {output_path}...")
            write_compressed_copy(concat_file, output_path)
            print(f"Writing CRISPR data to {crispr_output_path}...")
            write_compressed_copy(concat_crispr_file, crispr_output_path)

        print("\n✓ Concatenation completed successfully")
        return 0

    except Exception as e:
        print(f"\n✗ Error during concatenation: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    sys.exit(main())
