"""
Shared test infrastructure for the HDF5 LOS workflow
(scale.py -> hdf2RangeCisPercent.py -> matrix_functions.py).

Builds tiny synthetic cworld-compatible HDF5 fixtures instead of relying on
real Liquid Chromatin Hi-C datasets.
"""
import os
import sys

import h5py
import numpy as np
import pytest

# scale.py / hdf2RangeCisPercent.py both do `import matrix_functions as mf`,
# which only works if their own package directory is on sys.path (this is how
# they are normally invoked as standalone scripts). Add it once here so every
# test module can `import scale`, `import hdf2RangeCisPercent`, and
# `import matrix_functions` directly.
PKG_DIR = os.path.normpath(
    os.path.join(os.path.dirname(__file__), "..", "src", "liquid_chromatin_HiC")
)
if PKG_DIR not in sys.path:
    sys.path.insert(0, PKG_DIR)


def write_hic_hdf5(path, matrix, chrom_index_per_bin, resolution, n_chr_bin_range_rows=24):
    """
    Write a minimal cworld-format Hi-C HDF5 file: 'interactions',
    'bin_positions' (chrom_idx, start, end) and 'chr_bin_range'
    (per-chromosome [start_bin, end_bin]).

    hdf2RangeCisPercent.py hard-codes an hg19/K562-style assumption that
    'chr_bin_range' has (at least) 24 rows -- chr1..chr22, chrX, chrY -- when
    it writes bedGraph output (`f['chr_bin_range'][:][23][0]`). That
    assumption is pre-existing and out of scope for this fix, so this fixture
    builder simply satisfies it: unused chromosome slots are padded with a
    sentinel range that points past the last real bin, so every bin actually
    present in the fixture is still included in the bedGraph output.
    """
    n = matrix.shape[0]
    chrom_index_per_bin = np.asarray(chrom_index_per_bin, dtype=np.int64)

    bin_positions = np.zeros((n, 3), dtype=np.int64)
    bin_positions[:, 0] = chrom_index_per_bin
    running_start = {}
    for i in range(n):
        c = int(chrom_index_per_bin[i])
        start = running_start.get(c, 0)
        bin_positions[i, 1] = start
        bin_positions[i, 2] = start + resolution
        running_start[c] = start + resolution

    chr_bin_range = np.full((n_chr_bin_range_rows, 2), n, dtype=np.int64)
    for c in sorted(set(int(x) for x in chrom_index_per_bin)):
        idx = np.where(chrom_index_per_bin == c)[0]
        chr_bin_range[c] = [idx.min(), idx.max()]

    with h5py.File(path, "w") as f:
        f.create_dataset(
            "interactions", data=matrix.astype("float64"), chunks=True, compression="gzip"
        )
        f.create_dataset("bin_positions", data=bin_positions)
        f.create_dataset("chr_bin_range", data=chr_bin_range)


def deterministic_matrix(n):
    """(n, n) symmetric, NaN-free, hand-computable: M[i, j] = (i + 1) * (j + 1)."""
    idx = np.arange(1, n + 1, dtype=np.float64)
    return np.outer(idx, idx)


@pytest.fixture
def two_chrom_layout():
    """12 bins per chromosome, 2 chromosomes, 10 kb resolution -> 24 bins total."""
    n_per_chrom = 12
    resolution = 10000
    chrom_index_per_bin = np.array([0] * n_per_chrom + [1] * n_per_chrom)
    return chrom_index_per_bin, resolution, n_per_chrom
