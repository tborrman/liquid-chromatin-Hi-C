"""
Tests for matrix_functions.get_cis_percent_range(), the function at the core
of the README-documented `hdf2RangeCisPercent.py` workflow.

On Python 2, `dist = (r / resolution) / 2` used classic int/int -> int
division, so `dist` was a plain integer bin offset. On Python 3, `/` is
always true division, so `dist` became a float and any use of it as an array
index or slice bound (`row[i-dist:i+dist]`, `bin_positions[i-dist, 0]`)
raised IndexError/TypeError before a single value could be computed. These
tests exercise that exact code path against independently hand-calculated
expected values.
"""
import math

import numpy as np
import pytest

import matrix_functions as mf

from conftest import deterministic_matrix, write_hic_hdf5


def test_get_cis_percent_range_interior_bin_matches_hand_calculation(tmp_path, two_chrom_layout):
    chrom_index_per_bin, resolution, n_per_chrom = two_chrom_layout
    n = len(chrom_index_per_bin)
    matrix = deterministic_matrix(n)  # M[i, j] = (i + 1) * (j + 1), no NaNs

    path = tmp_path / "interior.hdf5"
    write_hic_hdf5(path, matrix, chrom_index_per_bin, resolution)

    r = 60000  # 6 bins at 10 kb resolution -> dist = (60000 // 10000) // 2 = 3
    p = 0.10
    i0 = 5  # well inside chrom0 (bins 0-11): window [2:8] never leaves the chromosome

    expected_cis = matrix[i0, i0 - 3 : i0 + 3].sum()
    expected_total = matrix[i0, :].sum()
    expected_pct = (expected_cis / expected_total) * 100

    import h5py

    with h5py.File(path, "r") as f:
        # This call is also the Python 3 division regression guard: prior to
        # the floor-division fix, `dist` was a float here and this line
        # raised IndexError before returning anything at all.
        cp = mf.get_cis_percent_range(f, r, p)

    assert len(cp) == n
    assert math.isclose(cp[i0], expected_pct, rel_tol=1e-9)


@pytest.mark.parametrize(
    "i0,reason",
    [
        (1, "start of genome: window would reach before bin 0"),
        (23, "end of genome: window would reach past the last bin"),
        (12, "start of chr2: window would reach back into chr1"),
        (11, "end of chr1: window would reach forward into chr2"),
    ],
)
def test_get_cis_percent_range_boundaries_are_nan(tmp_path, two_chrom_layout, i0, reason):
    chrom_index_per_bin, resolution, n_per_chrom = two_chrom_layout
    n = len(chrom_index_per_bin)
    matrix = deterministic_matrix(n)

    path = tmp_path / "boundary.hdf5"
    write_hic_hdf5(path, matrix, chrom_index_per_bin, resolution)

    import h5py

    with h5py.File(path, "r") as f:
        cp = mf.get_cis_percent_range(f, r=60000, p=0.10)

    assert math.isnan(cp[i0]), reason


def test_get_cis_percent_range_fully_nan_row_is_nan(tmp_path):
    n = 10
    resolution = 10000
    chrom_index_per_bin = np.zeros(n, dtype=np.int64)  # single chromosome
    matrix = deterministic_matrix(n)
    matrix[5, :] = np.nan
    matrix[:, 5] = np.nan

    path = tmp_path / "nan_row.hdf5"
    write_hic_hdf5(path, matrix, chrom_index_per_bin, resolution)

    import h5py

    with h5py.File(path, "r") as f:
        cp = mf.get_cis_percent_range(f, r=60000, p=0.10)

    assert math.isnan(cp[5])


def test_get_cis_percent_range_nan_threshold_in_window(tmp_path, two_chrom_layout):
    """
    window size = r // resolution = 6 bins, so with p=0.5 the allowed-NaN
    threshold max_NAs = 6 * 0.5 = 3. One NaN in the window should still
    produce a value (nansum over the rest); four should push it to NaN.
    """
    chrom_index_per_bin, resolution, n_per_chrom = two_chrom_layout
    n = len(chrom_index_per_bin)
    i0 = 5  # window is row[2:8]
    r, p = 60000, 0.5

    import h5py

    # 1 NaN in-window (<= max_NAs=3): still produces a numeric percentage
    matrix_ok = deterministic_matrix(n)
    matrix_ok[i0, 3] = np.nan
    path_ok = tmp_path / "under_threshold.hdf5"
    write_hic_hdf5(path_ok, matrix_ok, chrom_index_per_bin, resolution)

    expected_cis = np.nansum(matrix_ok[i0, i0 - 3 : i0 + 3])
    expected_total = np.nansum(matrix_ok[i0, :])
    expected_pct = (expected_cis / expected_total) * 100

    with h5py.File(path_ok, "r") as f:
        cp_ok = mf.get_cis_percent_range(f, r, p)
    assert math.isclose(cp_ok[i0], expected_pct, rel_tol=1e-9)

    # 4 NaNs in-window (> max_NAs=3): NaN
    matrix_over = deterministic_matrix(n)
    matrix_over[i0, 2:6] = np.nan
    path_over = tmp_path / "over_threshold.hdf5"
    write_hic_hdf5(path_over, matrix_over, chrom_index_per_bin, resolution)

    with h5py.File(path_over, "r") as f:
        cp_over = mf.get_cis_percent_range(f, r, p)
    assert math.isnan(cp_over[i0])


def test_get_cis_percent_range_realistic_default_range(tmp_path):
    """
    Uses the literal CLI default (`-r 6000000`, i.e. 6 Mb) against a coarser
    1 Mb resolution so the fixture stays tiny: dist = (6_000_000 // 1_000_000)
    // 2 = 3, same shape as the finer-resolution tests above.
    """
    n_per_chrom = 10
    resolution = 1_000_000
    chrom_index_per_bin = np.array([0] * n_per_chrom + [1] * n_per_chrom)
    n = len(chrom_index_per_bin)
    matrix = deterministic_matrix(n)

    path = tmp_path / "default_range.hdf5"
    write_hic_hdf5(path, matrix, chrom_index_per_bin, resolution)

    i0 = 5
    expected_cis = matrix[i0, i0 - 3 : i0 + 3].sum()
    expected_total = matrix[i0, :].sum()
    expected_pct = (expected_cis / expected_total) * 100

    import h5py

    with h5py.File(path, "r") as f:
        cp = mf.get_cis_percent_range(f, r=6_000_000, p=0.10)

    assert math.isclose(cp[i0], expected_pct, rel_tol=1e-9)
