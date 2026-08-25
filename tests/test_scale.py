"""
Tests for scale.py: scale a Hi-C matrix so the all-x-all upper-triangle total
equals 1 billion reads. Also exercises the Python 2 print-statement fix
(scale.py exits via `print(...)` + `sys.exit()` on a bad file extension).
"""
import math

import h5py
import numpy as np
import pytest

import scale
import matrix_functions as mf

from conftest import deterministic_matrix, write_hic_hdf5


def test_all_x_all_total_reads_matches_independent_upper_triangle_sum(tmp_path):
    n = 6
    matrix = deterministic_matrix(n)  # M[i, j] = (i + 1) * (j + 1)
    chrom_index_per_bin = np.zeros(n, dtype=np.int64)
    path = tmp_path / "allxall.hdf5"
    write_hic_hdf5(path, matrix, chrom_index_per_bin, resolution=10000)

    # Independently sum the upper triangle including the diagonal, without
    # using np.triu (what matrix_functions.total_reads uses internally).
    expected_total = sum(matrix[i, j] for i in range(n) for j in range(i, n))

    total = scale.all_x_all_total_reads(str(path))
    assert math.isclose(total, expected_total, rel_tol=1e-12)


def test_scale_matrix_by_factor_hits_target_and_preserves_metadata(tmp_path):
    n = 6
    matrix = deterministic_matrix(n)
    chrom_index_per_bin = np.array([0, 0, 0, 1, 1, 1], dtype=np.int64)
    resolution = 10000
    path = tmp_path / "control.hdf5"
    write_hic_hdf5(path, matrix, chrom_index_per_bin, resolution)

    total_reads = scale.all_x_all_total_reads(str(path))
    scale_factor = 1_000_000_000.0 / total_reads

    scaled_path = scale.scaleMatrixbyFactor(str(path), scale_factor)

    expected_name = str(path)[:-5] + "_scaleBy_" + str(round(scale_factor, 2)) + ".hdf5"
    assert scaled_path == expected_name

    with h5py.File(path, "r") as f_orig, h5py.File(scaled_path, "r") as f_scaled:
        orig_matrix = f_orig["interactions"][:]
        scaled_matrix = f_scaled["interactions"][:]
        np.testing.assert_allclose(scaled_matrix, orig_matrix * scale_factor)

        # bin_positions / chr_bin_range must survive untouched: downstream
        # code (get_cis_percent_range, the bedGraph writer) depends on them.
        np.testing.assert_array_equal(f_orig["bin_positions"][:], f_scaled["bin_positions"][:])
        np.testing.assert_array_equal(f_orig["chr_bin_range"][:], f_scaled["chr_bin_range"][:])

    new_total = mf.total_reads(scaled_matrix)
    assert math.isclose(new_total, 1_000_000_000.0, rel_tol=1e-6)


def test_all_x_all_total_reads_rejects_wrong_extension(tmp_path, capsys):
    bad_path = tmp_path / "not_hdf5.txt"
    bad_path.write_text("not a real hdf5 file")

    with pytest.raises(SystemExit):
        scale.all_x_all_total_reads(str(bad_path))

    # Regression check for the print-statement -> print() conversion: this
    # must still reach stdout as ordinary text under Python 3.
    assert "ERROR: wrong file extension" in capsys.readouterr().out
