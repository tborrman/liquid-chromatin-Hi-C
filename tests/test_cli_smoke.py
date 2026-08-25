"""
End-to-end smoke tests: run scale.py and hdf2RangeCisPercent.py as real
subprocesses (as README documents them) against tiny synthetic HDF5 fixtures,
and check the files they produce.
"""
import math
import os
import subprocess
import sys

import h5py
import numpy as np

from conftest import PKG_DIR, deterministic_matrix, write_hic_hdf5

SCALE_PY = os.path.join(PKG_DIR, "scale.py")
HDF2RANGECISPERCENT_PY = os.path.join(PKG_DIR, "hdf2RangeCisPercent.py")


def run_script(script_path, args, cwd):
    result = subprocess.run(
        [sys.executable, script_path] + args,
        capture_output=True,
        text=True,
        cwd=str(cwd),
    )
    assert result.returncode == 0, (
        f"{os.path.basename(script_path)} exited {result.returncode}\n"
        f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
    )
    return result


def test_scale_cli_end_to_end(tmp_path):
    n = 6
    matrix = deterministic_matrix(n)
    chrom_index_per_bin = np.zeros(n, dtype=np.int64)
    h5_path = tmp_path / "control.hdf5"
    write_hic_hdf5(h5_path, matrix, chrom_index_per_bin, resolution=10000)

    expected_total = sum(matrix[i, j] for i in range(n) for j in range(i, n))
    expected_factor = 1_000_000_000.0 / expected_total
    expected_out = tmp_path / (
        "control_scaleBy_" + str(round(expected_factor, 2)) + ".hdf5"
    )

    result = run_script(SCALE_PY, ["-i", str(h5_path)], cwd=tmp_path)
    assert "scaling completed" in result.stdout

    assert expected_out.exists()
    with h5py.File(expected_out, "r") as f:
        np.testing.assert_allclose(f["interactions"][:], matrix * expected_factor)


def test_hdf2rangecispercent_cli_end_to_end(tmp_path):
    n_per_chrom = 10
    resolution = 200_000
    r = 1_000_000  # dist = (1_000_000 // 200_000) // 2 = 2
    chrom_index_per_bin = np.array([0] * n_per_chrom + [1] * n_per_chrom)
    n = len(chrom_index_per_bin)
    matrix = deterministic_matrix(n)

    h5_path = tmp_path / "predigest.hdf5"
    write_hic_hdf5(h5_path, matrix, chrom_index_per_bin, resolution)

    run_script(HDF2RANGECISPERCENT_PY, ["-i", str(h5_path), "-r", str(r)], cwd=tmp_path)

    out_path = tmp_path / "predigest_range1Mb_cispercent.bedGraph"
    assert out_path.exists()

    lines = out_path.read_text().strip().split("\n")
    assert len(lines) == n

    fields = [line.split("\t") for line in lines]
    assert fields[0][0] == "chr1"
    assert fields[n_per_chrom][0] == "chr2"

    # bin 0 is at the very start of the genome -> NaN; a mid-chromosome bin
    # has a fully-defined cis window -> a finite percentage.
    assert fields[0][3] == "nan"
    interior = fields[5]
    assert interior[3] != "nan"
    assert 0.0 <= float(interior[3]) <= 100.0


def test_hdf2rangecispercent_cli_preserves_legacy_mb_filename_flooring(tmp_path):
    """
    args.r // 1_000_000 reproduces the original Python 2 filename truncation
    for sub-1 Mb ranges (e.g. -r 60000 historically produced
    '..._range0Mb_...', not '..._range0.06Mb_...' or an error). This test
    locks in that pre-existing, intentionally-unchanged naming quirk.
    """
    n_per_chrom = 12
    resolution = 10_000
    chrom_index_per_bin = np.array([0] * n_per_chrom + [1] * n_per_chrom)
    n = len(chrom_index_per_bin)
    matrix = deterministic_matrix(n)

    h5_path = tmp_path / "small_range.hdf5"
    write_hic_hdf5(h5_path, matrix, chrom_index_per_bin, resolution)

    run_script(HDF2RANGECISPERCENT_PY, ["-i", str(h5_path), "-r", "60000"], cwd=tmp_path)

    assert (tmp_path / "small_range_range0Mb_cispercent.bedGraph").exists()
