"""
Tests for cool2RangeCisPercent.py:

1. The `-t` CLI flag used to be `type=bool`, so `-t False` parsed to `True`
   (any non-empty string is truthy). It is now a plain `action='store_true'`
   flag.
2. `_get_mask()` used `dtype=np.bool`, an alias removed in NumPy 1.24+
   (AttributeError). It now uses the builtin `bool`.

The module imports `cooler` and `bioframe` at the top level, which are not
installed in this lightweight test environment and are not needed to
exercise either fix (argument parsing and `_get_mask` only use argparse /
numpy). Both are stubbed in `sys.modules` for the duration of each test.
"""
import argparse
import os
import sys
import types

import numpy as np
import pytest

# cool2RangeCisPercent.py has no package __init__, so it is only importable
# with its own directory on sys.path (how it is normally run as a script).
_PKG_DIR = os.path.normpath(
    os.path.join(os.path.dirname(__file__), "..", "src", "liquid_chromatin_HiC")
)
if _PKG_DIR not in sys.path:
    sys.path.insert(0, _PKG_DIR)


class _StopAtCoolerInit(Exception):
    """Raised by the stubbed cooler.Cooler() so main() stops right after
    argument parsing, before it needs a real .cool file."""


def _install_cooler_stubs(monkeypatch):
    cooler_stub = types.ModuleType("cooler")

    class _FakeCooler:
        def __init__(self, *a, **kw):
            raise _StopAtCoolerInit()

    cooler_stub.Cooler = _FakeCooler
    cooler_stub.tools = types.SimpleNamespace(split=lambda *a, **kw: None)

    bioframe_stub = types.ModuleType("bioframe")

    monkeypatch.setitem(sys.modules, "cooler", cooler_stub)
    monkeypatch.setitem(sys.modules, "bioframe", bioframe_stub)


def _import_module(monkeypatch):
    _install_cooler_stubs(monkeypatch)
    import cool2RangeCisPercent  # noqa: PLC0415 (imported lazily, needs stubs in place first)

    return cool2RangeCisPercent


def _parse_with_real_parser(monkeypatch, argv, mod):
    """
    Run the module's own main() far enough that argparse.ArgumentParser
    (constructed inside main()) parses argv, and capture the resulting
    Namespace -- without needing a real .cool file or refactoring main()
    to expose its parser.
    """
    captured = {}
    real_parse_args = argparse.ArgumentParser.parse_args

    def spy_parse_args(self, *a, **kw):
        ns = real_parse_args(self, *a, **kw)
        captured["args"] = ns
        return ns

    monkeypatch.setattr(argparse.ArgumentParser, "parse_args", spy_parse_args)
    monkeypatch.setattr(sys, "argv", ["cool2RangeCisPercent.py"] + argv)

    with pytest.raises(_StopAtCoolerInit):
        mod.main()

    return captured["args"]


def test_dash_t_default_is_false(monkeypatch):
    mod = _import_module(monkeypatch)
    args = _parse_with_real_parser(monkeypatch, ["-i", "dummy.cool"], mod)
    assert args.t is False


def test_dash_t_flag_present_is_true(monkeypatch):
    mod = _import_module(monkeypatch)
    args = _parse_with_real_parser(monkeypatch, ["-i", "dummy.cool", "-t"], mod)
    assert args.t is True


def test_other_options_still_parse_alongside_dash_t(monkeypatch):
    mod = _import_module(monkeypatch)
    args = _parse_with_real_parser(
        monkeypatch,
        ["-i", "dummy.cool", "-r", "1000000", "-d", "2", "-n", "5.0", "-w", "myweight", "-t"],
        mod,
    )
    assert args.r == 1000000
    assert args.d == 2
    assert args.n == 5.0
    assert args.w == "myweight"
    assert args.t is True


def test_dash_t_no_longer_accepts_a_value(monkeypatch):
    """
    Regression guard for the original bug: with type=bool, `-t False` was
    accepted (and silently parsed to True). With action='store_true', `-t`
    takes no value, so passing one is a parse error.
    """
    mod = _import_module(monkeypatch)
    with pytest.raises(SystemExit):
        _parse_with_real_parser(monkeypatch, ["-i", "dummy.cool", "-t", "False"], mod)


def test_get_mask_runs_under_modern_numpy_and_returns_bool_array(monkeypatch):
    mod = _import_module(monkeypatch)

    n_bins = 30
    chromnames = ["chr1", "chr2", "chr3"]
    offsets = {"chr1": 0, "chr2": 10, "chr3": 20}
    cis_range_size = 3

    bias = np.ones(n_bins)
    bias[15] = np.nan  # a balancing-filtered bin

    mask = mod._get_mask(
        n_bins=n_bins,
        max_nan=2,
        bias=bias,
        chromnames=chromnames,
        chrom_offsets=lambda name: offsets[name],
        cis_range_size=cis_range_size,
    )

    assert mask.dtype == np.dtype(bool)
    assert mask.shape == (n_bins,)
    # interior of chr1, away from its edges -> unmasked
    assert mask[5] == False  # noqa: E712
    # balancing-filtered bin must stay masked regardless of position
    assert mask[15] == True  # noqa: E712


def test_get_mask_values_match_dtype_np_bool_equivalent(monkeypatch):
    """
    `dtype=bool` and the removed `dtype=np.bool` were always aliases of the
    same underlying NumPy boolean dtype: this fix changes spelling, not
    values. Compare against a mask array built the old way to confirm.
    """
    mod = _import_module(monkeypatch)

    n_bins = 30
    chromnames = ["chr1", "chr2", "chr3"]
    offsets = {"chr1": 0, "chr2": 10, "chr3": 20}
    bias = np.ones(n_bins)
    bias[[4, 22]] = np.nan

    mask = mod._get_mask(
        n_bins=n_bins,
        max_nan=1,
        bias=bias,
        chromnames=chromnames,
        chrom_offsets=lambda name: offsets[name],
        cis_range_size=3,
    )

    old_style_ones = np.ones(n_bins, dtype=np.bool_)  # np.bool_ remains the real dtype
    assert mask.dtype == old_style_ones.dtype
