"""Tests for the PyMC optimal-reference-size model.

These exercise :func:`find_optimal_quantile` on real read-length distributions
from the EXP25 reference-extension sweep (non-sheared "genomic" vs Covaris-sheared
ATCC *E. coli* DNA), i.e. the same inputs used in the manuscript, rather than on
synthetic reads.
"""

import pathlib

import numpy as np
import pytest

from src.simulation_model import (
    find_optimal_quantile,
    find_optimal_quantile_per_barcode,
)

DATA = pathlib.Path(__file__).parent / "data"


def _sweep_reads(condition: str) -> np.ndarray:
    """Read lengths (bp) from the EXP25 sweep, pooled across barcodes."""
    return np.loadtxt(DATA / f"exp25_{condition}_reads.txt").astype(np.int64)


@pytest.fixture(scope="module")
def genomic_reads():
    return _sweep_reads("genomic")


@pytest.fixture(scope="module")
def sheared_reads():
    return _sweep_reads("sheared")


@pytest.fixture(scope="module")
def genomic_result(genomic_reads):
    return find_optimal_quantile(genomic_reads, 400)


@pytest.fixture(scope="module")
def sheared_result(sheared_reads):
    return find_optimal_quantile(sheared_reads, 400)


def test_returns_expected_contract(genomic_result):
    assert set(genomic_result) == {"q_max", "ext_length"}
    assert isinstance(genomic_result["ext_length"], int)
    assert isinstance(genomic_result["q_max"], float)
    assert 0.0 < genomic_result["q_max"] < 1.0
    assert genomic_result["ext_length"] > 0


def test_deterministic(genomic_reads, genomic_result):
    # Same input and same seed must give the same optimum.
    assert find_optimal_quantile(genomic_reads, 400) == genomic_result


def test_genomic_extends_more_than_sheared(genomic_result, sheared_result):
    # The model's central prediction (and the EXP25 result): longer, non-sheared
    # reads support a larger reference extension than short, sheared reads.
    assert genomic_result["ext_length"] > sheared_result["ext_length"]


def test_per_barcode_wrapper(genomic_reads, sheared_reads):
    barcodes = {
        "barcode01": genomic_reads,
        "barcode02": sheared_reads,
        "barcode03": np.array([], dtype=np.int64),
    }
    out = find_optimal_quantile_per_barcode(barcodes, 400)
    assert set(out) == set(barcodes)
    # A barcode with no reads maps to the sentinel value.
    assert out["barcode03"]["ext_length"] == 0
    assert np.isnan(out["barcode03"]["q_max"])
    for barcode in ("barcode01", "barcode02"):
        assert set(out[barcode]) == {"q_max", "ext_length"}
        assert out[barcode]["ext_length"] > 0
