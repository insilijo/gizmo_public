"""Within-patient z-score must keep negative values of already-log data."""
import numpy as np
import pytest

pytest.importorskip("sklearn")
pytest.importorskip("scipy")
pytest.importorskip("networkx")

from gizmo.inference.projection import _within_patient_zscore


def test_no_log_branch_keeps_negatives_and_zeros():
    rng = np.random.default_rng(0)
    vals = rng.normal(0.0, 1.0, 50)
    vals[0] = 0.0
    data = {"p1": {f"f{i}": float(v) for i, v in enumerate(vals)}}
    out = _within_patient_zscore(data, log_transform=False)["p1"]
    assert len(out) == 50
    z = np.array([out[f"f{i}"] for i in range(50)])
    np.testing.assert_allclose(z, (vals - vals.mean()) / (vals.std() + 1e-9))


def test_log_branch_treats_nonpositive_as_not_detected():
    data = {"p1": {**{f"f{i}": float(i + 1) for i in range(20)}, "zero": 0.0, "neg": -3.0}}
    out = _within_patient_zscore(data, log_transform=True)["p1"]
    assert "zero" not in out and "neg" not in out and len(out) == 20


def test_nonfinite_dropped_and_floor_applies():
    data = {"p1": {"a": np.nan, "b": np.inf, **{f"f{i}": -1.0 * i for i in range(9)}}}
    assert _within_patient_zscore(data, log_transform=False)["p1"] == {}
