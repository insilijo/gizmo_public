"""Pin the single β/α definition used by GIZMO Paper 1 (§2.3, §7.3)."""
import numpy as np
import pytest

pytest.importorskip("sklearn")
pytest.importorskip("scipy")
pytest.importorskip("networkx")

from gizmo.inference.projection import decompose_beta_alpha


def _inputs(seed=0, n_pat=40, n_nodes=500):
    rng = np.random.default_rng(seed)
    pr = rng.pareto(1.5, n_nodes) + 1.0
    x = np.log10(pr / pr.sum())
    F = np.abs(rng.normal(size=(n_pat, n_nodes)))
    F *= (1 + 0.3 * rng.normal(size=(n_pat, 1))) ** 2
    return F, x


def test_beta_matches_documented_formula():
    F, x = _inputs()
    beta, _, _, _ = decompose_beta_alpha(F, x, n_components=3)
    Fu = F / np.linalg.norm(F, axis=1, keepdims=True)
    xc = x - x.mean()
    expected = ((Fu - Fu.mean(axis=1, keepdims=True)) @ xc) / (xc @ xc)
    np.testing.assert_allclose(beta, expected, rtol=1e-6)


def test_beta_invariant_to_scale_and_log_offset():
    F, x = _inputs()
    b0, a0, _, _ = decompose_beta_alpha(F, x, n_components=3)
    b1, a1, _, _ = decompose_beta_alpha(F * 7.0, x, n_components=3)
    b2, a2, _, _ = decompose_beta_alpha(F, x + 3.0, n_components=3)
    np.testing.assert_allclose(b1, b0, atol=1e-12)
    np.testing.assert_allclose(b2, b0, atol=1e-12)
    np.testing.assert_allclose(a1, a0, atol=1e-12)
    np.testing.assert_allclose(a2, a0, atol=1e-12)


def test_not_the_raw_inner_product():
    """Guard against the paper5 hand-rolled β (F @ x/‖x‖), which tracks ‖F‖."""
    F, x = _inputs(n_pat=200)
    beta, _, _, _ = decompose_beta_alpha(F, x, n_components=3)
    raw = F @ (x / np.linalg.norm(x))
    assert (raw < 0).all()
    assert abs(np.corrcoef(beta, raw)[0, 1]) < 0.5
