import numpy as np
import pytest
from scipy import stats

from nci60_mcp._stats import bh_q_values, correlate_rows, p_values

rng = np.random.default_rng(7)


def _with_gaps(values: np.ndarray, gaps: list[int]) -> np.ndarray:
    out = values.astype(float).copy()
    out[gaps] = np.nan
    return out


@pytest.mark.parametrize("method", ["pearson", "spearman"])
def test_matches_scipy_with_pairwise_complete_lines(method):
    x = _with_gaps(rng.normal(size=60), [0, 7])
    rows = np.vstack([_with_gaps(x * 0.8 + rng.normal(size=60), [3, 7, 20]) for _ in range(5)])
    r, n = correlate_rows(x, rows, method)
    reference = stats.pearsonr if method == "pearson" else stats.spearmanr
    for i, row in enumerate(rows):
        mask = ~np.isnan(row) & ~np.isnan(x)
        expected = reference(x[mask], row[mask])
        assert n[i] == mask.sum() == 56  # lines 0, 3, 7 and 20 are missing in one of the two
        assert r[i] == pytest.approx(expected[0], abs=1e-12)
        assert p_values(r[i : i + 1], n[i : i + 1])[0] == pytest.approx(expected[1], rel=1e-9)


def test_constant_rows_and_too_few_lines_give_nan():
    x = rng.normal(size=60)
    rows = np.vstack([np.zeros(60), _with_gaps(rng.normal(size=60), list(range(58)))])
    r, n = correlate_rows(x, rows)
    assert np.isnan(r).all()
    assert list(n) == [60, 2]
    assert np.isnan(p_values(r, n)).all()


def test_perfect_correlation_has_p_zero():
    x = np.arange(60.0)
    r, n = correlate_rows(x, np.vstack([x * 2, -x]))
    assert list(r) == [1.0, -1.0]
    assert list(p_values(r, n)) == [0.0, 0.0]


def test_bh_q_values_match_a_worked_example():
    # Sorted p: 0.01, 0.03, 0.04, 0.5 with m = 4 give 0.04, 0.06, 0.0533, 0.5, then the running minimum from the top.
    q = bh_q_values(np.array([0.01, 0.04, 0.03, np.nan, 0.5]))
    assert np.isnan(q[3])
    assert q[0] == pytest.approx(0.04)
    assert q[1] == pytest.approx(0.04 * 4 / 3)
    assert q[2] == pytest.approx(0.04 * 4 / 3)
    assert q[4] == pytest.approx(0.5)


def test_constant_profile_with_rounding_noise_is_undefined():
    x = np.full(60, 0.1)  # 0.1 is not exact in binary, so the mean leaves tiny residuals
    r, n = correlate_rows(x, np.vstack([rng.normal(size=60)]))
    assert np.isnan(r[0]) and n[0] == 60
