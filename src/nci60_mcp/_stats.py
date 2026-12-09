"""Correlations across the NCI-60 panel with pairwise-complete cell lines, p-values and Benjamini-Hochberg q-values."""

from __future__ import annotations

from typing import Literal

import numpy as np

# scipy is imported inside the two functions that use it. Importing scipy.stats and scipy.special when the server
# starts more than doubled its start-up time (about 0.8 s against 0.3 s, measured on 2026-12-09).

Method = Literal["pearson", "spearman"]


def _pearson_rows(x: np.ndarray, rows: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Pearson r between ``x`` and every row of ``rows``, using only the cell lines where both have a value."""
    mask = ~np.isnan(rows) & ~np.isnan(x)[None, :]
    n = mask.sum(axis=1)
    xs = np.where(mask, x[None, :], 0.0)
    ys = np.where(mask, rows, 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mx = xs.sum(axis=1) / n
        my = ys.sum(axis=1) / n
        dx = np.where(mask, xs - mx[:, None], 0.0)
        dy = np.where(mask, ys - my[:, None], 0.0)
        sxx, syy = (dx * dx).sum(axis=1), (dy * dy).sum(axis=1)
        r = (dx * dy).sum(axis=1) / np.sqrt(sxx * syy)
    r = np.clip(r, -1.0, 1.0)
    # A constant profile leaves only rounding noise in its sum of squares; its correlation is undefined.
    r[(n < 3) | (sxx <= 1e-12 * np.maximum(n, 1)) | (syy <= 1e-12 * np.maximum(n, 1))] = np.nan
    return r, n


def correlate_rows(x: np.ndarray, rows: np.ndarray, method: Method = "pearson") -> tuple[np.ndarray, np.ndarray]:
    """Correlate a 60-value pattern with many 60-value patterns. Returns (r, n); r is NaN where undefined."""
    x = np.asarray(x, dtype=float)
    rows = np.atleast_2d(np.asarray(rows, dtype=float))
    if method == "pearson":
        return _pearson_rows(x, rows)
    if method != "spearman":
        raise ValueError(f"Unknown method {method!r}.")
    from scipy import stats

    r = np.full(rows.shape[0], np.nan)
    n = np.zeros(rows.shape[0], dtype=int)
    for i, row in enumerate(rows):
        mask = ~np.isnan(row) & ~np.isnan(x)
        n[i] = int(mask.sum())
        if n[i] >= 3:
            rx, ry = stats.rankdata(x[mask]), stats.rankdata(row[mask])
            value = _pearson_rows(rx, ry[None, :])[0][0]
            r[i] = value
    return r, n


def p_values(r: np.ndarray, n: np.ndarray) -> np.ndarray:
    """Two-sided p-values for correlation coefficients from the t distribution with n - 2 degrees of freedom."""
    from scipy import special

    r = np.asarray(r, dtype=float)
    df = np.asarray(n, dtype=float) - 2
    with np.errstate(divide="ignore", invalid="ignore"):
        t = r * np.sqrt(df / (1.0 - r * r))
        p = 2.0 * special.stdtr(df, -np.abs(t))
    p = np.where(np.abs(r) >= 1.0, 0.0, p)
    return np.where(np.isnan(r) | (df <= 0), np.nan, p)


def bh_q_values(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (q-values) over the finite entries of ``p``."""
    p = np.asarray(p, dtype=float)
    q = np.full(p.shape, np.nan)
    finite = np.flatnonzero(~np.isnan(p))
    if finite.size == 0:
        return q
    order = finite[np.argsort(p[finite])]
    m = finite.size
    ranked = p[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q[order] = np.minimum(ranked, 1.0)
    return q
