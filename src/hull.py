"""Upper convex hull (least concave majorant) of points with increasing abscissae."""

import numpy as np
from numba import njit


@njit(cache=True)
def _upper_hull(y: np.ndarray, h: np.ndarray) -> np.ndarray:
    """Andrew's monotone chain, upper hull; consecutive hull slopes strictly decrease."""
    n = len(y)
    out = np.empty(n, dtype=np.int64)
    k = 0
    for i in range(n):
        while k >= 2:
            a = out[k - 2]
            b = out[k - 1]
            if (h[b] - h[a]) * (y[i] - y[b]) <= (h[i] - h[b]) * (y[b] - y[a]):
                k -= 1
            else:
                break
        out[k] = i
        k += 1
    return out[:k]


def upper_hull(y: np.ndarray, h: np.ndarray) -> np.ndarray:
    """Indices of the vertices of the upper convex hull of the points (y_i, h_i)."""
    y = np.ascontiguousarray(y, dtype=np.float64)
    h = np.ascontiguousarray(h, dtype=np.float64)
    if y.shape != h.shape or y.ndim != 1 or len(y) < 1:
        raise ValueError("y and h must be 1-d arrays of equal positive length")
    if np.any(np.diff(y) <= 0):
        raise ValueError("y must be strictly increasing")
    return _upper_hull(y, h)


def concave_majorant(y: np.ndarray, h: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Least concave majorant eta of the points at every y_i and the hull vertex indices."""
    idx = upper_hull(y, h)
    return np.interp(y, y[idx], h[idx]), idx
