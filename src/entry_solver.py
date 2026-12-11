"""Entry problem (paper Section 5, Theorem 5.2): brute-force and node-formula solutions, window rule."""

from typing import NamedTuple

import numpy as np

from src import config
from src.exit_solver import ExitSolution, band_value
from src.hull import upper_hull
from src.model import Fundamental, coordinate_F, phi, psi


def cost_premium(v, x, eps: float = 0.0, eps_prime: float = 0.0, eps0: float = 0.0):
    """W_c = (1 - eps') v - (1 + eps) x - eps0 (equation (30)); no costs gives W = v - g."""
    return (1.0 - eps_prime) * np.asarray(v) - (1.0 + eps) * np.asarray(x) - eps0


def nonneg_majorant(y: np.ndarray, h: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Least non-negative concave majorant P of the points (y_i, h_i) with the origin prepended.

    Upper hull of the origin and the points, truncated at the last vertex whose incoming slope is
    non-negative and continued flat to the right (Proposition 2.15); identically 0 if no such vertex.
    Returns (P at y, indices of the contact vertices among the points).
    """
    yy = np.concatenate(([0.0], y))
    hh = np.concatenate(([0.0], h))
    hull = upper_hull(yy, hh)
    slopes = np.diff(hh[hull]) / np.diff(yy[hull])
    keep = np.nonzero(slopes >= 0)[0]
    if len(keep) == 0:
        return np.zeros_like(y), np.empty(0, dtype=np.int64)
    last = keep[-1] + 1
    hv = hull[: last + 1]
    P = np.interp(yy, yy[hv], hh[hv])
    P[yy > yy[hv[-1]]] = hh[hv[-1]]
    contacts = hv[hv > 0] - 1
    return P[1:], contacts


class EntrySolution(NamedTuple):
    """Brute-force entry value on the exit grid."""

    W: np.ndarray  # reward W_c on the grid
    W_hat: np.ndarray  # W_c / phi_r
    P: np.ndarray  # least non-negative concave majorant of W_hat
    V: np.ndarray  # entry value phi_r * P
    contacts: np.ndarray  # grid indices of the contact set with W_c > 0


def solve_entry_brute(sol: ExitSolution, eps: float = 0.0, eps_prime: float = 0.0, eps0: float = 0.0) -> EntrySolution:
    """Brute-force entry value V_c = phi_r (P o F), P the least non-negative concave majorant of W_c / phi_r."""
    W = cost_premium(sol.v, sol.x, eps, eps_prime, eps0)
    W = np.where(np.abs(W) <= config.ENTRY_ZERO_TOL, 0.0, W)  # v - g is zero off the bands up to rounding
    ph = phi(sol.f, sol.x)
    W_hat = W / ph
    P, contacts = nonneg_majorant(sol.y, W_hat)
    contacts = contacts[W[contacts] > 0]
    return EntrySolution(W, W_hat, P, ph * P, contacts)


def premium_at_nodes(sol: ExitSolution, nodes: np.ndarray, eps: float = 0.0, eps_prime: float = 0.0, eps0: float = 0.0) -> np.ndarray:
    """W_c at the given nodes, with v from the affine piece of the band containing the node (or v = g)."""
    out = []
    for z in nodes:
        v = float(z)
        for band in sol.bands:
            if band["lo"] <= z <= band["hi"]:
                v = float(band_value(sol, band, z))
        out.append(cost_premium(v, z, eps, eps_prime, eps0))
    return np.array(out)


def node_formula(f: Fundamental, x: np.ndarray, nodes: np.ndarray, W_nodes: np.ndarray):
    """Equations (31)-(32): V_c = phi_r (P o F) with P the hull of the origin and the nodes (y_j, h_j) > 0.

    Returns (V on x, contact nodes). V is identically 0 and the contact set empty when no W_c(node) > 0.
    """
    nodes = np.asarray(nodes, float)
    W_nodes = np.asarray(W_nodes, float)
    pos = W_nodes > 0
    if not pos.any():
        return np.zeros_like(x), np.empty(0)
    zs, ws = nodes[pos], W_nodes[pos]
    order = np.argsort(zs)
    zs, ws = zs[order], ws[order]
    y_j = coordinate_F(f, zs)
    h_j = ws / phi(f, zs)
    P_nodes, contact_pos = nonneg_majorant(y_j, h_j)
    y = coordinate_F(f, x)
    yy = np.concatenate(([0.0], y_j))
    hh = np.concatenate(([0.0], P_nodes))
    P = np.interp(y, yy, hh)
    P[y > y_j[-1]] = P_nodes[-1]
    return phi(f, x) * P, zs[contact_pos]


def window_rule(f: Fundamental, L: float, H: float, W_L: float, W_H: float) -> dict:
    """Corollary 5.4: rho = W(L)/W(H) against the window [psi_r(L)/psi_r(H), phi_r(L)/phi_r(H)]."""
    rho = W_L / W_H
    lo = float(psi(f, L) / psi(f, H))
    hi = float(phi(f, L) / phi(f, H))
    entry = [H] if rho < lo else ([L] if rho > hi else [L, H])
    return {"rho": float(rho), "rho_low": lo, "rho_high": hi, "entry": entry}
