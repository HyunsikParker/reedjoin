"""Partial assignment of fiber tips. No identifiers or labels enter this module."""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import linear_sum_assignment


@dataclass(frozen=True)
class Link:
    left: int
    right: int
    cost: float
    margin: float


def square(v):
    return (v * v).sum(axis=-1)


def partial(cost, skip):
    """Match each tip at most once, allowing either side to go unused.

    For every link, find the least extra cost of a plan without that link.
    A tie costs zero to break, so a tie cannot be strong evidence.
    """
    c = np.asarray(cost, dtype=float)
    if c.ndim != 2 or np.any(c < 0) or not np.all(np.isfinite(c)):
        raise ValueError("cost matrix must be finite and nonnegative")
    if not np.isfinite(skip) or skip <= 0:
        raise ValueError("invalid skip cost")
    n, m = c.shape
    if not n or not m:
        return []
    grid = np.full((n, m + n), float(skip))
    grid[:, :m] = c
    row, col = linear_sum_assignment(grid)
    best = grid[row, col].sum()
    links = []
    for i, j in zip(row, col):
        if j >= m or c[i, j] >= skip:
            continue
        grid[i, j] = np.inf
        ix, jx = linear_sum_assignment(grid)
        extra = max(0.0, float(grid[ix, jx].sum() - best))
        grid[i, j] = c[i, j]
        links.append(Link(int(i), int(j), float(c[i, j]), extra))
    return sorted(links, key=lambda x: (-x.margin, x.cost, x.left, x.right))


def arrays(bank):
    return np.array([p.point for p in bank]), np.array([p.slope for p in bank])
