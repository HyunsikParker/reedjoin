"""Elastic strip tracking. Each observation is a transverse patch of the CT."""

from dataclasses import dataclass

import numpy as np
from scipy.interpolate import CubicSpline

from .assignment import arrays, partial, square
from .geometry import bridge, local_frame
from .scan import patch_bank

# Twenty-five cross sections, including the two observed endpoints. The seven
# interior control points can move in the cut plane. Changes leave both end
# positions and both end tangents unchanged.
T = np.linspace(0.0, 1.0, 25)
B = CubicSpline(T[::3], np.eye(9)[:, 1:-1], bc_type="clamped")(T)
B[[0, -1]] = 0.0
D = np.diff(np.eye(9)[:, 1:-1], n=2, axis=0)
PENALTY = 0.025 * D.T @ D + 0.004 * np.eye(7)


@dataclass
class Candidate:
    i: int
    j: int
    path: np.ndarray
    strain: float
    short: float
    long: float
    weak: float
    brightness: float
    movement: float
    plain: float
    score: float


def fits(scan, axis, paths):
    """Require all sample positions, not just the center, to be in the image."""
    lo = local_frame(scan.origin, axis) + [0, 5, 5]
    hi = local_frame(scan.origin + np.array(scan.image.shape[::-1]) - 1.0, axis) - [0, 5, 5]
    return np.all((paths >= lo) & (paths <= hi), axis=(1, 2))


def directions(p):
    """Normalize the patch at each station independently."""
    x = p.astype(np.float64)
    x -= x.mean(axis=2, keepdims=True)
    return x / np.maximum(np.linalg.norm(x, axis=2, keepdims=True), 1.0e-7)


def linear_step(v, q):
    """Fit a smooth shift field by linearizing inter-slice brightness constancy.

    Use the average transverse derivative on the two faces of each step.
    Flat patches contribute zero. A second difference penalty couples steps,
    even if a stretch of the image has no useful texture.
    """
    a = v.reshape(len(v), len(T), 9, 9)
    gu, gv = np.gradient(a, 1.25, axis=(3, 2))
    g = np.stack([gu, gv], axis=-1).reshape(*v.shape, 2)
    g -= g.mean(axis=2, keepdims=True)
    g -= (g * v[..., None]).sum(axis=2, keepdims=True) * v[..., None]
    g = 0.5 * (g[:, 1:] + g[:, :-1])
    residual = np.diff(v, axis=1)
    rho = 1.0 / np.sqrt(1.0 + 2.0 * square(residual))
    jac = np.swapaxes(g, -1, -2)
    ht = (jac @ g) * rho[:, :, None, None]
    gt = (jac @ residual[..., None])[..., 0] * rho[:, :, None]
    db = np.diff(B, axis=0)
    h = np.einsum("sk,sl,nsij->nkilj", db, db, ht, optimize=True).reshape(-1, 14, 14)
    grad = np.einsum("sk,nsi->nki", db, gt, optimize=True)
    reg = np.kron(PENALTY, np.eye(2))
    r = (grad.reshape(len(q), 14) + q.reshape(len(q), 14) @ reg)[:, :, None]
    step = np.linalg.solve(h + reg + 0.003 * np.eye(14), -r).reshape(len(q), 7, 2)
    return step / np.maximum(
        1.0, np.max(np.linalg.norm(step, axis=-1), axis=1)[:, None, None] / 1.5
    )


def relax(scan, axis, paths, rounds=4):
    """Integrate a bounded correction. Never use a replicated border sample."""
    if not np.all(fits(scan, axis, paths)):
        raise ValueError("patch extends beyond the supplied volume")
    q = np.zeros((len(paths), 7, 2))
    z = paths.copy()
    v = directions(patch_bank(scan, axis, z))
    plain = v[:, :, 40].mean(axis=1) * 9.0
    for _ in range(rounds):
        change = linear_step(v, q)
        trial = paths.copy()
        trial[:, :, 1:] += B @ (q + change)
        ok = fits(scan, axis, trial)
        q[ok] += change[ok]
        z[ok] = trial[ok]
        v = directions(patch_bank(scan, axis, z))
    return z, v, plain


def strain(a, b):
    """Dimensionless endpoint and tangent discrepancy before consulting the CT."""
    x, u = arrays(a)
    y, v = arrays(b)
    d = y[None, :] - x[:, None]
    w = d[:, :, 0]
    if np.min(w) <= 0:
        raise ValueError("tips must be on opposite banks")
    offset = d[:, :, 1:] / w[:, :, None] - 0.5 * (u[:, None] + v[None, :])
    turning = u[:, None] - v[None, :]
    return square(offset) / (0.078 + 2.5 / w) ** 2 + square(turning) / 0.265**2


def plausible(cost, count=8):
    """Symmetric shortlist: either tip can nominate a partner."""
    f = np.zeros(cost.shape, bool)
    r = np.argsort(cost, axis=1, kind="stable")[:, :count]
    t = np.argsort(cost, axis=0, kind="stable")[:count, :]
    np.put_along_axis(f, r, True, axis=1)
    np.put_along_axis(f, t, True, axis=0)
    return np.argwhere(f & (cost < 65.0))


def candidates(a, b, scan, axis):
    if not a or not b:
        return {}
    cost = strain(a, b)
    ids = plausible(cost)
    found = {}
    for start in range(0, len(ids), 64):
        p = ids[start : start + 64]
        base = np.stack([bridge(a[i], b[j], len(T)) for i, j in p])
        ok = fits(scan, axis, base)
        if not np.any(ok):
            continue
        base, p = base[ok], p[ok]
        paths, v, plain = relax(scan, axis, base)
        cc = (v[:, 2:] * v[:, :-2]).sum(axis=2)
        near = cc.mean(axis=1)
        weak = np.quantile(cc, 0.15, axis=1)
        far = (v[:, 5:] * v[:, :-5]).sum(axis=2).mean(axis=1)
        bright = v[:, :, 40].mean(axis=1) * 9.0
        moved = square(paths - base).mean(axis=1)
        penalty = np.log1p(cost[p[:, 0], p[:, 1]] / 3.0) + 0.35 * np.log1p(moved)
        score = 7.0 * near + 3.0 * far + 2.0 * weak + 0.4 * bright - penalty
        for k, (i, j) in enumerate(p):
            i, j = int(i), int(j)
            found[i, j] = Candidate(
                i,
                j,
                paths[k].copy(),
                float(cost[i, j]),
                float(near[k]),
                float(far[k]),
                float(weak[k]),
                float(bright[k]),
                float(moved[k]),
                float(plain[k]),
                float(score[k]),
            )
    return found


def support(z):
    """Review priority in score units. This is not a calibrated probability."""
    return z.margin + 0.45 * (16.0 - z.cost)


def shortlist(z):
    """An absolute local cut, as distinct from a fixed-size pooled queue."""
    return z.margin >= 1.5 and support(z) >= 5.0


def ranking(a, b, found):
    """Obtain a conflict-free review order. A gap to the next plan is not a probability."""
    skip = 16.0
    grid = np.full((len(a), len(b)), skip + 1)
    for (i, j), c in found.items():
        benefit = c.score - 4.0
        grid[i, j] = max(0.0, skip - benefit)
    picks = partial(grid, skip)
    return sorted(picks, key=lambda z: (-z.margin + 0.45 * z.cost, z.cost, z.left, z.right))
