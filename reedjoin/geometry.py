"""Local coordinates for matching papyrus strands across a missing slab.

An arm starts at the end nearest the gap. Its first coordinate is distance
along the selected axis. The other two coordinates span the cut face.
All three coordinates have the same physical scale.
"""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Tip:
    point: np.ndarray
    slope: np.ndarray
    span: float
    scatter: float

    def at(self, position):
        return self.point[1:] + self.slope * (position - self.point[0])


def sample_line(points, limits):
    """Interpolate a polyline at arc distances, ignoring repeated vertices."""
    p = np.asarray(points, dtype=np.float64)
    steps = np.linalg.norm(np.diff(p, axis=0), axis=1)
    d = np.r_[0.0, np.cumsum(steps)]
    keep = np.r_[True, steps > 1e-9]
    return np.column_stack([np.interp(limits, d[keep], col[keep]) for col in p.T])


def describe(points, side):
    """Estimate the direction of a trace where it meets the missing band.

    side = -1 at the low face, +1 at the high face. Both slopes eventually
    point in the direction of increasing axial coordinate. A line running
    along the face supplies too little information to extrapolate.
    """
    p = np.asarray(points, np.float64)
    if side not in (-1, 1) or p.ndim != 2 or p.shape[1] != 3:
        raise ValueError("expected a side and a three-coordinate polyline")
    if not np.all(np.isfinite(p)):
        raise ValueError("nonfinite vertex")
    if len(p) < 3:
        return None
    span = float(np.linalg.norm(np.diff(p, axis=0), axis=1).sum())
    if span < 16.0:
        return None
    dist = np.linspace(0.0, min(span, 32.0), 17)
    s = sample_line(p, dist)
    centered = s - s.mean(axis=0)
    axis = (dist - dist.mean()) @ centered / np.square(dist - dist.mean()).sum()
    if side * axis[0] < 0.38 or side * (s[-1, 0] - s[0, 0]) < 7.0:
        return None
    residual = centered - (dist - dist.mean())[:, None] * axis
    scatter = float(np.sqrt(np.square(residual).sum() / len(s)))
    return Tip(p[0].copy(), axis[1:] / axis[0], span, scatter)


def bridge(a, b, samples=17):
    """Minimum-bending cubic with fixed positions and endpoint slopes."""
    if samples < 2:
        raise ValueError("at least two samples required")
    span = b.point[0] - a.point[0]
    if span <= 0:
        raise ValueError("expected tips on opposite faces")
    t = np.linspace(0.0, 1.0, samples)[:, None]
    w = t * t * (3 - 2 * t)
    plane = (1 - w) * a.point[1:] + w * b.point[1:]
    plane += span * t * (1 - t) * ((1 - t) * a.slope - t * b.slope)
    return np.column_stack([a.point[0] + span * t, plane])


def local_frame(points, axis):
    """Place the axis first, without changing coordinates within the face."""
    if axis not in (0, 1, 2):
        raise ValueError("axis must be x, y or z")
    return np.roll(np.asarray(points, float), -axis, axis=-1)


def global_frame(points, axis):
    return np.roll(np.asarray(points, float), axis, axis=-1)
