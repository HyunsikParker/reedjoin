"""Both tips supplied: two initial paths, one constrained image fit."""

from dataclasses import dataclass

import numpy as np

from .geometry import bridge
from .track import fits, relax, square


@dataclass
class Refit:
    path: np.ndarray
    cubic: np.ndarray
    chord: np.ndarray
    single: np.ndarray
    spread: float
    corr: float


def refit(a, b, image, axis):
    """Propagate both a chord and an end-tangent hypothesis through the CT.

    The arithmetic midpoint minimizes summed squared deviation from both
    registrations station by station. Keep their disagreement for review.
    """
    cubic = bridge(a, b, 25)
    chord = np.linspace(a.point, b.point, 25)
    seeds = np.stack([cubic, chord])
    if not np.all(fits(image, axis, seeds)):
        raise ValueError("both paths need a five-voxel collar in the crop")
    paths, v, _ = relax(image, axis, seeds)
    spread = np.sqrt(square(paths[0] - paths[1]).mean())
    corr = (v[:, 2:] * v[:, :-2]).sum(axis=2).mean()
    return Refit(paths.mean(axis=0), cubic, chord, paths[0], float(spread), float(corr))
