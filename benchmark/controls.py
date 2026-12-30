"""Classical geometry, intensity and non-elastic patch controls on the same inputs."""

import numpy as np

from reedjoin.assignment import arrays, partial, square
from reedjoin.geometry import bridge
from reedjoin.scan import patch_bank
from reedjoin.track import directions, strain


def link(a, b, mode):
    if not a or not b:
        return []
    if mode == "bend":
        return partial(strain(a, b), 7.0)
    if mode != "tip":
        raise ValueError("unknown control")
    x, y = arrays(a)[0], arrays(b)[0]
    d = y[None, :] - x[:, None]
    return partial(square(d[:, :, 1:]) / (3.0 + 0.35 * d[:, :, 0]) ** 2, 7.0)


def intensity(a, b, found):
    grid = np.full((len(a), len(b)), 17.0)
    for (i, j), c in found.items():
        benefit = 3.5 + 1.8 * c.plain - 1.5 * np.log1p(c.strain / 3.0)
        grid[i, j] = max(0.0, 16.0 - benefit)
    return sorted(
        partial(grid, 16.0),
        key=lambda z: (-z.margin + 0.45 * z.cost, z.cost, z.left, z.right),
    )


def fixed_patch(a, b, found, image, d):
    """Same score and support as Reedjoin, but the curve cannot move."""
    grid = np.full((len(a), len(b)), 17.0)
    keys = list(found)
    for start in range(0, len(keys), 64):
        p = keys[start : start + 64]
        base = np.stack([bridge(a[i], b[j], 25) for i, j in p])
        v = directions(patch_bank(image, d, base))
        cc = (v[:, 2:] * v[:, :-2]).sum(axis=2)
        far = (v[:, 5:] * v[:, :-5]).sum(axis=2).mean(axis=1)
        weak = np.quantile(cc, 0.15, axis=1)
        bright = v[:, :, 40].mean(axis=1) * 9.0
        score = 7.0 * cc.mean(axis=1) + 3.0 * far + 2.0 * weak + 0.4 * bright
        for t, (i, j) in enumerate(p):
            grid[i, j] = max(0.0, 20.0 - score[t] + np.log1p(found[i, j].strain / 3.0))
    return sorted(
        partial(grid, 16.0),
        key=lambda z: (-z.margin + 0.45 * z.cost, z.cost, z.left, z.right),
    )
