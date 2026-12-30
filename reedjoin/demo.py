"""Small deterministic CT phantom. No scroll pixels or reference coordinates."""

from pathlib import Path

import numpy as np
import tifffile
from scipy.ndimage import gaussian_filter

from .nml_output import header, write_paths


def phantom():
    rng = np.random.default_rng(24)
    z, y, x = np.indices((129, 112, 144), dtype=np.float32)
    q = (z - 64.0) / 64.0
    signal = np.zeros_like(z)
    fibers = []

    def shape(k, t):
        p = (t - 64.0) / 64.0
        kr = k % 3
        return (
            32.0
            + kr * 37.0
            + 17.0 * p
            + 2.8 * np.cos((1.7 + 0.08 * k) * np.pi * p + k * 0.3),
            30.0
            + (k // 3) * 47.0
            + 2.2 * (kr - 1)
            + 3.0 * np.sin(3.1 * p + 0.7 * k)
            + 3.7 * p,
        )

    for k in range(6):
        u, v = shape(k, z)
        angle = 0.65 + 0.12 * k + 0.38 * np.sin(q * 2.0)
        a = (x - u) * np.cos(angle) - (y - v) * np.sin(angle)
        b = (x - u) * np.sin(angle) + (y - v) * np.cos(angle)
        lumen = np.exp(-((a / 1.45) ** 2 + (b / 1.7) ** 2))
        rind = np.exp(-((a / 3.0) ** 2 + (b / 4.5) ** 2))
        signal += 0.95 * rind - 0.55 * lumen
        # A neighboring strand stays in the CT but has no annotation.
        signal += 0.58 * np.exp(-(((a - 6.0 - q) / 2.4) ** 2 + ((b + 4.0) / 3.1) ** 2))
        for t in (np.arange(0.0, 41.0, 4.0), np.arange(88.0, 129.0, 4.0)):
            px, py = shape(k, t)
            fibers.append(np.stack([px, py, t], axis=1))
    for k in range(2):
        signal += 0.14 * np.exp(
            -(((y - 31.0 - k * 47.0 - 4.0 * np.sin(q * 3.1 + 0.4) - 2.0 * q) / 7.0) ** 2)
        )
    noise = rng.standard_normal(z.shape, dtype=np.float32)
    grain = gaussian_filter(noise, (2.8, 1.0, 1.0))
    img = np.clip(48.0 + 175.0 * signal + 21.0 * noise + 112.0 * grain, 0.0, 255.0).astype(
        np.uint8
    )
    return img, fibers


def demo_inputs(folder):
    image, paths = phantom()
    skel, vol = Path(folder) / "ends.nml", Path(folder) / "volume.tif"
    if skel.exists() or vol.exists():
        raise FileExistsError("choose a new demo directory")
    write_paths(skel, header("Reedjoin synthetic", 1000.0), paths, prefix="Arm")
    tifffile.imwrite(vol, image, photometric="minisblack")
    return skel, vol
