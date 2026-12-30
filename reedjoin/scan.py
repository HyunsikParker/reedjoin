"""Measure how a small CT cross-section travels between two trace tips."""

import io
from dataclasses import dataclass

import numpy as np
import tifffile
from scipy.ndimage import map_coordinates

from .geometry import global_frame


@dataclass
class Scan:
    """A Z,Y,X grayscale array. origin is its first voxel in global X,Y,Z."""

    image: np.ndarray
    origin: np.ndarray

    def __post_init__(self):
        self.origin = np.asarray(self.origin, float)
        if self.origin.shape != (3,) or not np.isfinite(self.origin).all():
            raise ValueError("expected a finite x,y,z origin")
        if (
            min(self.image.shape, default=0) < 2
            or self.image.ndim != 3
            or self.image.dtype.kind not in "uif"
        ):
            raise ValueError("expected a three-dimensional grayscale volume")
        if self.image.dtype.kind == "f" and not np.isfinite(self.image).all():
            raise ValueError("non-finite CT intensity")

    def sample(self, xyz):
        pos = (xyz - self.origin)[..., ::-1]
        if (
            not np.isfinite(pos).all()
            or np.any(pos < 0)
            or np.any(pos > np.array(self.image.shape) - 1)
        ):
            raise ValueError("point outside CT")
        return map_coordinates(
            self.image,
            np.moveaxis(pos, -1, 0),
            output=np.float32,
            order=1,
            prefilter=False,
            mode="nearest",
        )

    @classmethod
    def load(cls, src, origin):
        """Read the first series of a local TIFF stack, without sidecar files."""
        if isinstance(src, bytes):
            src = io.BytesIO(src)
        with tifffile.TiffFile(src, is_ome=False) as tif:
            pages = tif.pages
            if not len(pages) or len(pages[0].shape) != 2:
                raise ValueError("expected grayscale pages in z order")
            if len(pages) * np.prod(pages[0].shape, dtype=float) > 600**3:
                raise ValueError("provide a smaller crop")
            vol = tif.asarray(key=slice(None), maxworkers=1)
        return cls(vol, np.asarray(origin, float))


def patch_bank(scan, axis, paths):
    """Same transverse offsets at every axial station on each path."""
    grid = np.arange(-4, 5) * 1.25
    u, v = np.meshgrid(grid, grid)
    disp = np.stack([np.zeros(u.size), u.ravel(), v.ravel()], axis=-1)
    return scan.sample(global_frame(paths[:, :, None, :] + disp, axis))
