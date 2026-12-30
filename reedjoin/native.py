"""Read one exported VC3D centerline. Never follow a manifest, branch or URL."""

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from .geometry import describe, local_frame


@dataclass(frozen=True)
class Trace:
    points: np.ndarray
    protected: tuple


@dataclass(frozen=True)
class Pair:
    low: object
    high: object
    first: int
    last: int
    before: np.ndarray
    after: np.ndarray


def level0(path, expected=None):
    """Trust only points in base XYZ and keep known gaps and tagged ends closed."""
    src = Path(path)
    if src.stat().st_size > 18 * 1024**2:
        raise ValueError("the fiber exceeds 18 MiB")
    data = json.loads(src.read_bytes())
    if data.get("type") != "vc3d_fiber" or data.get("version") not in (3, 4):
        raise ValueError("export a v3 or v4 VC3D fiber")
    v = data.get("vc_open_data_coordinate_space")
    if v and (not v.endswith("@L0") or (expected and v != expected)):
        raise ValueError("the coordinate space does not match")
    if data.get("vc_open_data_source_coordinate_scale_factor", 1) != 1:
        raise ValueError("expected base resolution")
    if data.get("coordinates", {}).get("scale_factor", 1) != 1:
        raise ValueError("expected base resolution")
    points = np.asarray(data["line_points"], float)
    if (
        points.ndim != 2
        or points.shape[1] != 3
        or len(points) < 6
        or not np.all(np.isfinite(points))
    ):
        raise ValueError("missing or invalid line geometry")
    # Branch references are separate fibers. Inspect only this line. Protect
    # flagged points and intervals, including gaps and failed span fits.
    cps = data.get("control_points", [])
    protected = []
    if cps:
        q = np.array([cp["position"] for cp in cps], float)
        dist, idx = cKDTree(points).query(q)
        for k, cp in enumerate(cps):
            if cp.get("tags"):
                protected.append((int(idx[k]), int(idx[k])))
            sec = cp.get("segment_to_next") or {}
            if sec.get("tags") or sec.get("failure_code") or sec.get("failure_detail"):
                if k + 1 >= len(cps):
                    raise ValueError("interval without an endpoint")
                protected.append(tuple(sorted((int(idx[k]), int(idx[k + 1])))))
        if protected and (
            np.max(dist) > 10.0 or (np.any(np.diff(idx) < 0) and np.any(np.diff(idx) > 0))
        ):
            raise ValueError("cannot locate protected control points reliably")
    return Trace(points, tuple(protected))


def windows(trace, axis, lo, hi, factor=1.0):
    """Yield complete crossings with a short visible stub on each side.

    These windows are for retracing a selected piece of a continuous fiber,
    not crossing a marked physical break. Coordinates and cut faces use the
    CT crop's resolution. Source line indices refer to the original file.
    """
    if not (np.isfinite([lo, hi, factor]).all() and hi > lo and factor > 0):
        raise ValueError("expected two ordered faces and a positive scale")
    points = local_frame(trace.points / factor, axis)
    x = points[:, 0]
    outside = np.flatnonzero((x <= lo) | (x >= hi))
    crossings = np.flatnonzero(np.diff(x[outside] >= hi))
    for k in crossings:
        i, j = int(outside[k]), int(outside[k + 1])
        if any(i <= end and j >= start for start, end in trace.protected):
            continue
        if np.max(np.linalg.norm(np.diff(points[i : j + 1], axis=0), axis=1)) > 8.0:
            continue
        forward = x[i] <= lo
        a, b = (i, j) if forward else (j, i)
        if lo - x[a] > 8.0 or x[b] - hi > 8.0:
            continue

        def arm(t, inc, face, side):
            stop = t
            length = 0.0
            while 0 <= stop + inc < len(x) and length < 32.0:
                t1 = stop + inc
                if (x[t1] - face) * side < 0 or any(
                    s <= t1 <= e for s, e in trace.protected
                ):
                    break
                extra = np.linalg.norm(points[t1] - points[stop])
                if extra > 8.0:
                    break
                length += extra
                stop = t1
            return points[np.arange(t, stop + inc, inc)]

        step = 1 if forward else -1
        left = arm(a, -step, lo, -1)
        right = arm(b, step, hi, 1)
        u, v = describe(left, -1), describe(right, 1)
        if u is not None and v is not None:
            yield Pair(u, v, a, b, left, right)
