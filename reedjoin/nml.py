"""Read the geometry of a WEBKNOSSOS skeleton. Never match on tree attributes."""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from defusedxml import ElementTree as safe

from .geometry import Tip, describe, local_frame


@dataclass
class Strand:
    tree: int
    points: dict
    edges: list


@dataclass
class Arm:
    tree: int
    ids: tuple
    tip: Tip


def parse(raw):
    """Load a plain, isotropic, three-dimensional NML skeleton."""
    if not isinstance(raw, bytes) or len(raw) > 64 * 1024**2:
        raise ValueError("expected up to 64 MiB of NML bytes")
    root = safe.fromstring(raw, forbid_dtd=True)
    if root.tag != "things":
        raise ValueError("expected an NML skeleton")
    # Some challenge skeleton exports mention a separate volume. Read
    # only the skeleton elements, never a location attribute or external file.
    if root.find("volume") is not None and root.find("thing") is None:
        raise ValueError("a volume alone contains no traces")
    if root.find("parameters/additionalAxes/*") is not None:
        raise ValueError("only three spatial axes are supported")
    offset = root.find("parameters/offset")
    if offset is not None and any(float(offset.get(k, "0")) != 0.0 for k in "xyz"):
        raise ValueError("convert a nonzero NML offset to the volume frame first")
    scale = root.find("parameters/scale")
    if scale is None:
        raise ValueError("missing voxel scale")
    units = np.array([float(scale.attrib[k]) for k in "xyz"])
    if (
        not np.all(np.isfinite(units))
        or units.min() <= 0
        or not np.allclose(units, units[0])
    ):
        raise ValueError("coordinates must use isotropic voxels")
    strands = []
    trees = set()
    for thing in root.findall("thing"):
        key = int(thing.attrib["id"])
        if key in trees:
            raise ValueError("duplicate tree")
        trees.add(key)
        points = {}
        for p in thing.findall("nodes/node"):
            if any(k.startswith("additionalCoordinate-") for k in p.attrib):
                raise ValueError("additional coordinates are unsupported")
            index = int(p.attrib["id"])
            position = np.array([float(p.attrib[d]) for d in "xyz"])
            if index in points or not np.isfinite(position).all():
                raise ValueError("duplicate or invalid vertex")
            points[index] = position
        edges = []
        for edge in thing.findall("edges/edge"):
            i, j = int(edge.attrib["source"]), int(edge.attrib["target"])
            if i == j or i not in points or j not in points:
                raise ValueError("invalid edge")
            edges.append((i, j))
        strands.append(Strand(key, points, edges))
    return root, strands


def read(path):
    name = Path(path)
    if name.stat().st_size > 64 * 1024**2:
        raise ValueError("NML is larger than 64 MiB")
    return parse(name.read_bytes())


def linear_parts(points, edges):
    """Yield simple, unbranched chains. Skip isolates, branches and cycles."""
    graph = {i: [] for i in points}
    for i, j in edges:
        graph[i].append(j)
        graph[j].append(i)
    seen = set()
    for start in graph:
        if start in seen or len(graph[start]) != 1:
            continue
        path = [start]
        prev, here = None, start
        while True:
            seen.add(here)
            more = [i for i in graph[here] if i != prev]
            if not more:
                yield tuple(path)
                break
            if len(more) > 1 or more[0] in seen:
                break
            prev, here = here, more[0]
            path.append(here)


def tip_bank(strands, axis, face, side, reach=16.0):
    """Use only vertices strictly on the requested side of a removed band."""
    arms = []
    for obj in strands:
        points = {i: p for i, p in obj.points.items() if side * (p[axis] - face) >= 0}
        edges = [(i, j) for i, j in obj.edges if i in points and j in points]
        for ids in linear_parts(points, edges):
            if len(ids) < 3:
                continue
            if side * (points[ids[-1]][axis] - points[ids[0]][axis]) < 0:
                ids = ids[::-1]
            if abs(points[ids[0]][axis] - face) > reach:
                continue
            line = local_frame([points[i] for i in ids], axis)
            tip = describe(line, side)
            if tip is not None:
                arms.append(Arm(obj.tree, ids, tip))
    # Geometry supplies a deterministic order independent of source IDs.
    return sorted(arms, key=lambda a: (*a.tip.point, *a.tip.slope, a.tip.span))


def prepare(strands, axis, lo, hi):
    if axis not in (0, 1, 2) or not (np.isfinite([lo, hi]).all() and lo < hi):
        raise ValueError("expected a valid axis and two ordered cut faces")
    return tip_bank(strands, axis, lo, -1), tip_bank(strands, axis, hi, 1)
