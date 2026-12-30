"""New WEBKNOSSOS layers. Never edit the original file or reuse its IDs."""

import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np


def header(name, scale, unit="nanometer"):
    if not isinstance(name, str) or not name.strip():
        raise ValueError("enter the WEBKNOSSOS dataset name")
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("voxel size must be positive")
    return {"name": name, "scale": float(scale), "unit": unit}


def from_root(root):
    ex = root.find("parameters/experiment")
    sc = root.find("parameters/scale")
    if ex is None or sc is None or not ex.get("name"):
        raise ValueError("the export needs a dataset name and scale")
    return header(ex.get("name"), float(sc.get("x")), sc.get("unit", "nanometer"))


def integer_path(p):
    q = np.asarray(p, float)
    if q.ndim != 2 or q.shape[1] != 3 or not np.isfinite(q).all() or q.shape[0] < 2:
        raise ValueError("expected at least two finite XYZ positions")
    xyz = np.rint(q)
    if (xyz < 0).any() or (xyz > 2**31 - 1).any():
        raise ValueError("points must be in nonnegative global voxel coordinates")
    xyz = xyz.astype(np.int64)
    keep = np.r_[True, np.any(np.diff(xyz, axis=0), axis=1)]
    if keep.sum() < 2:
        raise ValueError("rounded path collapses to a point")
    return xyz[keep]


def nml(doc, paths, prefix="Reedjoin", numbers=None):
    """Centerline-only NML: one new, unbranched tree per reviewed path."""
    if not paths:
        raise ValueError("first choose a path")
    root = ET.Element("things")
    pars = ET.SubElement(root, "parameters")
    ET.SubElement(pars, "experiment", name=doc["name"])
    ET.SubElement(pars, "scale", unit=doc["unit"], **{k: str(doc["scale"]) for k in "xyz"})
    ET.SubElement(pars, "offset", x="0", y="0", z="0")
    ET.SubElement(pars, "time", ms="0")
    first = integer_path(paths[0])
    origin = first[len(first) // 2]
    ET.SubElement(pars, "editPosition", **dict(zip("xyz", map(str, origin))))
    ET.SubElement(pars, "editRotation", xRot="0", yRot="0", zRot="0")
    ET.SubElement(pars, "zoomLevel", zoom="1")
    ET.SubElement(pars, "activeNode", id="1")
    node = 0
    for j, path in enumerate(paths, 1):
        k = j if numbers is None else numbers[j - 1]
        tree = ET.SubElement(
            root,
            "thing",
            id=str(j),
            name=f"{prefix} {k:03d}",
            isVisible="true",
            **{"color.r": "0.10", "color.g": "0.78", "color.b": "0.64", "color.a": "1.0"},
        )
        nodes = ET.SubElement(tree, "nodes")
        edges = ET.SubElement(tree, "edges")
        for i, point in enumerate(integer_path(path)):
            node += 1
            ET.SubElement(
                nodes,
                "node",
                id=str(node),
                radius="1.5",
                rotX="0",
                rotY="0",
                rotZ="0",
                inVp="0",
                inMag="1",
                bitDepth="8",
                interpolation="false",
                time="0",
                **dict(zip("xyz", map(str, point))),
            )
            if i:
                ET.SubElement(edges, "edge", source=str(node - 1), target=str(node))
    for element in ("branchpoints", "comments", "groups"):
        ET.SubElement(root, element)
    return ET.tostring(root, encoding="utf-8", xml_declaration=True)


def write_paths(file, doc, paths, prefix="Reedjoin", numbers=None):
    raw = nml(doc, paths, prefix, numbers)
    with Path(file).open("xb") as output:
        output.write(raw)
