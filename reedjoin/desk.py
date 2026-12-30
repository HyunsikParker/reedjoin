"""Prepare an offline review file. The browser receives only local, static data."""

import base64
import csv
import json
from importlib.resources import files
from pathlib import Path

import numpy as np

from .geometry import bridge, global_frame, local_frame
from .nml import prepare
from .nml_output import integer_path
from .pinned import refit
from .track import candidates, ranking, shortlist, support


def independent(trees, axis, lo, hi):
    """Do not clip a complete trace to invent a break.

    Source components containing points in the gap or continuing through it
    are excluded. A tree may already contain several disconnected components.
    """
    banks = prepare(trees, axis, lo, hi)
    data = {t.tree: t for t in trees}

    def intact(arm):
        ids = set(arm.ids)
        obj = data[arm.tree]
        return not any((u in ids) != (v in ids) for u, v in obj.edges)

    return [[a for a in bank if intact(a)] for bank in banks]


def arm_points(arm, table, axis):
    obj = table[arm.tree]
    return local_frame([obj.points[j] for j in arm.ids], axis)


def designation(arm):
    return f"{arm.tree}:{arm.ids[0]}"


def annotate(scan, axis, lo, hi, trees, page=0, limit=24, pair=None, show_all=False):
    left, right = independent(trees, axis, lo, hi)
    table = {t.tree: t for t in trees}
    if max(len(left), len(right)) > 600:
        raise ValueError("split this field into smaller crops (600 tips per side)")
    meta = dict(low=len(left), high=len(right), axis=axis)
    if pair:
        if len(pair) != 2:
            raise ValueError("select two tree:node ends, in low to high order")
        picked = []
        for bank, key in zip((left, right), pair):
            z = [a for a in bank if designation(a) == key]
            if len(z) != 1:
                raise ValueError("the requested open tip is missing or unsuitable")
            picked.append(z[0])
        la, rb = picked
        fit = refit(la.tip, rb.tip, scan, axis)
        item = known(fit, arm_points(la, table, axis), arm_points(rb, table, axis), *pair)
        return [item], dict(meta, mode="pinned", available=1, offered=1)
    a, b = [[x.tip for x in v] for v in (left, right)]
    found = candidates(a, b, scan, axis)
    assigned = ranking(a, b, found)
    live = [v for v in assigned if shortlist(v) or (show_all and v.margin > 1.0e-8)]
    rows = []
    for z in live[page : page + limit]:
        i, j = z.left, z.right
        c = found[i, j]
        rows.append(
            dict(
                path=c.path,
                base=bridge(a[i], b[j], 25),
                before=arm_points(left[i], table, axis),
                after=arm_points(right[j], table, axis),
                low=designation(left[i]),
                high=designation(right[j]),
                texture=c.short,
                priority=support(z),
                margin=z.margin,
                focused=shortlist(z),
            )
        )
    return rows, dict(meta, mode="assignment", available=len(assigned), offered=len(live))


def known(fit, before, after, lo, hi):
    return dict(
        path=fit.path,
        base=fit.cubic,
        before=before,
        after=after,
        low=lo,
        high=hi,
        texture=fit.corr,
        spread=fit.spread,
    )


def volume(image, axis, item):
    """A small XYZ box in cut-axis-first order for orthogonal slices.

    Mask missing display voxels separately from the CT gray range. Only the
    view is quantized; the matcher always samples the original array.
    """
    path = item["path"]
    mid = np.rint((path[0] + path[-1]) / 2.0)
    origin = local_frame(image.origin, axis).astype(int)
    span = path[-1, 0] - path[0, 0]
    across = np.ptp(np.vstack([path, item["base"]]), axis=0)
    size = int(max(48.0, np.ceil(np.max(across[1:])) + 22))
    shape = np.array([int(np.ceil(span)) + 28, size, size])
    if shape[0] > 160 or size > 144:
        raise ValueError("choose a shorter gap for the three-plane viewer")
    start = mid.astype(int) - shape // 2
    # In the returned buffer u (gap axis) changes fastest, then v, then w.
    actual = np.transpose(image.image, np.roll(np.arange(3), axis))
    # For X the order is ZYX, for Y: XZY, for Z: YXZ.
    available = np.asarray(actual.shape[::-1])
    small = np.maximum(0, start - origin)
    large = np.minimum(start - origin + shape, available)
    if not np.all(large > small):
        raise ValueError("the requested crop does not intersect the image")
    valid = actual[tuple(slice(i, j) for i, j in zip(small[::-1], large[::-1]))]
    out = np.zeros(tuple(shape[::-1]), dtype=np.uint8)
    if image.image.dtype == np.uint8:
        val = valid
    else:
        q, r = np.percentile(valid, [0.2, 99.8])
        val = np.clip((valid.astype(float) - q) * 255.0 / max(r - q, 1.0e-9), 0, 255)
    dest = small + origin - start
    stop = dest + large - small
    out[tuple(slice(i, j) for i, j in zip(dest[::-1], stop[::-1]))] = np.maximum(val, 1)
    return dict(
        shape=shape.tolist(),
        origin=start.tolist(),
        pixels=base64.b64encode(out).decode("ascii"),
    )


def package(item, image, axis, scale):
    low, high = item["before"], item["after"]
    bridge_points = global_frame(item["path"], axis) * scale
    whole = global_frame(np.vstack([low[:0:-1], item["path"], high[1:]]), axis) * scale
    data = {k: v for k, v in item.items() if not isinstance(v, np.ndarray)}
    for k in ("path", "base", "before", "after"):
        data[k] = np.round(item[k][:160], 5).tolist()
    if "original" in item:
        data["original"] = np.round(item["original"], 5).tolist()
    data.update(volume(image, axis, item))
    data["joined"] = integer_path(whole).tolist()
    data["middle"] = integer_path(bridge_points).tolist()
    data["xyz"] = bridge_points.tolist()
    return data


def write_review(folder, image, meta, rows, doc, sample=False, scale=1.0, page=0):
    target = Path(folder)
    if target.exists():
        raise FileExistsError("choose a new output directory")
    tags = ("low", "high", "texture", "priority", "margin", "spread", "focused")
    stats = dict(meta, shown=len(rows), first=page + 1, example=sample, factor=scale)
    docdata = dict(
        doc=doc, info=stats, items=[package(z, image, meta["axis"], scale) for z in rows]
    )
    payload = json.dumps(docdata, ensure_ascii=True, allow_nan=False, separators=(",", ":"))
    payload = (
        payload.replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
    )
    assets = files("reedjoin").joinpath("web")
    html = assets.joinpath("template.html").read_text("utf8")
    html = html.replace("%%CSS%%", assets.joinpath("style.css").read_text("utf8"))
    html = html.replace("%%JS%%", assets.joinpath("review.js").read_text("utf8"))
    if html.count("%%CASE%%") != 1:
        raise RuntimeError("invalid template")
    target.mkdir(mode=0o700, parents=True)
    with (target / "review.html").open("x", encoding="utf8") as file:
        file.write(html.replace("%%CASE%%", payload))
    with (target / "queue.csv").open("x", newline="", encoding="utf8") as file:
        writer = csv.writer(file)
        writer.writerow(("item", *tags))
        for i, row in enumerate(docdata["items"], page + 1):
            writer.writerow((i, *(row.get(k, "") for k in tags)))
    with (target / "counts.json").open("x", encoding="utf8") as file:
        json.dump(stats, file, indent=2, allow_nan=False)
    return target / "review.html"
