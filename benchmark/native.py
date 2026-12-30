"""One in-frame window per release file. Selection uses no CT pixel values."""

import numpy as np

from reedjoin.geometry import bridge, global_frame
from reedjoin.native import level0, windows
from reedjoin.pinned import refit
from reedjoin.scan import Scan
from reedjoin.track import fits

from .field import metric

SHAPES = {"H": (8398, 3941, 3941), "P": (18946, 8174, 8174)}
VOLUMES = {"H": "PHerc0332/20251211183505@L0", "P": "PHercParis4/20260411134726@L0"}
SHAPE = (128, 128, 128)


def select(src, label):
    """Select the first complete, protected-tag-free crossing in a single chunk.

    Try axes in decreasing order of endpoint range. Planes pass through the
    chunk centers. A trace can contribute only one case. No labels for tuning.
    """
    try:
        trace = level0(src, VOLUMES[label])
    except ValueError:
        return None
    p = trace.points / 4.0
    for d in np.argsort(-np.ptp(p, axis=0), kind="stable"):
        d = int(d)
        for block in range(int(p[:, d].min() // 128), int(p[:, d].max() // 128) + 1):
            mid = 128 * block + 64
            for w in windows(trace, d, mid - 24.0, mid + 24.0, 4.0):
                lo = global_frame(w.low.point, d)
                idx = tuple(int(x // 128) for x in lo[::-1])
                origin = 128 * np.asarray(idx[::-1])
                fake = Scan(np.broadcast_to(np.uint8(0), SHAPE), origin)
                if np.any(origin < 0) or np.any(origin + 128 > SHAPES[label][::-1]):
                    continue
                seeds = np.stack(
                    [bridge(w.low, w.high, 25), np.linspace(w.low.point, w.high.point, 25)]
                )
                if fits(fake, d, seeds).all():
                    return w, idx, d, trace
    return None


def recover(selection, chunk):
    w, idx, d, trace = selection
    image = Scan(
        np.fromfile(chunk, dtype=np.uint8).reshape(SHAPE), 128 * np.array(idx[::-1])
    )
    # No branch attributes, hidden line vertices or original IDs enter the solver.
    fit = refit(w.low, w.high, image, d)
    a, b = sorted([w.first, w.last])
    reference = trace.points[a : b + 1] / 4.0
    row = {}
    for name, path in (
        ("dual", fit.path),
        ("cubic", fit.cubic),
        ("chord", fit.chord),
        ("single", fit.single),
    ):
        path = global_frame(path, d)
        row[name], row[name + "_p90"] = metric(path, reference)
    row["spread"] = fit.spread
    row["texture"] = fit.corr
    row["eligible"] = fit.spread <= 2.0 and fit.corr >= 0.45
    return row


def summarize(group):
    if not group:
        return dict(n=0)
    out = {k: float(np.mean([x[k] for x in group])) for k in group[0] if k != "eligible"}
    out.update(
        n=len(group),
        better=sum(x["dual"] < x["cubic"] for x in group),
        within2=sum(x["dual"] <= 2.0 for x in group),
        chord_ratio=out["dual"] / max(1.0e-8, out["chord"]),
        cubic_ratio=out["dual"] / max(1.0e-8, out["cubic"]),
        winrate=sum(x["dual"] < x["cubic"] for x in group) / len(group),
    )
    return out
