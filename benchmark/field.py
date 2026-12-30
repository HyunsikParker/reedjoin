"""Independent mask benchmark. No identity or reference vertices enter tracking."""

import math
from zipfile import ZipFile

import numpy as np
from scipy.spatial.distance import cdist

from reedjoin.assignment import Link, arrays, partial, square
from reedjoin.geometry import bridge, local_frame, sample_line
from reedjoin.nml import prepare
from reedjoin.track import candidates, ranking, shortlist

from .controls import fixed_patch, intensity, link
from .masked import (
    ARCHIVE_SHA,
    assess,
    capacity,
    cube,
    digest,
    disjoint,
    inventory,
    load_ct,
    ratio,
    retain,
    true_pairs,
)


def greedy(a, b):
    if not a or not b:
        return []
    x, y = arrays(a)[0], arrays(b)[0]
    d = square(x[:, None, 1:] - y[None, :, 1:])
    used = set()
    taken = set()
    out = []
    for k in np.argsort(d, axis=None, kind="stable"):
        i, j = map(int, divmod(k, len(b)))
        if i not in used and j not in taken:
            used.add(i)
            taken.add(j)
            out.append(Link(i, j, float(d[i, j]), 0.0))
    return out


def aim(a, b):
    """Extrapolate each tip halfway across and globally assign midpoints."""
    if not a or not b:
        return []
    x, u = arrays(a)
    y, v = arrays(b)
    delta = y[None, :] - x[:, None]
    gap = delta[:, :, 0]
    diff = delta[:, :, 1:] - 0.5 * gap[:, :, None] * (u[:, None] + v[None, :])
    return partial(square(diff) / (2.5 + 0.078 * gap) ** 2, 7.0)


def order(key, z):
    if key == "greedy":
        return -z.cost
    if key in ("strip", "bright", "fixed"):
        return z.margin - 0.45 * z.cost
    return z.margin


def traced_path(trees, a, b, d, lo, hi):
    """Walk only through hidden vertices. Stop at any other exposed node."""
    assert a.tree == b.tree
    obj = trees[a.tree]
    adj = {k: [] for k in obj.points}
    for i, j in obj.edges:
        adj[i].append(j)
        adj[j].append(i)
    src, dst = a.ids[0], b.ids[0]
    seen = {src}
    stack = [(src, [src])]
    while stack:
        u, seq = stack.pop(0)
        for k in adj[u]:
            if k in seen:
                continue
            seen.add(k)
            if k == dst:
                return local_frame([obj.points[h] for h in seq + [k]], d)
            if lo < obj.points[k][d] < hi:
                stack.append((k, seq + [k]))
    raise ValueError("link not present in reference")


def metric(a, b):
    """Symmetric mean and 90% distance between two densely sampled curves."""

    def dense(line):
        span = np.linalg.norm(np.diff(line, axis=0), axis=1).sum()
        return sample_line(line, np.linspace(0.0, span, 129))

    d = cdist(dense(a), dense(b))
    e = np.r_[d.min(axis=0), d.min(axis=1)]
    return float(e.mean()), float(np.quantile(e, 0.9))


def ranking_set(a, b, found, image, d):
    out = {name: link(a, b, name) for name in ("tip", "bend")}
    out["greedy"] = greedy(a, b)
    out["aim"] = aim(a, b)
    out["bright"] = intensity(a, b, found)
    out["fixed"] = fixed_patch(a, b, found, image, d)
    out["strip"] = ranking(a, b, found)
    return out


def assess_field(trees, image, idx, scroll, d, faces, banks, kind):
    left, right = banks
    tips = [[x.tip for x in arm] for arm in banks]
    a, b = tips
    found = candidates(a, b, image, d)
    ranked = ranking_set(a, b, found, image, d)
    # The remainder of this function runs after the matching, for scoring only.
    truth = true_pairs(trees, d, *faces, left, right)
    cap = capacity(len(a), len(b), truth)
    live = capacity(len(a), len(b), truth.intersection(found))
    q = int(math.ceil(0.30 * min(len(a), len(b))))
    report = {k: assess(v, truth, q) for k, v in ranked.items()}
    catalog = {t.tree: t for t in trees}
    logs = {}
    for method, links in ranked.items():
        records = []
        for z in links:
            i, j = z.left, z.right
            hit = (i, j) in truth
            r = dict(
                priority=order(method, z),
                cost=z.cost,
                margin=z.margin,
                ok=hit,
                local=shortlist(z) if method == "strip" else False,
            )
            if hit and method == "strip":
                tr = traced_path(catalog, left[i], right[j], d, *faces)
                e1, e2 = metric(found[i, j].path, tr)
                e3, e4 = metric(bridge(a[i], b[j], 25), tr)
                rounded = metric(np.rint(found[i, j].path), tr)[0]
                r.update(
                    adjust=e1,
                    raw=e3,
                    adjust90=e2,
                    raw90=e4,
                    points=len(tr),
                    rounded=rounded,
                )
            records.append(r)
        logs[method] = records
    return dict(
        index=idx,
        scroll=scroll,
        axis=d,
        kind=kind,
        left=len(a),
        right=len(b),
        available=cap,
        reachable=live,
        evaluated=len(found),
        scores=report,
        records=logs,
    )


def collect(path, indices, width=48.0, evaluate=assess_field):
    if digest(path) != ARCHIVE_SHA:
        raise ValueError("archive differs from the published benchmark")
    out = []
    with ZipFile(path) as arc:
        names = inventory(arc)
        disjoint(names)
        for idx in indices:
            scroll, center, trees = cube(arc, names[idx])
            image = load_ct(arc, names[idx])
            for d in range(3):
                faces = center[d] + np.array([-0.5, 0.5]) * width
                banks = prepare(trees, d, *faces)
                for kind, rate in [("band", 0.0), ("drop", 0.20)]:
                    rng = np.random.default_rng(613 + 3 * idx + d)
                    bank = [retain(arm, rng, rate) for arm in banks]
                    out.append(evaluate(trees, image, idx, scroll, d, faces, bank, kind))
            del image
    return out


def ordered(rows, k):
    items = [v for row in rows for v in row["records"][k]]
    return sorted(items, key=lambda r: (-r["priority"], r["cost"]))


def evaluate_pool(rows, mode="strip", fraction=0.20):
    """One queue per scroll. Unfilled positions always count as misses."""
    methods = list(rows[0]["records"])
    totals = {k: [] for k in methods}
    budget = 0
    report = {}
    for scroll in ("s1", "s5"):
        sub = [r for r in rows if r["scroll"] == scroll]
        slots = math.ceil(fraction * sum(min(r["left"], r["right"]) for r in sub))
        budget += slots
        report["slots_" + scroll] = slots
        for key in methods:
            first = ordered(sub, key)[:slots]
            totals[key].extend(first)
            report[key + "_" + scroll] = sum(r["ok"] for r in first)
    hits = {k: sum(e["ok"] for e in v) for k, v in totals.items()}
    report.update(hits)
    report.update(
        budget=budget,
        served=len(totals[mode]),
        possible=sum(r["available"] for r in rows),
        reachable=sum(r["reachable"] for r in rows),
        hit=ratio(hits[mode], budget),
        precision=ratio(hits[mode], len(totals[mode])),
        gain=ratio(hits[mode] - max(v for k, v in hits.items() if k != mode), budget),
        lift=ratio(hits[mode] - hits["greedy"], budget),
    )
    right = [r for r in totals[mode] if r["ok"]]
    local = [e for r in rows for e in r["records"][mode] if e["local"]]
    report.update(
        local=len(local),
        local_hits=sum(v["ok"] for v in local),
        local_precision=ratio(sum(v["ok"] for v in local), len(local)),
        local_recall=ratio(sum(v["ok"] for v in local), report["possible"]),
        served_fixed=len(totals["fixed"]),
        served_bright=len(totals["bright"]),
        gain_controls=ratio(
            hits[mode] - max(v for k, v in hits.items() if k not in {mode, "fixed"}), budget
        ),
    )
    for k in ("adjust", "raw", "adjust90", "raw90", "rounded"):
        report[k] = float(np.mean([r[k] for r in right])) if right else 0.0
    report["travel"] = ratio(report["adjust"], report["raw"])
    report["better"] = sum(r["adjust"] < r["raw"] for r in right)
    report["per_face"] = sum(r["scores"][mode]["hits"] for r in rows)
    report["original_quota"] = sum(r["scores"][mode]["quota"] for r in rows)
    return report


def summary(rows, mode="strip", fraction=0.20):
    m = dict(cubes=len(set(r["index"] for r in rows)), cuts=len(rows))
    for kind in ("band", "drop"):
        group = [r for r in rows if r["kind"] == kind]
        m.update(
            {kind + "_" + k: v for k, v in evaluate_pool(group, mode, fraction).items()}
        )
    return m
