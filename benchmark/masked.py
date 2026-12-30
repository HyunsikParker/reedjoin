"""A blinded gap test for NML annotations from the Vesuvius Challenge.

A held-out section of each tree is available only to the scorer. The matcher
never sees node numbers, tree numbers, colors, times or names. File order is
irrelevant after extraction. Numbers in the summary count endpoint pairs.
"""

import hashlib
import re
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from reedjoin.nml import parse
from reedjoin.scan import Scan

ARCHIVE_SHA = "28aaad88aa31c37c9bf5412cd9c451db6035af34103ca7435fb7662bb9cf1fd1"
DEVELOP = (0, 2, 6, 9)
CONFIRM = (1, 3, 4, 5, 7, 8, 10)
CUBE = re.compile(r"fibers_(s[15])a?_(\d{5})z_(\d{5})y_(\d{5})x_(256|512)_v\d+\.nml")


def digest(path):
    with open(path, "rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def inventory(archive):
    members = sorted(p for p in archive.namelist() if "/nml/" in p and p.endswith(".nml"))
    if len(members) != 11 or any(CUBE.fullmatch(Path(m).name) is None for m in members):
        raise ValueError("expected eleven named fiber-skeletons cubes")
    return members


def disjoint(names):
    bounds = []
    for name in names:
        s, z, y, x, w = CUBE.fullmatch(Path(name).name).groups()
        p = np.array([int(x), int(y), int(z)])
        for a, lo, hi in bounds:
            if s == a and np.all((p < hi) & (p + int(w) > lo)):
                raise ValueError("the image crops overlap")
        bounds.append((s, p, p + int(w)))


def cube(archive, member):
    scroll, z, y, x, width = CUBE.fullmatch(Path(member).name).groups()
    center = np.array([x, y, z], dtype=float) + int(width) / 2
    _, trees = parse(archive.read(member))
    return scroll, center, trees


def true_pairs(trees, axis, lo, hi, left, right):
    """Only count links connected through the hidden band in the original graph.

    Nodes on either visible face are terminal: a longer route through a
    visible part of a tree cannot make an association correct.
    """
    locations = {(b.tree, b.ids[0]): j for j, b in enumerate(right)}
    candidates = {}
    for i, a in enumerate(left):
        candidates.setdefault(a.tree, []).append((a.ids[0], i))
    pairs = set()
    for obj in trees:
        if obj.tree not in candidates:
            continue
        graph = {i: [] for i in obj.points}
        for i, j in obj.edges:
            graph[i].append(j)
            graph[j].append(i)
        for start, i in candidates[obj.tree]:
            seen = {start}
            stack = [start]
            while stack:
                pos = stack.pop()
                for k in graph[pos]:
                    if k in seen:
                        continue
                    seen.add(k)
                    if lo < obj.points[k][axis] < hi:
                        stack.append(k)
                    elif (obj.tree, k) in locations:
                        pairs.add((i, locations[obj.tree, k]))
    return pairs


def capacity(n, m, truth):
    """Maximum number of disjoint reference pairs, including hidden forks."""
    if not truth:
        return 0
    v = np.zeros((n, m), np.int8)
    for i, j in truth:
        v[i, j] = 1
    a, b = linear_sum_assignment(v, maximize=True)
    return int(v[a, b].sum())


def retain(bank, rng, missing):
    """Discard a random sample from one side without referring to hidden links."""
    return [arm for arm in bank if rng.random() >= missing]


def assess(ranked, truth, quota, cut=3.5):
    pairs = [(z.left, z.right) for z in ranked]
    assert len({a for a, _ in pairs}) == len(pairs)
    assert len({b for _, b in pairs}) == len(pairs)
    ok = np.asarray([p in truth for p in pairs], dtype=bool)
    marked = np.asarray([v.margin >= cut for v in ranked], dtype=bool)
    return dict(
        planned=len(ok),
        right=int(ok.sum()),
        quota=quota,
        taken=min(quota, len(ok)),
        hits=int(ok[:quota].sum()),
        kept=int(marked.sum()),
        clean=int(ok[marked].sum()),
    )


def ratio(n, d):
    return n / max(d, 1)


def load_ct(archive, name):
    scroll, z, y, x, w = CUBE.fullmatch(Path(name).name).groups()
    leaf = "/imagesTr/" + "_".join([scroll, z, y, x, w]) + "_0000.tif"
    (path,) = [p for p in archive.namelist() if p.endswith(leaf)]
    ct = Scan.load(archive.read(path), [x, y, z])
    assert ct.image.shape == (int(w),) * 3
    return ct
