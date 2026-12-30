"""Independent small-instance checks. No Vesuvius Challenge data required."""

import io
import itertools

import numpy as np
import tifffile
from benchmark.controls import link
from benchmark.field import assess_field, greedy, metric
from benchmark.masked import CONFIRM, DEVELOP, capacity, true_pairs

from reedjoin.assignment import partial
from reedjoin.geometry import bridge, describe, global_frame, local_frame
from reedjoin.nml import Strand, parse, prepare
from reedjoin.scan import Scan
from reedjoin.track import (
    candidates,
    fits,
    plausible,
    ranking,
    relax,
    shortlist,
    support,
)


def brute(c, skip, omit=None):
    n, m = c.shape
    ans = n * skip
    for plan in itertools.product(range(-1, m), repeat=n):
        assigned = [v for v in plan if v >= 0]
        if len(assigned) != len(set(assigned)) or omit in enumerate(plan):
            continue
        ans = min(ans, sum(skip if v < 0 else c[i, v] for i, v in enumerate(plan)))
    return ans


def checks():
    rng = np.random.default_rng(54627)
    count = 0
    for n, m in itertools.product(range(1, 5), repeat=2):
        for _ in range(3):
            c = rng.integers(0, 20, (n, m)) / 2.0
            got = partial(c, 7.0)
            cost = sum(v.cost for v in got) + 7.0 * (n - len(got))
            assert cost == brute(c, 7.0)
            for v in got:
                assert cost + v.margin == brute(c, 7.0, (v.left, v.right))
            count += 1
    assert all(x.margin == 0 for x in partial(np.ones((4, 4)), 7.0))
    assert partial(np.empty((2, 0)), 7.0) == [] and partial(np.array([[7.0]]), 7.0) == []
    assert describe(np.tile([0.0, 1.0, 0.0], (3, 1)), 1) is None
    assert describe(np.array([[0, k, 0] for k in range(50)]), 1) is None
    toy = []
    for i in range(9):
        points = {k: np.array([k * 4.0, i * 25.0 + k * 2.0, 20.0 + k]) for k in range(41)}
        edges = [(k, k + 1) for k in range(40)]
        toy.append(Strand(i, points, edges))
    a, b = prepare(toy, 0, 56.0, 104.0)
    assert len(a) == len(b) == 9
    for bank in (a, b):
        assert all(np.allclose(t.tip.slope, [0.5, 0.25]) for t in bank)
    for mode in ("bend",):
        votes = link([v.tip for v in a], [v.tip for v in b], mode)
        assert len(votes) == 9 and min(v.margin for v in votes) > 4
        for v in votes:
            assert a[v.left].tree == b[v.right].tree
            path = bridge(a[v.left].tip, b[v.right].tip)
            exact = np.linspace(a[v.left].tip.point, b[v.right].tip.point, 17)
            assert np.allclose(path, exact)
            for i in range(3):
                assert np.array_equal(path, global_frame(local_frame(path, i), i))
    raw = b'<things><parameters><scale x="1" y="1" z="1"/></parameters></things>'
    assert parse(raw)[1] == []
    for broken in (
        raw.replace(b'x="1"', b'x="10"'),
        raw.replace(b"parameters", b"extra"),
        raw.replace(b"</things>", b"<volume/></things>"),
        b"<other/>",
    ):
        try:
            parse(broken)
            raise AssertionError("accepted bad geometry")
        except ValueError:
            pass
    return count


def test_reference():
    assert checks() == 48
    assert capacity(2, 3, {(0, 0), (1, 0), (1, 2)}) == 2
    assert not set(DEVELOP).intersection(CONFIRM)
    full = []
    for j in range(5):
        pts = {i: np.array([i, j, 7.0]) for i in range(0, 105, 4)}
        edges = [(i, i + 4) for i in range(0, 100, 4)]
        if j == 4:
            edges.remove((44, 48))
        full.append(Strand(j, pts, edges))
    banks = prepare(full, 0, 26.0, 74.0)
    assert [len(a) for a in banks] == [5, 5]
    assert true_pairs(full, 0, 26.0, 74.0, *banks) == {(i, i) for i in range(4)}
    assert true_pairs(full, 0, 26.0, 74.0, banks[0], banks[1][::-1]) == {
        (i, 4 - i) for i in range(4)
    }


def test_elastic():
    z, y, x = np.indices((65, 48, 48))
    w = 24.0 + 3.0 * np.sin(np.pi * z / 64.0) ** 2
    a = np.exp(-((x - w) ** 2 + (y - 21.0) ** 2) / 6.0)
    ct = Scan(a, np.zeros(3))
    straight = np.linspace([0.0, 24.0, 21.0], [64.0, 24.0, 21.0], 25)[None]
    truth = np.stack([np.arange(65), w[:, 0, 0], np.full(65, 21.0)], axis=-1)
    got, _, _ = relax(ct, 2, straight)
    assert np.allclose(got[:, [0, -1]], straight[:, [0, -1]])
    assert metric(got[0], truth)[0] < metric(straight[0], truth)[0]
    bad = straight.copy()
    bad[0, 1, 1] = 4.99
    assert not fits(ct, 2, bad)[0]
    try:
        relax(ct, 2, bad)
        raise AssertionError("accepted out-of-frame points")
    except ValueError:
        pass
    assert ranking([], [], {}) == [] and greedy([], []) == []
    assert plausible(np.zeros((9, 12))).shape == (104, 2)


def simple_case():
    # Three known paths. Abrupt changes in background intensity must not
    # affect a patch's zero-centered, unit-norm vector.
    z, y, x = np.indices((72, 68, 132))
    data = np.full_like(x, 0.10, dtype=float)
    lines = []
    for i, u in enumerate([20, 61, 102]):
        q = u + 3.0 * np.sin(z * np.pi / 71.0) ** 2
        data += 0.75 * np.exp(-((x - q) ** 2 + (y - 33.0) ** 2) / 4.0)
        p = {
            k: np.array([117.0 + u + 3.0 * np.sin(k * np.pi / 71.0) ** 2, 261.0, 410.0 + k])
            for k in range(72)
        }
        edges = [(k, k + 1) for k in range(71)]
        lines.append(Strand(70 + i, p, edges))
    buf = io.BytesIO()
    tifffile.imwrite(buf, (data * 255).astype(np.uint8), photometric="minisblack")
    ct = Scan.load(buf.getvalue(), [117.0, 228.0, 410.0])
    return ct, lines


def test_blind():
    ct, lines = simple_case()
    faces = [427.0, 464.0]
    banks = prepare(lines, 2, *faces)
    tips = [[arm.tip for arm in s] for s in banks]
    assert [len(v) for v in tips] == [3, 3]
    row = assess_field(lines, ct, 0, "s1", 2, faces, banks, "band")
    assert row["available"] == 3 and row["scores"]["strip"]["right"] == 3
    assert all(z["local"] for z in row["records"]["strip"])
    aa, bb = tips[0][::-1], tips[1]
    cand = candidates(aa, bb, ct, 2)
    picked = ranking(aa, bb, cand)
    assert len(picked) == 3 and all(z.left + z.right == 2 and shortlist(z) for z in picked)
    # With every right tip removed, no amount of CT support invents a mate.
    assert ranking(aa, [], candidates(aa, [], ct, 2)) == []
    assert not candidates(aa[:1], bb[:1], ct, 2)
    blank = Scan(np.zeros_like(ct.image), ct.origin)
    assert not ranking(aa, bb, candidates(aa, bb, blank, 2))
    # A perfect duplicate across the cut makes the best assignment nonunique.
    clone = [bb[0], bb[0]]
    tied = ranking(aa[-1:], clone, candidates(aa[-1:], clone, ct, 2))
    assert len(tied) == 1 and tied[0].margin < 1.0e-7 and not shortlist(tied[0])
    # Every lower node identity changes; hidden nodes vanish, and high-side
    # nodes now belong to different trees. The algorithm must not notice.
    arms = []
    for arm in lines:
        for side, f in zip((-1, 1), faces):
            pts = {811 - k: p for k, p in arm.points.items() if side * (p[2] - f) >= 0.0}
            edges = [
                (811 - j, 811 - i)
                for i, j in arm.edges
                if 811 - i in pts and 811 - j in pts
            ]
            arms.append(Strand(1500 + side * arm.tree, pts, edges[::-1]))
    c, d = [[v.tip for v in s] for s in prepare(arms[::-1], 2, *faces)]
    k = ranking(c, d, candidates(c, d, ct, 2))
    assert len(k) == 3 and all(v.left == v.right for v in k)
    assert np.allclose(sorted(support(v) for v in k), sorted(support(v) for v in picked))
    # The same physical curve in the other two coordinate orders.
    for axis, roll in ((0, 1), (1, 2)):
        rotated = Scan(
            np.transpose(ct.image, np.roll(np.arange(3), -roll)), np.roll(ct.origin, roll)
        )
        ep = [
            Strand(s.tree, {j: np.roll(p, roll) for j, p in s.points.items()}, s.edges)
            for s in lines
        ]
        lo_tips, hi_tips = [[v.tip for v in b] for b in prepare(ep, axis, *faces)]
        alt = ranking(lo_tips, hi_tips, candidates(lo_tips, hi_tips, rotated, axis))
        assert np.allclose(sorted(support(v) for v in k), sorted(support(v) for v in alt))


def core_tests():
    test_reference()
    test_elastic()
    test_blind()


if __name__ == "__main__":
    core_tests()
