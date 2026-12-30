"""Offline integration checks. Use only synthetic geometry."""

import json
import tempfile
from pathlib import Path

import numpy as np

from reedjoin.desk import annotate, independent, volume, write_review
from reedjoin.geometry import local_frame
from reedjoin.nml import Strand, parse
from reedjoin.nml_output import header, nml
from reedjoin.scan import Scan

from .test_core import simple_case


def test_voxel_order():
    z, y, x = np.indices((91, 101, 111))
    vol = ((7 * z + 17 * x + 21 * y) % 254 + 1).astype(np.uint8)
    image = Scan(vol, [40, 35, 7])
    import base64

    for d in range(3):
        c = local_frame([96, 81, 48], d)
        path = np.linspace(c - [24, 0, 0], c + [24, 0, 0], 25)
        part = volume(image, d, dict(path=path, base=path))
        arr = np.frombuffer(base64.b64decode(part["pixels"]), dtype=np.uint8).reshape(
            part["shape"][::-1]
        )
        for g in ([96, 81, 48], [99, 78, 39], [100, 83, 46]):
            local = (local_frame(g, d) - part["origin"]).astype(int)
            assert arr[tuple(local[::-1])] == image.sample(np.array([g]))[0]


def test_review():
    image, objs = simple_case()
    assert independent(objs, 2, 427.0, 464.0) == [[], []]
    separated = []
    for ob in objs:
        for a, b in [(0, 18), (54, 72)]:
            pts = {i: ob.points[i] for i in range(a, b)}
            separated.append(
                Strand(len(separated) + 1, pts, [(i, i + 1) for i in range(a, b - 1)])
            )
    rows, meta = annotate(image, 2, 427.0, 464.0, separated)
    assert len(rows) == 3
    sel, meta1 = annotate(image, 2, 427.0, 464.0, separated, pair=("1:17", "2:54"))
    assert len(sel) == 1 and meta1["mode"] == "pinned"
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp) / "one"
        label = 'alpha <tag> & "double"'
        file = write_review(target, image, meta, rows, header(label, 7900.0))
        s = file.read_text()
        assert "<tag>" not in s and "%%CASE%%" not in s
        data = json.loads(s.split('id="data">')[1].split("</script>")[0])
        assert data["doc"]["name"] == label
        assert len(data["items"][0]["xyz"]) == 25
        exported = nml(header(label, 7900.0), [r["joined"] for r in data["items"]])
        root, out = parse(exported)
        assert len(out) == 3 and all(len(o.points) - 1 == len(o.edges) for o in out)
        assert root.find("parameters/experiment").get("name") == label
        try:
            write_review(target, image, meta, rows, header(label, 7900.0))
            raise AssertionError("overwrote review")
        except FileExistsError:
            pass


def test_guardrails():
    doc = header("local", 7910.0)
    raw = nml(doc, [[[1, 1, 1], [2, 2, 3]]])
    assert len(parse(raw)[1]) == 1
    for value in (
        raw.replace(b'<offset x="0"', b'<offset x="2"'),
        raw.replace(
            b"</parameters>",
            b'<additionalAxes><additionalAxis name="t" /></additionalAxes></parameters>',
        ),
        raw.replace(b"<node id=", b'<node additionalCoordinate-t="7" id='),
    ):
        try:
            parse(value)
            raise AssertionError("unsupported geometry")
        except ValueError:
            pass
    try:
        Scan(np.zeros((20, 20, 20)), [0, 0, 0]).sample(np.array([[-1.0, 0.0, 0.0]]))
        raise AssertionError("replicated an image border")
    except ValueError:
        pass
