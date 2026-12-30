"""Exercise the v3/v4 adapter and known-endpoint mode without network access."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from benchmark.native import SHAPE, recover, select

from reedjoin.native import level0, windows
from reedjoin.pinned import refit
from reedjoin.scan import Scan


def test_pins():
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        src = root / "test.json"
        t = np.arange(128, dtype=float)
        z, y, x = np.indices(SHAPE, dtype=np.float32)
        img = 60.0 + 162.0 * np.exp(
            -(
                (x - 45.0 - 3.0 * np.sin(t[:, None, None] * np.pi / 127.0) ** 2) ** 2
                + (y - 60.0) ** 2
            )
            / 6.0
        )
        pts = (
            np.stack(
                [45.0 + 3.0 * np.sin(t * np.pi / 127.0) ** 2, np.full(128, 60.0), t],
                axis=-1,
            )
            * 4.0
        )
        ct = Scan(img, np.zeros(3))
        stub = {
            "version": 4,
            "type": "vc3d_fiber",
            "line_points": pts.tolist(),
            "branches": [{"other": 1}],
            "control_points": [{"position": pts[k].tolist()} for k in [0, 40, 88, 127]],
            "coordinates": {"scale_factor": 1},
        }
        chunk = root / "chunk"
        img.astype(np.uint8).tofile(chunk)
        src.write_text(json.dumps(stub))
        w, idx, d, tr = select(src, "H")
        assert (w.first, w.last, idx, d) == (40, 88, (0, 0, 0), 2)
        a = refit(w.low, w.high, ct, d)
        assert np.allclose(a.path[[0, -1]], pts[[40, 88]][:, [2, 0, 1]] / 4.0)
        assert recover((w, idx, d, tr), chunk)["dual"] < 1.5
        s = stub.copy()
        s["line_points"] = s["line_points"][::-1]
        s["control_points"] = [{"position": pts[k].tolist()} for k in [127, 88, 40, 0]]
        s["version"] = 3
        src.write_text(json.dumps(s))
        w2, _, _, _ = select(src, "P")
        assert w2.first > w2.last and np.allclose(w2.low.point, w.low.point)
        s["control_points"][1]["segment_to_next"] = {"tags": ["gap"]}
        src.write_text(json.dumps(s))
        assert not list(windows(level0(src), 2, 40.0, 88.0, 4.0))
        assert select(src, "P") is None
        s["control_points"][1].pop("segment_to_next")
        s["control_points"][1]["tags"] = ["kollesis_termination"]
        src.write_text(json.dumps(s))
        assert select(src, "P") is None
        s["control_points"][1].pop("tags")
        s["vc_open_data_coordinate_space"] = "different@L1"
        src.write_text(json.dumps(s))
        assert select(src, "P") is None


if __name__ == "__main__":
    test_pins()
