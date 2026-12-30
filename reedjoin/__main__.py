"""Review a trace through a gap in a local CT volume."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree.ElementTree import ParseError

import numpy as np
from defusedxml.common import DefusedXmlException

from .demo import demo_inputs
from .desk import annotate, known, write_review
from .native import level0, windows
from .nml import read
from .nml_output import from_root, header
from .pinned import refit
from .scan import Scan


def parser():
    p = argparse.ArgumentParser(prog="reedjoin", description=__doc__)
    s = p.add_subparsers(dest="cmd", required=True)
    d = s.add_parser("demo", help="generate a six-fiber example with no external input")
    d.add_argument("out", type=Path, help="new output folder")
    d.add_argument("--pair", action="store_true", help="demonstrate two specified ends")
    a = s.add_parser("match", help="review open ends of a WEBKNOSSOS skeleton")
    a.add_argument("nml", type=Path)
    a.add_argument(
        "--pair",
        nargs=2,
        metavar=("LOW_TREE:NODE", "HIGH_TREE:NODE"),
        help="supply both end IDs instead of asking for suggestions",
    )
    a.add_argument(
        "--all", action="store_true", help="include lower-priority non-tied matches"
    )
    a.add_argument("--offset", type=int, default=0, help="skip this many review items")
    a.add_argument("--limit", type=int, default=24, help="items per file, up to 48")
    b = s.add_parser(
        "refit", help="compare a replacement segment inside a VC3D v3 or v4 line"
    )
    b.add_argument("fiber", type=Path, help="exported VC3D JSON in full-resolution XYZ")
    b.add_argument(
        "--factor",
        type=int,
        choices=[1, 2, 4, 8],
        default=1,
        help="source voxels per CT voxel",
    )
    b.add_argument(
        "--dataset", required=True, help="WEBKNOSSOS dataset name for the new skeleton"
    )
    b.add_argument(
        "--voxel-nm", type=float, required=True, help="full-resolution voxel size in nm"
    )
    b.add_argument(
        "--window", type=int, help="choose a crossing by its number, starting at 1"
    )
    for sub in [a, b]:
        sub.add_argument(
            "--ct",
            required=True,
            type=Path,
            help="local ZYX grayscale TIFF or raw 128³ uint8 .bin",
        )
        sub.add_argument(
            "--origin",
            type=int,
            nargs=3,
            required=True,
            metavar=("X", "Y", "Z"),
            help="global XYZ of the first image voxel, in CT units",
        )
        sub.add_argument(
            "--axis", choices=list("xyz"), required=True, help="axis across the gap"
        )
        sub.add_argument(
            "--faces",
            type=float,
            nargs=2,
            required=True,
            metavar=("LOW", "HIGH"),
            help="global positions of the two faces in CT units",
        )
        sub.add_argument("--out", type=Path, required=True, help="new output folder")
    return p


def create(args):
    if args.out.exists():
        raise FileExistsError("choose an output folder that does not exist")
    if args.cmd == "demo":
        with TemporaryDirectory() as tmp:
            nml, ct = demo_inputs(tmp)
            img = Scan.load(ct, [0, 0, 0])
            root, trees = read(nml)
            pins = ["1:11", "2:12"] if args.pair else None
            rows, meta = annotate(img, 2, 40.0, 88.0, trees, pair=pins)
            path = write_review(args.out, img, meta, rows, from_root(root), sample=True)
            for f in (nml, ct):
                with (args.out / f.name).open("xb") as dst:
                    dst.write(f.read_bytes())
            return path
    d = "xyz".index(args.axis)
    lo, hi = args.faces
    if not 12.0 <= hi - lo <= 88.0:
        raise ValueError("choose an ordered gap between 12 and 88 CT voxels wide")
    if args.ct.suffix == ".bin":
        if args.ct.stat().st_size != 128**3:
            raise ValueError("expected one 128-cubed raw uint8 ZYX chunk")
        image = Scan(
            np.fromfile(args.ct, dtype=np.uint8).reshape(128, 128, 128), args.origin
        )
    else:
        image = Scan.load(args.ct, args.origin)
    if lo < image.origin[d] or hi > image.origin[d] + image.image.shape[::-1][d] - 1:
        raise ValueError("both faces must be inside the CT")
    if args.cmd == "match":
        if not 1 <= args.limit <= 48 or args.offset < 0:
            raise ValueError("use limit 1–48 and a nonnegative offset")
        if args.pair and (args.all or args.offset):
            raise ValueError("pair mode does not accept queue controls")
        root, trees = read(args.nml)
        rows, meta = annotate(
            image, d, lo, hi, trees, args.offset, args.limit, args.pair, args.all
        )
        return write_review(args.out, image, meta, rows, from_root(root), page=args.offset)
    trace = level0(args.fiber)
    eligible = list(windows(trace, d, lo, hi, args.factor))
    if not eligible:
        raise ValueError("no intact crossing with enough visible trace on both sides")
    if args.window is None and len(eligible) > 1:
        raise ValueError(f"found {len(eligible)} crossings; select one with --window")
    win = 1 if args.window is None else args.window
    if not 1 <= win <= len(eligible):
        raise ValueError("window outside the crossing list")
    w = eligible[win - 1]
    fit = refit(w.low, w.high, image, d)
    item = known(fit, w.before, w.after, f"point {w.first}", f"point {w.last}")
    meta = dict(mode="pinned", axis=d, available=len(eligible), offered=1, window=win)
    return write_review(
        args.out,
        image,
        meta,
        [item],
        header(args.dataset, args.voxel_nm),
        scale=args.factor,
    )


def main():
    p = parser()
    try:
        result = create(p.parse_args())
    except (
        ValueError,
        KeyError,
        IndexError,
        TypeError,
        OSError,
        ParseError,
        DefusedXmlException,
    ) as exc:
        p.error(str(exc))
    print(result)


if __name__ == "__main__":
    main()
