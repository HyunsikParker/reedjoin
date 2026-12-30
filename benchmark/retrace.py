"""Reproduce the newer-scan experiment. Network access is explicit and optional.

Only the 'fetch' command makes HTTPS requests. Downloads stay in CACHE. Nothing
in this module posts data, follows VC3D references, or uses account credentials.
"""

import argparse
import hashlib
import json
import re
import urllib.error
import urllib.request
from html.parser import HTMLParser
from pathlib import Path

import numpy as np

from reedjoin.desk import known, write_review
from reedjoin.geometry import local_frame
from reedjoin.nml_output import header
from reedjoin.pinned import refit
from reedjoin.scan import Scan

from .native import SHAPE, recover, select, summarize

INDEX = {
    "P": "https://dl.ash2txt.org/datasets/spiral_datasets/PHercParis4/eval_fibers/",
    "H": "https://dl.ash2txt.org/datasets/spiral_datasets/PHerc0332/20251211183505/fibers/manual/hub_fibers_266/",
}
VOLUMES = {
    "P": "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHercParis4/volumes/20260411134726-2.400um-0.2m-78keV-masked.zarr/2/",
    "H": "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0332/volumes/20251211183505-2.399um-0.2m-78keV-masked.zarr/2/",
}
DEFINITIONS = {"P": ("PHercParis4", 2400.0), "H": ("PHerc0332", 2399.0)}


class Names(HTMLParser):
    def __init__(self):
        super().__init__()
        self.names = set()

    def handle_starttag(self, tag, attrs):
        href = dict(attrs).get("href") or ""
        if tag == "a" and re.fullmatch("[a-zA-Z0-9_-]+[.]json", href):
            self.names.add(href)


def hashes():
    src = Path(__file__).with_name("checksums.json")
    return json.loads(src.read_text("utf8"))


def fetch_bytes(url, max_size):
    with urllib.request.urlopen(url, timeout=55) as response:
        if response.geturl() != url or response.status != 200:
            raise ValueError("unexpected response")
        body = response.read(max_size + 1)
    if len(body) > max_size:
        raise ValueError("unexpected download size")
    return body


def digest(b):
    return hashlib.sha256(b).hexdigest()


def ensure(file, sha, url, cap):
    if file.is_symlink():
        raise ValueError("use an ordinary cache directory")
    if file.is_file():
        if file.stat().st_size > cap or digest(file.read_bytes()) != sha:
            raise ValueError("cached input differs from benchmark: " + file.name)
        return
    if url is None:
        raise ValueError("missing input: " + file.name + "; run fetch first")
    data = fetch_bytes(url, cap) if url else bytes(128**3)
    if digest(data) != sha:
        raise ValueError("source changed: " + file.name)
    with file.open("xb") as fd:
        fd.write(data)


def listing(key):
    links = Names()
    links.feed(fetch_bytes(INDEX[key], 400000).decode("utf8"))
    if len(links.names) != {"P": 645, "H": 266}[key]:
        raise ValueError("directory changed; this benchmark pins the original releases")
    return sorted(links.names)


def cases(cache, one=None, fetch=False):
    sources = {}
    seen = set()
    for row in hashes():
        code = row["case"]
        if one and one != code:
            continue
        key = code[0]
        ix = int(code[1:]) - 1
        path = cache / (code + ".json")
        url = None
        if fetch and not path.is_file():
            if key not in sources:
                sources[key] = listing(key)
            members = sources[key]
            url = INDEX[key] + members[int((ix + 0.5) * len(members) / 80)]
        ensure(path, row["sha"], url, 18 * 1024**2)
        chosen = select(path, key)
        if chosen is None or (key, chosen[1]) in seen:
            if row["ct"] is not None:
                raise ValueError("window eligibility changed: " + code)
            continue
        if not row["ct"]:
            if one:
                raise ValueError("this file has no unique eligible window")
            raise ValueError("duplicate check changed: " + code)
        w, idx, d, trace = chosen
        seen.add((key, idx))
        chunk = cache / (code + ".bin")
        url = None
        if fetch:
            # Two absent v2 keys were defined as zero by the release metadata.
            url = "" if row["empty"] else VOLUMES[key] + "/".join(map(str, idx))
        ensure(chunk, row["ct"], url, 128**3)
        yield code, chosen, chunk


def evaluate(cache):
    groups = {k: {"P": [], "H": []} for k in ("setup", "unseen")}
    for code, choice, chunk in cases(cache):
        group = "setup" if int(code[1:]) <= 10 else "unseen"
        groups[group][code[0]].append(recover(choice, chunk))
    output = {}
    for phase, banks in groups.items():
        banks["both"] = banks["P"] + banks["H"]
        table = {}
        for label, rows in banks.items():
            subset = [v for v in rows if v["eligible"]]
            table[label] = {"full": summarize(rows), "subset": summarize(subset)}
        output[phase] = table
    return output


def view(cache, code, out):
    match = list(cases(cache, one=code))
    if not match:
        raise ValueError("choose an eligible case P01–P80 or H01–H80")
    _, (w, idx, d, trace), chunk = match[0]
    image = Scan(
        np.fromfile(chunk, dtype=np.uint8).reshape(SHAPE), 128 * np.asarray(idx[::-1])
    )
    result = refit(w.low, w.high, image, d)
    item = known(result, w.before, w.after, "low end", "high end")
    # Attach the reference only after generating the path.
    a, b = sorted([w.first, w.last])
    item["original"] = local_frame(trace.points[a : b + 1] / 4.0, d)
    meta = dict(mode="pinned", axis=d, available=1, offered=1)
    return write_review(out, image, meta, [item], header(*DEFINITIONS[code[0]]), scale=4.0)


def main():
    parser = argparse.ArgumentParser(description="Check the published VC3D path benchmark")
    tasks = parser.add_subparsers(required=True, dest="command")
    for name in ("fetch", "score", "view"):
        sub = tasks.add_parser(name)
        sub.add_argument("cache", type=Path)
        if name == "fetch":
            sub.add_argument("--only", help="fetch one input for local inspection")
        if name == "view":
            sub.add_argument("case")
        if name != "fetch":
            sub.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "fetch":
        args.cache.mkdir(mode=0o700, parents=True, exist_ok=True)
        if args.only and args.only not in [x["case"] for x in hashes()]:
            parser.error("unknown case")
        n = 0
        for code, _, _ in cases(args.cache, args.only, True):
            print(code, "verified")
            n += 1
        print(n, "input pairs")
    elif args.command == "view":
        print(view(args.cache, args.case, args.out))
    else:
        if args.out.exists():
            parser.error("choose a new output file")
        result = evaluate(args.cache)
        with args.out.open("x") as fp:
            json.dump(result, fp, indent=2, allow_nan=False)
            fp.write("\n")
        print(json.dumps(result["unseen"]["both"]["full"], indent=2))


if __name__ == "__main__":
    main()
