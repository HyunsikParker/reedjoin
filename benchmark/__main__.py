"""Run the public masked experiment and write aggregates, never CT or NML data."""

import argparse
import json
from pathlib import Path

from .field import collect, evaluate_pool, summary
from .masked import CONFIRM, DEVELOP


def aggregates(rows):
    cuts = []
    for row in rows:
        rec = {k: v for k, v in row.items() if k != "records"}
        rec["local"] = sum(z["local"] for z in row["records"]["strip"])
        rec["local_hits"] = sum(z["local"] and z["ok"] for z in row["records"]["strip"])
        cuts.append(rec)
    budgets = {}
    for k in ("band", "drop"):
        subset = [r for r in rows if r["kind"] == k]
        budgets[k] = {
            str(p): evaluate_pool(subset, fraction=p / 100.0)
            for p in [5, 10, 15, 20, 25, 30, 40, 50, 70, 100]
        }
    return {"counts": summary(rows), "curves": budgets, "cuts": cuts}


def run(path, group):
    return aggregates(collect(path, {"dev": DEVELOP, "confirm": CONFIRM}[group]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--group", choices=["dev", "confirm"], default="confirm")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    if args.out.exists():
        p.error("choose a new file")
    result = run(args.archive, args.group)
    with args.out.open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    print(json.dumps(result["counts"], indent=2))


if __name__ == "__main__":
    main()
