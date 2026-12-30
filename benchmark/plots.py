"""Build GitHub-ready SVG comparisons from aggregate counts only."""

import json
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent / "results"
INK = "#182d28"
MUTED = "#546661"
MAIN = "#05634f"
GOLD = "#a26a2e"


def chart(title, subtitle, left, right, spec, foot):
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="514" viewBox="0 0 1200 514" role="img">',
        f"<title>{escape(title)}</title>",
        f"<desc>{escape(subtitle)}</desc>",
        '<rect width="1200" height="514" fill="#f7f6f0"/>',
    ]

    def text(
        x, y, body, size=20, color=INK, align="start", weight="400", font="Arial,sans-serif"
    ):
        parts.append(
            f'<text x="{x}" y="{y}" font-family="{font}" text-anchor="{align}" font-size="{size}" font-weight="{weight}" fill="{color}">{escape(str(body))}</text>'
        )

    def rule(x, y, u, v, c="#ccd6ce"):
        parts.append(f'<path d="M{x} {y}L{u} {v}" stroke="{c}"/>')

    text(35, 52, title, 37, font="Georgia,serif")
    text(36, 88, subtitle, 21, MUTED)
    rule(36, 111, 1164, 111)
    rule(206, 125, 206, 440)
    rule(684, 125, 684, 440)
    text(36, 153, "Method", 19, MUTED)
    text(230, 154, left, 24, weight="600")
    text(709, 154, right, 24, weight="600")
    names, values, labels = spec
    n = len(names)
    for i, name in enumerate(names):
        y = 181 + int(235 * i / max(1, n - 1))
        hue = MAIN if i == 0 else GOLD if i == 1 else "#82978f"
        text(
            36, y + 7, name, 20, MAIN if i == 0 else INK, weight="600" if i == 0 else "400"
        )
        for j, x in enumerate([230, 709]):
            w = 335
            parts.append(
                f'<rect x="{x}" y="{y - 9}" width="{w}" height="18" fill="#e3e7df"/>'
            )
            parts.append(
                f'<rect x="{x}" y="{y - 9}" width="{values[i][j] * w:.2f}" height="18" fill="{hue}"/>'
            )
            text(
                x + w + 99,
                y + 7,
                labels[i][j],
                20,
                INK,
                "end",
                weight="600" if i == 0 else "400",
                font="monospace",
            )
    rule(36, 453, 1164, 453)
    text(36, 488, foot, 19, MUTED)
    return "\n".join(parts + ["</svg>"]) + "\n"


def make():
    data = json.loads((ROOT / "new-scans.json").read_text())["unseen"]
    labels = ("P", "H")
    choices = ("dual", "single", "cubic", "chord")
    names = ["Two starts", "One start", "Fixed curve", "Straight line"]
    means = [[data[k]["full"][c] for k in labels] for c in choices]
    vals = [[x / 3.0 for x in y] for y in means]
    marks = [[f"{x:.2f}" for x in row] for row in means]
    s = chart(
        "How close was the fit to the stored line?",
        "Mean distance in CT voxels. Shorter bars mean a closer match. Both ends were given.",
        f"PHercParis4  /  {data['P']['full']['n']} paths",
        f"PHerc0332  /  {data['H']['full']['n']} paths",
        (names, vals, marks),
        "Scale: 0 to 3 voxels. Each path counts once. Two empty image chunks remain in the test.",
    )
    (ROOT / "paths.svg").write_text(s)
    scores = json.loads((ROOT / "cubes-check.json").read_text())["counts"]
    methods = [
        ("strip", "Reedjoin"),
        ("fixed", "Fixed patches"),
        ("aim", "Midpoint"),
        ("bend", "Bending"),
        ("bright", "Brightness"),
        ("tip", "Distance"),
        ("greedy", "Nearest free"),
    ]
    vals = []
    marks = []
    for key, name in methods:
        vals.append(
            [scores[f"{k}_{key}"] / scores[f"{k}_budget"] for k in ("band", "drop")]
        )
        marks.append([str(scores[f"{k}_{key}"]) for k in ("band", "drop")])
    s = chart(
        "Which fiber continues across the gap?",
        "Correct pairs at the same review budget. Longer bars mean more matches to the hidden traces.",
        f"All ends  /  {scores['band_budget']} slots",
        f"Thinned  /  {scores['drop_budget']} slots",
        ([n for _, n in methods], vals, marks),
        "Bars span 0 to 100% of each budget. Thinning removes each end with 20% probability.",
    )
    (ROOT / "matches.svg").write_text(s)


if __name__ == "__main__":
    make()
