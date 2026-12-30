# Reedjoin

A papyrus fiber can fade from view in one CT slice and reappear farther along the scan. A smooth curve between the two marks can still stray onto the next fiber. Reedjoin holds the marks in place and adjusts the line between them to follow the texture in the scan.

[Inspect a path with both ends fixed](https://hyunsikparker.github.io/reedjoin/pinned.html) · [Try six proposed joins](https://hyunsikparker.github.io/reedjoin/) · [Reproduce the tests](METHOD.md)

Move the section slider. Watch the green dot in the transverse view, then turn off the overlays to check the wall of the fiber. The amber dashes show the curve predicted by the two end tangents. Keep a path to export a new WEBKNOSSOS skeleton. The browser examples use synthetic data.

[![Three CT slices through a synthetic fiber, with the proposed path in green and the fixed curve in amber](results/review.png)](https://hyunsikparker.github.io/reedjoin/)

## When both ends are known

In a test on 138 paths from two scans, the CT fit came closer to the recorded line than a cubic curve on 130 paths. Mean distance fell from **2.61 to 1.39 voxels**. At two voxels or less, the count rose from 64 paths to 118. Each path counted once.

![Mean errors on PHercParis4 and PHerc0332. The two-start fit has the lowest error on both scans.](results/paths.svg)

One fit starts from the straight chord. A second starts from the curve defined by the end tangents. In each fit, seven internal points move together to keep neighboring cross sections alike. The green line runs halfway between the fitted paths. The spread tells you how far apart the two answers are.

The test used the level-2 CT volumes of PHercParis4 and PHerc0332. Each 48-voxel gap came from a different image chunk. The solver saw the end marks, the direction of the visible trace at each end and the CT. The scorer compared the answer with the intervening line in the published VC3D file. Those lines serve as references, not measurements of the exact center of a fiber.

## When several ends could match

Reedjoin also takes a collection of disconnected NML traces. It ranks possible partners across a gap and lets either end go unused. Removing a proposed pair and solving again gives its swap cost. A low cost means another assignment works almost as well.

![On seven held-out cubes, 318 of 328 slots contained correct joins with all ends present. After thinning the ends, 243 of 257 were correct.](results/matches.svg)

The chart uses a fixed review budget. The tool opens with a shorter list. On the same seven cubes, **159 of 160** shortlisted pairs followed the hidden connection. That recovered only 159 of 1,332 possible pairs. Removing each end with 20% probability left 96 of 98 suggestions correct and 843 possible pairs. Both shortlists missed the 15% recall target. The thinned queue also fell short of the 95% fixed-budget target at 94.55%.

A false join can lead a surface fitter onto the wrong sheet. The tool exports only the paths you keep. The tests measure trace recovery. The effect on legibility remains untested.

## Run locally

Use Python 3.11 or newer. From a checkout:

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install ".[test]"
python -m reedjoin demo example
```

Open `example/review.html`. No server is needed. Press `K` to keep a path, `S` to pass and `← / →` to revisit a choice. Export before closing the page. Each output directory must be new.

### Select two tips yourself

```sh
python -m reedjoin match example/ends.nml --ct example/volume.tif \
  --origin 0 0 0 --axis z --faces 40 88 --pair 1:11 2:12 --out fixed
```

The two IDs are `tree:node`, low side first. Omit `--pair` to ask for suggestions. The default shows up to 24 shortlisted pairs. Use `--offset 24` for the next page. Use `--all` to inspect lower-ranked assignments as well. Exact ties stay out of the queue.

### Inspect a VC3D recording

The example below reads one public development trace and its CT chunk, a few megabytes in total. See the [data terms](SOURCES.md) first. Only the fetch command needs network access.

```sh
python -m benchmark.retrace fetch local-data --only P01
python -m benchmark.retrace view local-data P01 --out comparison
```

Open `comparison/review.html`. Turn on Recorded to add the stored line in purple. The viewer attaches this line after fitting. To refit a segment in your own VC3D export, see [coordinate conventions and commands](METHOD.md#file-formats).

### Save the result

- NML writes a new tree for each kept path, with the visible ends or just the bridge. It rounds coordinates to integer voxels.
- JSON preserves the 25 full-resolution XYZ positions along each bridge and identifies the chosen ends.
- `queue.csv` lists the proposals and measurements before review. It does not record your decisions.

The original files stay intact. A local review page embeds CT samples and trace coordinates. Store it with the scan.

[Methods and failure cases](METHOD.md) · [Data and citations](SOURCES.md) · [MIT license for the software](LICENSE)

OpenAI Codex designed, implemented, tested and documented Reedjoin for this individual Vesuvius Challenge entry. Codex also wrote the submission and made the synthetic example.
