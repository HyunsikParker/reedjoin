# Reproducing the comparisons

[Data sources and terms](SOURCES.md) · [Return to Reedjoin](README.md)

## File formats

Use a grayscale, isotropic stack in Z, Y, X page order. A TIFF can hold unsigned integers or finite floating-point values. A `.bin` file must be a single 128 × 128 × 128 unsigned 8-bit chunk in C order. All coordinates passed to the CLI are global XYZ. Give the first voxel of the crop with `--origin X Y Z`. The faces use the resolution of the CT, even when a source line uses a finer grid.

NML. Supply a plain WEBKNOSSOS skeleton with isotropic scale, zero offset and open ends. The nodes and image must use the same resolution. A volume reference in the file is ignored. The reader follows only edges in the skeleton. The suggestion tool skips branches, closed loops and components that already cross the gap.

VC3D. Use the exported `line_points` of a single version 3 or 4 fiber in level-0 XYZ. This mode re-estimates a section of an existing line. It skips tagged intervals, marked breaks and failed spans. Branch references stay in the original file. The export is a new skeleton layer, not an edit to a live object store.

For example, if a level-2 TIFF begins at (256, 384, 640) and a line crosses Z = 680 to 728:

```sh
python -m reedjoin refit fiber.json --ct crop.tif --origin 256 384 640 \
  --axis z --faces 680 728 --factor 4 --dataset MyVolume --voxel-nm 2400 \
  --out refitted
```

Here, one CT voxel spans four source voxels per axis. The new skeleton uses the full-resolution coordinates and voxel size. With several eligible crossings, `--window 1` selects the first in source order. Supply a crop from the same volume as the exported trace. The CLI cannot infer that identity from a plain TIFF.

## Fitting a path

The solver receives the visible ends of each trace and the CT. For each end, the tangent comes from 17 arc-length samples over at most 32 voxels. A usable stub has at least three points and a length of at least 16 voxels. A trace that skims the cut face provides too little axial information.

Each trial curve carries 25 transverse sections. At each section, sample a 9 × 9 grid at 1.25-voxel spacing. Subtract its mean and divide by its norm. A step in the solver uses the average of the two transverse image gradients to predict the brightness residual between adjacent sections. It fits the two components of seven internal shifts jointly. A second-difference penalty links adjacent shifts. Four bounded steps keep the endpoints fixed. A correction that would sample outside the image is discarded.

With specified endpoints, fit the same CT from a chord and a cubic Hermite curve. Average the two paths at each station. The RMS distance between the fits is the reported spread. The viewer flags a spread above 2 voxels or mean two-station patch correlation below 0.45. A bright neighbor can still attract both fits.

### Scoring the newer scans

```sh
python -m benchmark.retrace fetch local-data
python -m benchmark.retrace score local-data --out my-paths.json
```

The fetcher reads two public file lists, 160 VC3D files and the required level-2 chunks. Allow about 400 MB. It checks the [input fingerprints](benchmark/checksums.json). It neither connects to a hosted annotation store nor reads the paths or URLs embedded in the files.

For each release, sort the JSON filenames. From each of 80 equal intervals take the file at position `floor((i + 0.5) × N / 80)`, starting at i = 0. The first ten files per release establish the coordinate convention and check coverage. The other 70 per release form the test. The positions cover the index in order, so the setup files come from its first eighth.

Divide level-0 coordinates by four. Try axes in decreasing order of coordinate range, then chunk centers in increasing order. Use the first eligible 48-voxel gap with visible stubs and both initial paths inside a single 128³ chunk, including the five-voxel patch radius. Ignore repeated chunks. This left 70 cases on PHercParis4 and 68 on PHerc0332. Two absent keys on PHerc0332 use the array's declared zero fill and remain in the denominator. A zero-filled image supplies no texture; the two initial paths then stay in place.

Sample each stored and fitted line at 129 equal arc-length positions. Measure the distance from each point to its nearest sample on the other line, in both directions. Average the 258 distances, then average over paths. The units are level-2 voxels, approximately 9.6 µm on both scans. One start means CT fitting from the cubic alone. Two starts include the chord. Straight line and fixed curve use no CT.

| Scan | Paths | Chord | Fixed curve | One start | Two starts | Closer than fixed curve |
|---|---:|---:|---:|---:|---:|---:|
| PHercParis4 | 70 | 2.19 | 2.43 | 1.39 | 1.24 | 65 |
| PHerc0332 | 68 | 2.85 | 2.79 | 1.57 | 1.54 | 65 |
| Combined | 138 | 2.51 | 2.61 | 1.48 | 1.39 | 130 |

The target was a 10% reduction in mean error against both fixed curves, improvement over the cubic on 60% of cases and no increase in mean error over the cubic on either scan. All three checks passed. [Full results](results/new-scans.json) · [Counts at fixed distances](results/distance-counts.json)

## Matching disconnected traces

This is a separate test. The masks hide the middle of each trace but leave the CT visible. Download the [official fiber-skeletons archive](https://scrollprize.org/data_datasets#fiber-skeletons-2025-07) and leave it zipped.

```sh
python -m benchmark fiber-skeletons.zip --group dev --out my-dev.json
python -m benchmark fiber-skeletons.zip --group confirm --out my-cubes.json
```

Sort the eleven NML paths in the archive. Development used indices 0, 2, 6 and 9. The other seven are the test set. The benchmark removes a central slab 48 voxels wide along each axis. It constructs both banks from vertices outside the slab. It keeps tips up to 16 voxels back from each face. Names, IDs and colors never reach the matcher. A pair counts as correct if a path in the original graph runs through the hidden region between those very tips. Paths through other visible nodes do not qualify.

For each gap, a second condition drops each end independently with probability 0.20. The seed is `613 + 3 × cube_index + axis`, with X = 0. The same starting traces recur across axes and conditions. Do not add them up as independent cases.

### Assignment

Each end nominates up to eight partners by displacement and tangent agreement. Either side can nominate the pair. A strain limit and the full-patch bounds check remove implausible candidates. For each survivor, start with the cubic and fit once. The score combines short- and longer-range patch correlations, the weak part of the curve and relative center brightness, with penalties for bending and movement. [Implementation](reedjoin/track.py)

A partial linear assignment allows an unmatched end. For every link it chooses, solve the assignment again with that pair forbidden. Rank by the increase in total cost plus 0.45 times the benefit of the link over leaving it unused. The default shortlist requires an increase of at least 1.5 and a priority of at least 5. These cutoffs came from the development cubes. They are not confidence percentages.

### What the bars count

Pool the three axes across cubes of the same scroll. Reserve 20% of the summed smaller bank sizes, rounded up once per scroll. Every method has the same budget. Unfilled slots count as misses. This lets a reviewer spend fewer slots on a cut running parallel to most of the fibers.

| Method | All ends, 328 slots | Thinned, 257 slots |
|---|---:|---:|
| Nearest unused tips in the cut plane | 182 | 129 |
| Global assignment by distance | 194 | 119 |
| Midpoint extrapolation | 297 | 221 |
| Displacement and tangent agreement | 282 | 213 |
| Brightness along a fixed cubic | 286 | 210 |
| Patch score on the same cubic, no motion | 304 | 225 |
| Reedjoin | 318 | 243 |

The entire test with all ends had 1,332 possible disjoint connections. Only 1,076 survived both candidate selection and the patch bounds check. After thinning, the counts were 843 and 678. A trace can extend beyond its TIFF. Replicating edge pixels would give some of those traces false support, so the matcher leaves them out.

With all ends, the full-budget errors were 0 of 70 slots on Scroll 1 and 10 of 258 on Scroll 5. After thinning they were 0 of 54 and 14 of 203. The fixed-budget check needed at least 95% correct in each condition. The separate local shortlist needed at least 94% precision and 15% recall. The thinned budget and both recall checks missed their targets. The controls compare ways to bridge a known gap. A whole-volume neural tracer solves a different task.

[Development cubes](results/cubes-dev.json) · [Test cubes and budget curves](results/cubes-check.json)

## Software checks

```sh
python -m pytest -q
python -m benchmark.plots
```

The tests include an exhaustive assignment check on 48 small cost matrices, tie handling, missing mates, invalid geometry, three axis orders and relabeling of disconnected arms. The release check replayed both benchmarks on Python 3.13.12, NumPy 2.4.3, SciPy 1.17.1 and tifffile 2026.9.15. Chrome exports at five viewport sizes yielded ten NML files. WEBKNOSSOS 5.4.0 read all 18 trees with the expected rounded bridge coordinates.
