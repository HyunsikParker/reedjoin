# Scans, references and licenses

The [Vesuvius Challenge](https://scrollprize.org/2026_open_problems#fibers-as-connectivity-clues) describes how a continuous fiber can help locate a papyrus sheet. Reedjoin works on the geometry of a trace.

## Data used here

- PHercParis4, scan 20260411134726. The [release notes](https://scrollprize.org/data/datasets/spiral-input-PHercParis4-README.md) describe the coordinate exception for [evaluation fibers](https://dl.ash2txt.org/datasets/spiral_datasets/PHercParis4/eval_fibers/). The trace positions are in level-0 voxels. The images come from [level 2](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHercParis4/volumes/20260411134726-2.400um-0.2m-78keV-masked.zarr/2/.zarray).
- PHerc0332, scan 20251211183505. The [hub release](https://dl.ash2txt.org/datasets/spiral_datasets/PHerc0332/20251211183505/fibers/manual/hub_fibers_266/) contains 266 VC3D files. See the [release notes](https://dl.ash2txt.org/datasets/spiral_datasets/PHerc0332/20251211183505/README.md) and [level-2 image metadata](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0332/volumes/20251211183505-2.399um-0.2m-78keV-masked.zarr/2/.zarray).
- Scrolls 1 and 5. The [fiber-skeletons collection](https://scrollprize.org/data_datasets#fiber-skeletons-2025-07) supplies paired NML and TIFF files. The experiment uses the skeletons and CT images, not the raster label masks. See the [archive guide](https://dl.ash2txt.org/datasets/fiber-skeletons/README.txt).

The [published data](https://scrollprize.org/data) include CT images and annotations. The [server terms](https://dl.ash2txt.org/LICENSE.txt) and [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) apply to the data as specified by the publishers. Keep downloaded scans, line files and any review pages made from them private. This repository contains code, checksums, aggregate measurements and a generated phantom. Its MIT license covers the software.

## Credit

Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge – CT Scans of Herculaneum Papyri.* Vesuvius Challenge.

Data for the legacy Scroll 1 test were obtained from the EduceLab-Scrolls dataset. Parsons, S., Parker, C. S., Chapman, C., Hayashida, M., & Seales, W. B. (2023). [EduceLab-Scrolls: Verifiable Recovery of Text from Herculaneum Papyri using X-ray CT](https://doi.org/10.48550/arXiv.2304.02084). arXiv.

## Formats and related tools

[WEBKNOSSOS NML](https://docs.webknossos.org/webknossos/data/nml.html) describes the skeleton elements. [VC3D line annotations](https://github.com/ScrollPrize/villa/blob/main/volume-cartographer/docs/line_annotation_fibers.md) document the exported fiber format and tagged breaks. The [Zarr v2 specification](https://zarr-specs.readthedocs.io/en/latest/v2/v2.0.html) defines the value of absent chunks.

The [Vesuvius neural tracer](https://github.com/ScrollPrize/villa/blob/main/vesuvius/src/vesuvius/neural_tracing/tracers/fibers/README.md) follows fibers from seeds. [Fiber Continuity](https://github.com/blucca/fiber-continuity/blob/main/README.md) checks traced lines against references. Reedjoin starts at an interruption with visible stubs on either side. Its comparisons use the same end marks and review budgets for each competing interpolation or matching rule.
