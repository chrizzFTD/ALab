# ALab's Gaussian splat capture, in tiles

A modified copy of `../alab_sdr_splat.usdc`, cut into tiles so that a viewer
can load what its camera sees first. Open
[`../alab_splat_tiled_with_camera.usda`](../alab_splat_tiled_with_camera.usda).

Netflix Animation Studios ALab Copyright 2025 Netflix, Inc. All rights
reserved. The [ASWF Digital Assets License v1.1](LICENSE.md) applies to these
files as to the originals. The tiles are not from ALab's authors, who have not
reviewed or endorsed them.

## How it differs from the original

- One file of 537 MB is 428 files of up to 1 MB each, 269 MB in all.
- The 2,274,589 splats are all there, in another order: in five levels by size
  times opacity, the largest first, and by place inside a level.
- Every number is a half instead of a float. Scales are absolute and
  rotations have unit length.
- Positions are relative to their tile, which has a translation of its own.
- `../alab_splat_tiled.usda` stands in for `../alab_splat.usda`. It has each
  tile as a payload with an `extentsHint`, and only the SDR capture: no
  variants.

ALab's own files are as published. Through `/camera/camera` at times 1, 300 and
547, frames of the tiles measure 53 dB against frames of the original.

## Make them again

```bash
git lfs pull --include "ALab/extras/alab_sdr_splat.usdc"
pip install usd-core numpy
python ALab/extras/splat_tiles/make_tiles.py \
  ALab/extras/alab_sdr_splat.usdc ALab/extras/splat_tiles
```

The tiles are plain git files and not Git LFS (`.gitattributes`): a viewer
that reads sizes from the repository's listing would see an LFS file as its
pointer's 134 bytes.
