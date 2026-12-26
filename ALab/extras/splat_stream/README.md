# ALab's Gaussian splat capture, to be read by byte ranges

An experiment. A modified copy of `../alab_sdr_splat.usdc` whose splats are in
an order that lets a viewer read, with HTTP range requests, those its camera
sees first. It is still one `ParticleField3DGaussianSplat` prim. Open
[`../alab_splat_stream_with_camera.usda`](../alab_splat_stream_with_camera.usda).

Netflix Animation Studios ALab Copyright 2025 Netflix, Inc. All rights
reserved. The [ASWF Digital Assets License v1.1](LICENSE.md) applies to these
files as to the originals. They are not from ALab's authors, who have not
reviewed or endorsed them.

## How it differs from the original

- The 2,274,589 splats are all there, in another order: cut into 139 regions
  by place, each sorted by opacity times size and cut into chunks of 2,048.
  The first chunk of every region comes first, then the second of every
  region, and so on.
- Positions are floats as in the original. The other numbers are halves
  instead of floats. Scales are absolute and rotations have unit length.
- One file of 537 MB is six files of 298 MB in all. `base.usdc` has the
  geometry, `harmonics_*.usdc` the harmonics. GitHub takes no file over
  100 MB, so the harmonics are in three: a dense array, and two array edits
  that make it longer. Reading those needs OpenUSD 25.11 or later.
- Custom attributes under `splatStream:` are new. `firstHarmonich` repeats the
  first harmonic of every splat, so that color can be read without the other
  15. `coarse:*` is 50,000 splats merged from the field's, to be drawn where
  nothing is loaded. The others, in `index.usdc`, say where in which file each
  chunk is, what box it is in, and what its bytes check to. An application that
  does not know them draws the field without them.
- `../alab_splat_stream.usda` stands in for `../alab_splat.usda`. It has only
  the SDR capture: no variants.

ALab's own files are as published. Through `/camera/camera` at times 1, 300 and
547, costa's frames of all the splats measure 61 to 63 dB against frames of the
original.

## Make them again

```bash
git lfs pull --include "ALab/extras/alab_sdr_splat.usdc"
pip install usd-core numpy
python ALab/extras/splat_stream/make_stream.py \
  ALab/extras/alab_sdr_splat.usdc ALab/extras/splat_stream
```
