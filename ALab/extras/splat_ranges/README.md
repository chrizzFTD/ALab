# ALab's Gaussian splat capture, sorted for range reads

A modified copy of `../alab_sdr_splat.usdc`, kept as one ordinary
`ParticleField3DGaussianSplat` prim, whose splats are in an order that lets a
viewer read the ones its camera needs as byte ranges. Open
[`../alab_splat_ranged_with_camera.usda`](../alab_splat_ranged_with_camera.usda).
Any USD application opens it as the one field it is.

Netflix Animation Studios ALab Copyright 2025 Netflix, Inc. All rights
reserved. The [ASWF Digital Assets License v1.1](LICENSE.md) applies to these
files as to the originals. They are not from ALab's authors, who have not
reviewed or endorsed them. They are for software development, benchmarking and
demonstration, as the licence allows.

This is an exploration branch. It is not meant to be merged.

## How it differs from the original

- The same 2,274,589 splats, in another order: in five levels by opacity times
  their two longest axes, the largest first (20,000, 60,000, 240,000, 640,000
  and the rest), and along a Hilbert curve inside each level.
- Positions are floats as before. Scales, orientations, opacities and harmonics
  are halves. Scales are absolute and orientations have unit length.
- Two files make up the one prim, both loaded by its payload:
  - `alab_sdr_splat_ranged.usdc` (77 MB, a plain git file): positions, scales,
    orientations, opacities, the degree-0 harmonics again on their own
    (`costa:radiance:sphericalHarmonicsDegree0h`), and an index of chunks of
    1,024 splats (`costa:chunks:*`: splats, level, bounds, core box,
    importance, and a check of each chunk's first position);
  - `alab_sdr_splat_ranged_sh.usdc` (218 MB, Git LFS): the harmonics, all 16
    coefficients a splat.
- `../alab_splat_ranged.usda` stands in for `../alab_splat.usda`: the same
  transform, the field as a payload with an `extentsHint`, and only the SDR
  capture: no variants.
- The `costa:` attributes are custom attributes. Other applications ignore them.

ALab's own files are as published. Through `/camera/camera` at times 1, 300 and
547, and turned 90° at 300, costa's frames of this prim measure 60.9 to 63.6 dB
against frames of the original.

`lfs_probe.bin` was a 64-byte test of whether this fork accepts new Git LFS
objects; it does. It is not part of the capture.

Git LFS in a fork is billed to the parent repository's owner: GitHub counts
the storage of an LFS object pushed to a fork, and every download of it,
against the root of the repository network
([GitHub's documentation](https://docs.github.com/en/repositories/working-with-files/managing-large-files/collaboration-with-git-large-file-storage)).
Do not point a viewer that others use at `alab_sdr_splat_ranged_sh.usdc` here.

## Make them again

```bash
git lfs pull --include "ALab/extras/alab_sdr_splat.usdc"
pip install usd-core numpy
python ALab/extras/splat_ranges/make_ranges.py \
  ALab/extras/alab_sdr_splat.usdc ALab/extras/splat_ranges
```

The geometry file is a plain git file (`.gitattributes`): a viewer that reads
sizes from the repository's listing would see an LFS file as its pointer's
size. The harmonics are over GitHub's 100 MB limit for a plain file, so they are
in LFS.

## The tiles' index

`tiles_index.json` describes the 428 tiles of `../splat_tiles` (on the fork's
branch `claude/confident-bohr-9sc3po`, commit `0e5f220`): for each, its splats,
level, middle, the box of its centres between the 3rd and 97th percentiles, its
summed opacity times area, and its file's size. It lets a viewer rank and evict
the tiles exactly as it ranks the chunks of the sorted prim, so that the two
layouts can be compared with the same pool, ranking and eviction.
