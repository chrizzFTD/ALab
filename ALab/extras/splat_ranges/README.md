# ALab's Gaussian splat capture, in blocks to be read by byte ranges

An experiment. A copy of the splats of `../alab_sdr_splat.usdc` in blocks
that a viewer reads with HTTP range requests, as its camera needs them, with
an index of where each block is. Open
[`alab_splat_with_camera.ranges.usda`](alab_splat_with_camera.ranges.usda):
it is a layer over `../alab_splat_with_camera.usda`, which it leaves as it is.
A viewer that knows the index streams the splats from the blocks; one that
doesn't loads `../alab_sdr_splat.usdc` as before.

Netflix Animation Studios ALab Copyright 2025 Netflix, Inc. All rights
reserved. The [ASWF Digital Assets License v1.1](LICENSE.md) applies to these
files as to the originals. They are not from ALab's authors, who have not
reviewed or endorsed them.

The format, `q8-deflate` blocks and the `ParticleFieldRangesAPI` index, is
specified in costa's
[`docs/dev/splat-blocks.md`](https://github.com/chrizzFTD/costa/blob/dev/docs/dev/splat-blocks.md).

## How it differs from the original

- **The original is not changed.** `../alab_sdr_splat.usdc` (a Git LFS file of
  537 MB) is still the field's payload, and the index names its size. Nothing
  here is read from it.
- **A second copy of the splats, in two files:** `*.base.0.blocks` (38 MB)
  holds where each splat is, its shape, opacity and color;
  `*.harmonics.0.blocks` (76 MB) the rest of its harmonics. Each is under
  GitHub's 100 MB, and neither is in Git LFS.
- **All 2,274,589 splats, quantized:** positions to 16 bits within a box of
  2,048 splats, rotations to 10 bits a component, scales to 4.4 % steps,
  opacities and harmonics to 8 bits, colors to 1/256. Drawn through
  `/camera/camera` at times 1, 300 and 547, costa's frames of the blocks
  measure 53.8 to 54.2 dB against frames of the field they were made from.
- **Made from the copy on this fork's `claude/youthful-hawking-ihupdf` branch**
  (`splat_stream/`), not from the LFS file: its positions are floats as in
  the original and the rest halves, and its frames measure 61 to 63 dB
  against the original's (see that branch's README). So these blocks are a
  copy of a copy.
- **Another order:** the splats are cut into places of 16,384 by halving the
  field along its longest side, stray splats far from the rest set apart in
  places of their own, each place sorted by opacity times size and cut into
  chunks of 2,048. The first chunk of every place comes first, then
  the second, and so on.
- **A proxy, new:** `*.proxy.usdc` (2.8 MB) holds 50,000 splats, each merged
  from about 45 of the field's splats of one place, which a viewer draws where
  a place has no block yet.
- `alab_splat_with_camera.ranges.usda` is new: it applies the codeless schema
  `ParticleFieldRangesAPI` to `/root/alab_splat_hrc/alab_splat` and holds the
  index in its `ranges:*` attributes. It gives the field the purpose `render`
  and adds `/root/alab_splat_hrc/alab_splat_proxy`, of purpose `proxy`, which
  the field names with `proxyPrim`.

ALab's own files are as published.

## Make them again

With [costa](https://github.com/chrizzFTD/costa) beside this repository, and
usd-core (`pip install usd-core`):

```bash
# The fork's copy as one plain field: its harmonics are split by array edits,
# which only OpenUSD 25.11 or later composes.
git worktree add ../alab-stream claude/youthful-hawking-ihupdf
python ALab/extras/splat_ranges/flatten.py \
  ../alab-stream/ALab/extras/alab_splat_stream.usda flat.usdc

cargo run --release --manifest-path ../costa/Cargo.toml -p costa-ranges -- \
  ALab/extras/alab_splat_with_camera.usda /root/alab_splat_hrc/alab_splat \
  --splats flat.usdc --out ALab/extras/splat_ranges
```

From the LFS file itself it would be the same without `--splats`, after
`git lfs pull --include ALab/extras/alab_sdr_splat.usdc`.
