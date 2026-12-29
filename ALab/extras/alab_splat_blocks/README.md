# ALab's Gaussian splat capture, in blocks

The splats of `../alab_sdr_splat.usdc`, compressed in 1,111 chunks that a viewer
can read one by one with HTTP range requests, those its camera needs first. Open
`alab_splat_blocks.usda` in place of `../alab_splat_with_camera.usda`.

Netflix Animation Studios ALab Copyright 2025 Netflix, Inc. All rights
reserved. The [ASWF Digital Assets License v1.1](LICENSE.md) applies to these
files as to the originals. They are not from ALab's authors, who have not
reviewed or endorsed them.

## How it differs from the original

- ALab's own files are as published. `alab_splat_blocks.usda` has them as its
  sublayer and adds attributes under `ranges:`, which say where each block is,
  and the type and `extent` of the field. An application that does not know them
  draws the original.
- `alab_splat_blocks.proxy.usdc` has 21,456 splats made for this folder, 144 for
  each place, which stand for the field while it loads. They are the field's
  `proxyPrim`. The field has `purpose = "render"` for that, so an application that
  draws only the purpose `default` or `proxy` does not draw the original.
- The eleven `.blocks` files are a copy of the field's 2,274,589 splats, in
  another order: cut into 149 places and sorted there by opacity times size. The
  chunks of all places take turns. No file is over 10 MB, as a CDN may fetch all
  of one before it answers for a part.
- The copy is lossy. A position is rounded to a sixteenth of the size of the
  smaller splats around it, a scale to a sixteenth of an octave, opacity and
  higher harmonics to 8 bits, the numbers of a rotation to 10 and the first
  harmonic to steps of 1/200. The copy has 105.6 MB instead of 536.8 MB.
- It was made from a copy of the original with halves for all but the
  positions, absolute scales and rotations of unit length. The size of the
  original was then set by hand in `ranges:payloadSize`.

Pictures of the blocks measure 52 to 54 dB against that copy, and the copy's 61
to 63 dB against the original, through `/camera/camera` at times 1, 300 and 547.

The blocks are plain git files, not Git LFS: LFS of a fork is charged to the
repository it was forked from.

## Make them again

With [costa](https://github.com/chrizzFTD/costa), and `alab_sdr_splat.usdc`
fetched from Git LFS:

```bash
cargo run -p costa-splats --release -- \
  ALab/extras/alab_splat_with_camera.usda \
  ALab/extras/alab_splat_blocks/alab_splat_blocks.usda
```

That starts from the original's floats, so its bytes are not quite these.
