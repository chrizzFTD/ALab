"""Sorts ALab's Gaussian splat capture so that a viewer can read the splats its
camera needs as byte ranges, and keeps it one ordinary ParticleField3DGaussianSplat.

    python make_ranges.py <alab_sdr_splat.usdc> <output directory>

Needs usd-core (26.03 or later) and numpy. Writes

- alab_sdr_splat_ranged.usdc: positions, scales, orientations, opacities, the
  degree-0 harmonics again on their own, and an index of the chunks;
- alab_sdr_splat_ranged_sh.usdc: the harmonics, all 16 coefficients a splat;
- ../alab_splat_ranged.usda, which loads both onto one prim, as a payload, in
  place of ../alab_splat.usda.

The splats are cut into levels by opacity times their two longest axes, the
largest first, and ordered along a Hilbert curve inside each level. A chunk is
CHUNK consecutive splats that do not cross a level. Every array is in that one
order, so a chunk is one slice of each array.
"""

import os
import sys
import zlib

import numpy as np
from pxr import Sdf, Vt

CHUNK = 1024
# Where the levels end, by rank of opacity x area.
LEVELS = (20_000, 80_000, 320_000, 960_000)
TRANSFORM = (
    "( (156.62323975946586, -14.504396813283966, 14.925925108068377, 0), "
    "(13.835221110785671, -12.091359437091958, -156.92796335828334, 0), "
    "(15.548228968745558, 156.86752850748252, -10.715926273058074, 0), "
    "(68.63612747192383, 139.93829154968262, 112.14171981811523, 1) )"
)
BITS = 10


def hilbert(points):
    """Hilbert keys of `points` in their 1st-99th percentile box (Skilling's transform)."""
    low, high = np.percentile(points[:: max(1, len(points) // 20000)], [1, 99], axis=0)
    q = np.clip((points - low) / np.maximum(high - low, 1e-9), 0, 1 - 1e-9)
    x = (q * (1 << BITS)).astype(np.int64).T.copy()
    m = 1 << (BITS - 1)
    bit = m
    while bit > 1:
        mask = bit - 1
        for i in range(3):
            on = (x[i] & bit) != 0
            x[0] = np.where(on, x[0] ^ mask, x[0])
            t = np.where(on, 0, (x[0] ^ x[i]) & mask)
            x[0] ^= t
            x[i] ^= t
        bit >>= 1
    for i in range(1, 3):
        x[i] ^= x[i - 1]
    t = np.zeros_like(x[0])
    bit = m
    while bit > 1:
        t = np.where((x[2] & bit) != 0, t ^ (bit - 1), t)
        bit >>= 1
    for i in range(3):
        x[i] ^= t
    key = np.zeros(x.shape[1], np.uint64)
    for b in range(BITS - 1, -1, -1):
        for i in range(3):
            key = (key << np.uint64(1)) | ((x[i] >> b) & 1).astype(np.uint64)
    return key


def check(position):
    """What a viewer compares a chunk's first splat with: a CRC of its position."""
    return zlib.crc32(np.asarray(position, "<f4").tobytes()) & 0x7FFFFFFF


def main(source, out):
    capture = Sdf.Layer.FindOrOpen(source)
    prim = capture.rootPrims[0]

    def read(name, width):
        return np.array(prim.attributes[name].default, dtype=np.float32).reshape(-1, width)

    positions = read("positions", 3)
    count = len(positions)
    scales = np.abs(read("scales", 3))
    opacities = read("opacities", 1)[:, 0]
    # GfQuatf holds x, y, z, then w; Vt.QuathArray.FromNumpy takes the same.
    orientations = read("orientations", 4)
    orientations /= np.linalg.norm(orientations, axis=1, keepdims=True)
    harmonics = read("radiance:sphericalHarmonicsCoefficients", 48)

    longest = np.sort(scales, axis=1)
    weight = opacities * longest[:, 2] * longest[:, 1]
    ranked = np.argsort(-weight, kind="stable")
    ends = (0, *LEVELS, count)
    order, chunks = [], []
    for level, (start, end) in enumerate(zip(ends, ends[1:])):
        ids = ranked[start:end]
        ids = ids[np.argsort(hilbert(positions[ids].astype(np.float64)), kind="stable")]
        first = sum(len(o) for o in order)
        order.append(ids)
        chunks += [(level, first + c, first + min(c + CHUNK, len(ids))) for c in range(0, len(ids), CHUNK)]
    order = np.concatenate(order)

    p, s, q, a, h = positions[order], scales[order], orientations[order], opacities[order], harmonics[order]
    reach = 3 * s.max(axis=1, keepdims=True)
    counts, levels, bounds, cores, importance, checks = [], [], [], [], [], []
    for level, start, end in chunks:
        cut = slice(start, end)
        counts.append(end - start)
        levels.append(level)
        bounds += [(p[cut] - reach[cut]).min(axis=0), (p[cut] + reach[cut]).max(axis=0)]
        cores += list(np.percentile(p[cut], [3, 97], axis=0))
        importance.append(float(weight[order][cut].sum()))
        checks.append(check(p[start]))

    names = Sdf.ValueTypeNames
    half = lambda values: values.astype(np.float16)

    def layer(path):
        target = Sdf.Layer.CreateNew(path)
        target.defaultPrim = "splats"
        return target, Sdf.PrimSpec(target, "splats", Sdf.SpecifierDef, "ParticleField3DGaussianSplat")

    def write(spec, name, kind, value, custom=False, uniform=False):
        variability = Sdf.VariabilityUniform if uniform else Sdf.VariabilityVarying
        Sdf.AttributeSpec(spec, name, kind, variability, custom).default = value

    path = os.path.join(out, "alab_sdr_splat_ranged.usdc")
    target, splats = layer(path)
    splats.customData = {"costaChunks": "See ALab/extras/splat_ranges/README.md"}
    # Named to sort first: the crate writes a prim's arrays in the order of their names.
    write(splats, "costa:chunks:version", names.Int, 1, True, True)
    write(splats, "costa:chunks:counts", names.IntArray, Vt.IntArray(counts), True, True)
    write(splats, "costa:chunks:levels", names.IntArray, Vt.IntArray(levels), True, True)
    write(splats, "costa:chunks:bounds", names.Float3Array, Vt.Vec3fArray.FromNumpy(np.array(bounds, np.float32)), True, True)
    write(splats, "costa:chunks:cores", names.Half3Array, Vt.Vec3hArray.FromNumpy(half(np.array(cores))), True, True)
    write(splats, "costa:chunks:importance", names.FloatArray, Vt.FloatArray(importance), True, True)
    write(splats, "costa:chunks:checks", names.IntArray, Vt.IntArray(checks), True, True)
    write(splats, "costa:radiance:sphericalHarmonicsDegree0h", names.Half3Array,
          Vt.Vec3hArray.FromNumpy(half(h[:, :3])), True)
    write(splats, "positions", names.Point3fArray, Vt.Vec3fArray.FromNumpy(p))
    write(splats, "scalesh", names.Half3Array, Vt.Vec3hArray.FromNumpy(half(s)))
    write(splats, "orientationsh", names.QuathArray, Vt.QuathArray.FromNumpy(half(q)))
    write(splats, "opacitiesh", names.HalfArray, Vt.HalfArray.FromNumpy(half(a)))
    write(splats, "radiance:sphericalHarmonicsDegree", names.Int, 3, uniform=True)
    low, high = (p - reach).min(axis=0), (p + reach).max(axis=0)
    write(splats, "extent", names.Float3Array, Vt.Vec3fArray([tuple(map(float, low)), tuple(map(float, high))]))
    target.Save()

    target, splats = layer(os.path.join(out, "alab_sdr_splat_ranged_sh.usdc"))
    write(splats, "radiance:sphericalHarmonicsCoefficientsh", names.Half3Array,
          Vt.Vec3hArray.FromNumpy(half(h).reshape(-1, 3)))
    target.Save()

    point = lambda values: "(" + ", ".join(f"{v:.6g}" for v in values) + ")"
    with open(os.path.join(out, "..", "alab_splat_ranged.usda"), "w") as root:
        root.write(
            "#usda 1.0\n(\n"
            '    doc = "ALab\'s SDR splat capture, sorted for range reads. See splat_ranges/README.md."\n'
            "    metersPerUnit = 0.01\n"
            '    defaultPrim = "root"\n)\n\n'
            'def Xform "root" (\n    kind = "assembly"\n)\n{\n'
            '    def Xform "alab_splat_hrc" (\n        kind = "group"\n    )\n    {\n'
            f"        matrix4d xformOp:transform:transform1 = {TRANSFORM}\n"
            '        uniform token[] xformOpOrder = ["xformOp:transform:transform1"]\n\n'
            '        def "alab_splat" (\n'
            '            kind = "component"\n'
            "            prepend payload = [@./splat_ranges/alab_sdr_splat_ranged.usdc@, "
            "@./splat_ranges/alab_sdr_splat_ranged_sh.usdc@]\n"
            "        )\n        {\n"
            f"            float3[] extentsHint = [{point(low)}, {point(high)}]\n"
            "        }\n    }\n}\n"
        )
    print(f"{len(chunks)} chunks, {count} splats")


if __name__ == "__main__":
    main(*sys.argv[1:])
