"""Splits ALab's Gaussian splat capture into tiles that can be streamed.

    python make_tiles.py <alab_sdr_splat.usdc> <output directory>

Needs usd-core (26.03 or later) and numpy. Writes one `.usdc` a tile, and
`../alab_splat_tiled.usda`, which holds each tile as a payload with an
`extentsHint`.
"""

import os
import sys

import numpy as np
from pxr import Sdf, Vt

# Splats a tile holds at most.
TILE = 8192
# Where the levels end, by rank: the largest splats are the first level.
LEVELS = (20_000, 80_000, 320_000, 960_000)
# What `alab_splat.usda` gives the capture.
TRANSFORM = (
    "( (156.62323975946586, -14.504396813283966, 14.925925108068377, 0), "
    "(13.835221110785671, -12.091359437091958, -156.92796335828334, 0), "
    "(15.548228968745558, 156.86752850748252, -10.715926273058074, 0), "
    "(68.63612747192383, 139.93829154968262, 112.14171981811523, 1) )"
)


def split(positions, splats):
    """Halves `splats` along their longest side until each part fits a tile."""
    if len(splats) <= TILE:
        return [splats]
    inside = positions[splats]
    # Without the strays, which would set the longest side.
    low, high = np.percentile(inside, [2, 98], axis=0)
    axis = np.argmax(high - low)
    middle = len(splats) // 2
    order = np.argpartition(inside[:, axis], middle)
    return split(positions, splats[order[:middle]]) + split(positions, splats[order[middle:]])


def main(source, out):
    layer = Sdf.Layer.FindOrOpen(source)
    prim = layer.rootPrims[0]

    def read(name, width):
        values = np.array(prim.attributes[name].default, dtype=np.float32)
        return values.reshape(-1, width)

    positions = read("positions", 3).astype(np.float64)
    count = len(positions)
    scales = np.abs(read("scales", 3))
    opacities = read("opacities", 1)
    # Quaternions with the real part last, as `Vt.QuathArray.FromNumpy` takes them.
    source_quats = prim.attributes["orientations"].default
    orientations = np.array([(*q.imaginary, q.real) for q in source_quats], dtype=np.float32)
    orientations /= np.linalg.norm(orientations, axis=1, keepdims=True)
    harmonics = read("radiance:sphericalHarmonicsCoefficients", 48)

    # How much a splat covers and hides, whatever the camera.
    longest = np.sort(scales, axis=1)
    weight = opacities[:, 0] * longest[:, 2] * longest[:, 1]
    ranked = np.argsort(-weight, kind="stable")
    ends = (0, *LEVELS, count)
    levels = zip(ends, ends[1:])
    tiles = [tile for start, end in levels for tile in split(positions, ranked[start:end])]

    names = Sdf.ValueTypeNames
    prims = []
    for number, tile in enumerate(tiles):
        name = f"tile_{number:03}"
        tile = np.sort(tile)
        # Halves are precise near zero, so positions are from the tile's middle.
        center = np.round(positions[tile].mean(axis=0), 6)
        path = os.path.join(out, f"{name}.usdc")
        target = Sdf.Layer.CreateNew(path)
        target.defaultPrim = "splats"
        splats = Sdf.PrimSpec(target, "splats", Sdf.SpecifierDef, "ParticleField3DGaussianSplat")

        def write(attribute, kind, value):
            Sdf.AttributeSpec(splats, attribute, kind).default = value

        half = lambda values: values.astype(np.float16)
        write("positionsh", names.Point3hArray, Vt.Vec3hArray.FromNumpy(half(positions[tile] - center)))
        write("orientationsh", names.QuathArray, Vt.QuathArray.FromNumpy(half(orientations[tile])))
        write("scalesh", names.Half3Array, Vt.Vec3hArray.FromNumpy(half(scales[tile])))
        write("opacitiesh", names.HalfArray, Vt.HalfArray.FromNumpy(half(opacities[tile, 0])))
        write("radiance:sphericalHarmonicsDegree", names.Int, 3)
        write(
            "radiance:sphericalHarmonicsCoefficientsh",
            names.Half3Array,
            Vt.Vec3hArray.FromNumpy(half(harmonics[tile]).reshape(-1, 3)),
        )
        target.Save()

        reach = 3 * scales[tile].max(axis=1, keepdims=True)
        low = (positions[tile] - reach).min(axis=0) - center
        high = (positions[tile] + reach).max(axis=0) - center
        point = lambda values: "(" + ", ".join(f"{v:.6g}" for v in values) + ")"
        middle = "(" + ", ".join(f"{v:.6f}" for v in center) + ")"
        prims.append(
            f'        def "{name}" (\n'
            f'            kind = "component"\n'
            f"            payload = @./splat_tiles/{name}.usdc@\n"
            f"        )\n        {{\n"
            f"            float3[] extentsHint = [{point(low)}, {point(high)}]\n"
            f"            double3 xformOp:translate = {middle}\n"
            f'            uniform token[] xformOpOrder = ["xformOp:translate"]\n'
            f"        }}\n"
        )

    with open(os.path.join(out, "..", "alab_splat_tiled.usda"), "w") as root:
        root.write(
            "#usda 1.0\n(\n"
            '    doc = "ALab\'s SDR splat capture in tiles. See splat_tiles/README.md."\n'
            "    metersPerUnit = 0.01\n"
            '    defaultPrim = "root"\n)\n\n'
            'def Xform "root" (\n    kind = "assembly"\n)\n{\n'
            '    def Xform "alab_splat_hrc" (\n        kind = "group"\n    )\n    {\n'
            f"        matrix4d xformOp:transform:transform1 = {TRANSFORM}\n"
            '        uniform token[] xformOpOrder = ["xformOp:transform:transform1"]\n\n'
            + "\n".join(prims)
            + "    }\n}\n"
        )
    print(f"{len(tiles)} tiles, {count} splats")


if __name__ == "__main__":
    main(*sys.argv[1:])
