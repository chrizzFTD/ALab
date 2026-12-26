"""Writes ALab's splat capture as one prim whose arrays can be read by byte ranges.

    python make_stream.py <alab_sdr_splat.usdc> <output directory>

Needs usd-core (26.03 or later) and numpy. Writes `base.usdc`,
`harmonics_0.usdc` and so on, `coarse.usdc` and `index.usdc`, and
`../alab_splat_stream.usda`, whose one ParticleField3DGaussianSplat prim has
them as payloads and a reference.

GitHub takes no file over 100 MB, and the harmonics are 218 MB. So the first
harmonics file holds the start of the array, and each other one an array edit
that makes it longer and writes the next part. USD composes them to one array.

The splats are cut into regions by place, each region sorted by opacity times
size and cut into chunks. The file has the first chunk of every region, then
the second of every region, and so on.
"""

import hashlib
import heapq
import os
import sys
import zlib

import numpy as np
from pxr import Sdf, Usd, UsdVol, Vt

CHUNK = 2048
REGION_CHUNKS = 8
COARSE = 50_000
# Files the harmonics are split over.
PARTS = int(os.environ.get("PARTS", 3))
NS = "splatStream:"
TRANSFORM = (
    "( (156.62323975946586, -14.504396813283966, 14.925925108068377, 0), "
    "(13.835221110785671, -12.091359437091958, -156.92796335828334, 0), "
    "(15.548228968745558, 156.86752850748252, -10.715926273058074, 0), "
    "(68.63612747192383, 139.93829154968262, 112.14171981811523, 1) )"
)
names = Sdf.ValueTypeNames
half = lambda v: v.astype(np.float16)


def split(positions, splats, most):
    """Halves `splats` along their longest side until each part has `most`; all but one part are full."""
    if len(splats) <= most:
        return [splats]
    inside = positions[splats]
    low, high = np.percentile(inside[:: max(1, len(inside) // 2000)], [2, 98], axis=0)
    axis = np.argmax(high - low)
    # Whole parts on the first side.
    middle = int(np.ceil(np.ceil(len(splats) / most) / 2)) * most
    order = np.argpartition(inside[:, axis], min(middle, len(splats) - 1))
    return split(positions, splats[order[:middle]], most) + split(positions, splats[order[middle:]], most)


def coarse_field(regions, positions, scales, quats, base, weight):
    """`COARSE` splats, each with the moments of a group of splats of one region."""
    def moments(q):
        g = weight[q]
        mean = (positions[q] * g[:, None]).sum(0) / g.sum()
        return ((positions[q] - mean) ** 2 * g[:, None]).sum(0), mean

    heap = []
    for region, q in enumerate(regions):
        spread, mean = moments(q)
        heapq.heappush(heap, (-spread.sum(), len(heap), q, region, spread, mean))
    serial = len(heap)
    while len(heap) < COARSE:
        _, _, q, region, spread, mean = heapq.heappop(heap)
        axis = np.argmax(spread)
        side = positions[q, axis] < mean[axis]
        for part in (q[side], q[~side]):
            spread, mean = moments(part)
            heapq.heappush(heap, (-spread.sum() if len(part) > 1 else 0.0, serial, part, region, spread, mean))
            serial += 1
    heap.sort(key=lambda group: group[3])
    label = np.empty(len(positions), int)
    for number, group in enumerate(heap):
        label[group[2]] = number
    x, y, z, w = quats.T
    axes = np.stack(
        [1 - 2 * (y * y + z * z), 2 * (x * y + z * w), 2 * (x * z - y * w),
         2 * (x * y - z * w), 1 - 2 * (x * x + z * z), 2 * (y * z + x * w),
         2 * (x * z + y * w), 2 * (y * z - x * w), 1 - 2 * (x * x + y * y)], 1,
    ).reshape(-1, 3, 3) * scales[:, :, None]
    total = np.bincount(label, weight, COARSE)
    average = lambda v: np.stack([np.bincount(label, weight * c, COARSE) for c in v.reshape(len(v), -1).T], 1) / total[:, None]
    center = average(positions)
    off = positions - center[label]
    covariance = average(np.einsum("nki,nkj->nij", axes, axes) + np.einsum("ni,nj->nij", off, off)).reshape(-1, 3, 3)
    size, turn = np.linalg.eigh(covariance)
    size = np.sqrt(np.maximum(size, 1e-12))
    turn *= np.where(np.linalg.det(turn) < 0, -1, 1)[:, None, None]
    m = turn
    q = np.empty((COARSE, 4))
    k = np.argmax(np.stack([m[:, 0, 0], m[:, 1, 1], m[:, 2, 2], np.trace(m, axis1=1, axis2=2)], 1), 1)
    for a in range(3):
        i = k == a
        b, c = (a + 1) % 3, (a + 2) % 3
        q[i, a] = 1 + m[i, a, a] - m[i, b, b] - m[i, c, c]
        q[i, b] = m[i, b, a] + m[i, a, b]
        q[i, c] = m[i, c, a] + m[i, a, c]
        q[i, 3] = m[i, c, b] - m[i, b, c]
    i = k == 3
    q[i] = np.stack([m[i, 2, 1] - m[i, 1, 2], m[i, 0, 2] - m[i, 2, 0], m[i, 1, 0] - m[i, 0, 1], 1 + np.trace(m[i], axis1=1, axis2=2)], 1)
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    opacity = np.minimum(total / (size[:, 1] * size[:, 2]), 1)
    return np.array([g[3] for g in heap]), center, size, q, opacity, average(base)


def layer(path, specifier, attributes):
    """A crate with the one prim `/splats`, which has `attributes`."""
    out = Sdf.Layer.CreateNew(path)
    out.defaultPrim = "splats"
    kind = "ParticleField3DGaussianSplat" if specifier == Sdf.SpecifierDef else ""
    prim = Sdf.PrimSpec(out, "splats", specifier, kind)
    for name, kind, value in attributes:
        custom = name.startswith(NS)
        uniform = custom or name == "radiance:sphericalHarmonicsDegree"
        Sdf.AttributeSpec(prim, name, kind, Sdf.VariabilityUniform if uniform else Sdf.VariabilityVarying, custom).default = value
    out.Save()


def find(path, body):
    """Where the numbers `body` begin in a crate."""
    with open(path, "rb") as crate:
        data = crate.read()
    at = data.find(body[:64])
    while at >= 0 and data[at : at + len(body)] != body:
        at = data.find(body[:64], at + 1)
    assert at >= 0, f"an array is not in one piece in {path}"
    return at


def main(source, out):
    os.makedirs(out, exist_ok=True)
    capture = Sdf.Layer.FindOrOpen(source)
    prim = capture.rootPrims[0]
    read = lambda name, width: np.array(prim.attributes[name].default, dtype=np.float32).reshape(-1, width)
    positions = read("positions", 3)
    count = len(positions)
    scales = np.abs(read("scales", 3))
    opacities = read("opacities", 1)[:, 0]
    # As the crate has them: x, y, z, w.
    quats = np.array([(*q.imaginary, q.real) for q in prim.attributes["orientations"].default], dtype=np.float32)
    quats /= np.linalg.norm(quats, axis=1, keepdims=True)
    harmonics = read("radiance:sphericalHarmonicsCoefficients", 48)
    longest = np.sort(scales, axis=1)
    weight = (opacities * longest[:, 2] * longest[:, 1]).astype(np.float64)

    place = positions.astype(np.float64)
    regions = split(place, np.arange(count), CHUNK * REGION_CHUNKS)
    chunks = []
    for number, region in enumerate(regions):
        region = region[np.argsort(-weight[region], kind="stable")]
        chunks += [(at // CHUNK, number, region[at : at + CHUNK]) for at in range(0, len(region), CHUNK)]
    # A chunk that is not full can only be the last.
    chunks.sort(key=lambda chunk: (len(chunk[2]) < CHUNK, chunk[0], chunk[1]))
    order = np.concatenate([chunk[2] for chunk in chunks])
    assert len(np.unique(order)) == count and all(len(c[2]) == CHUNK for c in chunks[:-1])

    p, q, s, o, h = positions[order], half(quats[order]), half(scales[order]), half(opacities[order]), half(harmonics[order])
    reach = 3 * scales.max(axis=1, keepdims=True)
    extent = Vt.Vec3fArray.FromNumpy(np.stack([(positions - reach).min(0), (positions + reach).max(0)]).astype(np.float32))
    quath = lambda v: Vt.QuathArray.FromNumpy(half(v))
    path = lambda name: os.path.join(out, f"{name}.usdc")
    base_path = path("base")
    layer(base_path, Sdf.SpecifierDef, [
        ("extent", names.Float3Array, extent),
        ("opacitiesh", names.HalfArray, Vt.HalfArray.FromNumpy(o)),
        ("scalesh", names.Half3Array, Vt.Vec3hArray.FromNumpy(s)),
        ("orientationsh", names.QuathArray, quath(q)),
        ("positions", names.Point3fArray, Vt.Vec3fArray.FromNumpy(p)),
        (NS + "firstHarmonich", names.Half3Array, Vt.Vec3hArray.FromNumpy(h[:, :3].copy())),
    ])
    sh = "radiance:sphericalHarmonicsCoefficientsh"
    # The chunk each part begins with.
    firsts = [len(chunks) * part // PARTS for part in range(PARTS)]
    parts = [h[a * CHUNK : b * CHUNK] for a, b in zip(firsts, firsts[1:] + [len(chunks)])]
    for number, (first, part) in enumerate(zip(firsts, parts)):
        numbers = part.reshape(-1, 3)
        value = Vt.Vec3hArray.FromNumpy(numbers)
        if number:
            # The builder keeps equal numbers once, which would leave no range
            # to compute. So it gets numbers that all differ, and the file then
            # gets the real ones in their place.
            i = np.arange(len(numbers))
            stand_ins = np.stack([i % 31743 + 1, i // 31743 + 1, np.ones_like(i)], 1).astype(np.uint16).view(np.float16)
            edit = Vt.Vec3hArrayEditBuilder()
            edit.MinSize(count * 16)
            for at, coefficient in enumerate(Vt.Vec3hArray.FromNumpy(stand_ins), first * CHUNK * 16):
                edit.Write(coefficient, at)
            value = edit.FinalizeAndReset()
        degree = [("radiance:sphericalHarmonicsDegree", names.Int, 3)] if number == 0 else []
        name = path(f"harmonics_{number}")
        layer(name, Sdf.SpecifierOver, [*degree, (sh, names.Half3Array, value)])
        if number:
            at = find(name, stand_ins.tobytes())
            with open(name, "r+b") as crate:
                crate.seek(at)
                crate.write(numbers.tobytes())
    region, center, size, turn, opacity, color = coarse_field([np.concatenate([c[2] for c in chunks if c[1] == r]) for r in range(len(regions))],
                                                              place, scales.astype(np.float64), quats.astype(np.float64), harmonics[:, :3].astype(np.float64), weight)
    layer(os.path.join(out, "coarse.usdc"), Sdf.SpecifierOver, [
        (NS + "coarse:positionsh", names.Half3Array, Vt.Vec3hArray.FromNumpy(half(center))),
        (NS + "coarse:orientationsh", names.QuathArray, quath(turn)),
        (NS + "coarse:scalesh", names.Half3Array, Vt.Vec3hArray.FromNumpy(half(size))),
        (NS + "coarse:opacitiesh", names.HalfArray, Vt.HalfArray.FromNumpy(half(opacity))),
        (NS + "coarse:firstHarmonich", names.Half3Array, Vt.Vec3hArray.FromNumpy(half(color))),
        (NS + "coarse:regionCounts", names.IntArray, Vt.IntArray.FromNumpy(np.bincount(region, minlength=len(regions)).astype(np.int32))),
    ])

    # The index. A row for each array, or part of one, in a file: the file, the
    # chunk it begins with, where its numbers begin, and the bytes of a splat.
    first = NS + "firstHarmonich"
    rows = [(n, 0, 0, b) for n, b in (("positions", p), ("orientationsh", q), ("scalesh", s), ("opacitiesh", o), (first, h[:, :3]))]
    rows += [(sh, 1 + number, a, part) for number, (a, part) in enumerate(zip(firsts, parts))]
    files = ["base"] + [f"harmonics_{number}" for number in range(PARTS)]
    rows = [(name, file, chunk, body.tobytes(), len(body)) for name, file, chunk, body in rows]
    offsets = [find(path(files[file]), body) for _, file, _, body, _ in rows]
    strides = [len(body) // splats for *_, body, splats in rows]
    # A check of each chunk's slice of each array, the arrays one after another.
    checks = [zlib.crc32(body[at : at + stride * CHUNK]) for (*_, body, _), stride in zip(rows, strides) for at in range(0, len(body), stride * CHUNK)]
    box = []
    for _, _, splats in chunks:
        box.append(np.percentile(place[splats], [3, 97], axis=0))
    box = np.array(box, dtype=np.float32)
    digests = [hashlib.sha256(open(path(f), "rb").read()).hexdigest() for f in files]
    layer(path("index"), Sdf.SpecifierOver, [
        (NS + "version", names.Int, 1),
        (NS + "chunkSize", names.Int, CHUNK),
        (NS + "count", names.Int, count),
        (NS + "files", names.AssetArray, Sdf.AssetPathArray([Sdf.AssetPath(f"./{f}.usdc") for f in files])),
        (NS + "fileSizes", names.Int64Array, Vt.Int64Array([os.path.getsize(path(f)) for f in files])),
        (NS + "fileDigests", names.StringArray, Vt.StringArray(digests)),
        (NS + "coarse", names.Asset, Sdf.AssetPath("./coarse.usdc")),
        (NS + "arrays", names.TokenArray, Vt.TokenArray([row[0] for row in rows])),
        (NS + "arrayFiles", names.IntArray, Vt.IntArray([row[1] for row in rows])),
        (NS + "arrayFirstChunks", names.IntArray, Vt.IntArray([row[2] for row in rows])),
        (NS + "arrayOffsets", names.Int64Array, Vt.Int64Array(offsets)),
        (NS + "arrayStrides", names.IntArray, Vt.IntArray(strides)),
        (NS + "chunkRegions", names.IntArray, Vt.IntArray([c[1] for c in chunks])),
        (NS + "chunkWeights", names.FloatArray, Vt.FloatArray([float(weight[c[2]].sum()) for c in chunks])),
        (NS + "chunkMin", names.Float3Array, Vt.Vec3fArray.FromNumpy(box[:, 0].copy())),
        (NS + "chunkMax", names.Float3Array, Vt.Vec3fArray.FromNumpy(box[:, 1].copy())),
        (NS + "chunkChecks", names.UIntArray, Vt.UIntArray.FromNumpy(np.array(checks, dtype=np.uint32))),
    ])
    harmonics = ", ".join(f"@./{f}.usdc@".replace("./", f"./{os.path.basename(os.path.normpath(out))}/") for f in reversed(files[1:]))
    folder = os.path.basename(os.path.normpath(out))
    low, high = (", ".join(f"{v:.6g}" for v in extent[i]) for i in (0, 1))
    with open(os.path.join(out, "..", "alab_splat_stream.usda"), "w") as root:
        root.write(f"""#usda 1.0
(
    doc = "ALab's SDR splat capture, ordered to be read by byte ranges. See {folder}/README.md."
    metersPerUnit = 0.01
    upAxis = "Y"
    defaultPrim = "root"
)

def Xform "root"
{{
    def Xform "alab_splat_hrc"
    {{
        matrix4d xformOp:transform:transform1 = {TRANSFORM}
        uniform token[] xformOpOrder = ["xformOp:transform:transform1"]

        def ParticleField3DGaussianSplat "alab_splat" (
            prepend references = @./{folder}/index.usdc@
            prepend payload = [@./{folder}/base.usdc@, {harmonics}, @./{folder}/coarse.usdc@]
        )
        {{
            float3[] extent = [({low}), ({high})]
        }}
    }}
}}
""")
    if os.environ.get("KEEP_ORDER"):
        np.save(os.environ["KEEP_ORDER"], order)


if __name__ == "__main__":
    main(*sys.argv[1:3])
