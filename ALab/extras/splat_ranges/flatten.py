"""Writes ALab's splats as one plain field, from the fork's plain-git files.

    python flatten.py <alab_splat_stream.usda> <out.usdc>

The fork's harmonics are split over three files by array edits, which only
OpenUSD 25.11 or later composes. This reads the composed prim and writes its
arrays, as they are, to one prim `/splats` that any reader takes.
"""
import sys

from pxr import Sdf, Usd

source, out = sys.argv[1:3]
stage = Usd.Stage.Open(source, Usd.Stage.LoadAll)
prim = next(p for p in stage.Traverse() if p.GetTypeName() == "ParticleField3DGaussianSplat")
layer = Sdf.Layer.CreateNew(out)
layer.defaultPrim = "splats"
spec = Sdf.PrimSpec(layer, "splats", Sdf.SpecifierDef, "ParticleField3DGaussianSplat")
names = [
    "positions", "orientationsh", "scalesh", "opacitiesh",
    "radiance:sphericalHarmonicsCoefficientsh", "radiance:sphericalHarmonicsDegree", "extent",
]
for name in names:
    attribute = prim.GetAttribute(name)
    value = attribute.Get()
    uniform = name == "radiance:sphericalHarmonicsDegree"
    variability = Sdf.VariabilityUniform if uniform else Sdf.VariabilityVarying
    Sdf.AttributeSpec(spec, name, attribute.GetTypeName(), variability).default = value
    print(name, len(value) if hasattr(value, "__len__") else value)
layer.Save()
