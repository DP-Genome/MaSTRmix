"""Colours for the report figures, with the check that put them there.

Two scales, both blue/orange based. Blue against orange is the safest diverging pair under the
common colour vision deficiencies, which is why the well known perceptual ramps run blue to yellow
rather than red to green.

    CATEGORICAL  three hues that never encode order - contributors, phi sources, methods.
    DIVERGING    four ordered steps, blue for truth retained and orange for truth lost, dark at
                 both ends and light either side of the middle.

`validate()` reimplements the checks: OKLab dE x100 between every pair, under protanopia and
deuteranopia simulated with Machado-Oliveira-Fernandes (2009) at severity 1.0, plus the same
distance under unsimulated vision. Run `python palette.py` to print the report.

Measured on white, all pairs:
    CATEGORICAL  worst CVD dE 9.2, worst normal dE 24.0   (target 8, floor 15)
    DIVERGING    worst CVD dE 19.7, worst normal dE 22.6
The diverging ramp spans lightness on purpose, so the band and chroma tests that apply to a
categorical set do not apply to it; separation and monotone lightness per arm are what matter.
"""

import math

# identity, never order
CATEGORICAL = {
    "blue": "#2a78d6",
    "orange": "#eb6834",
    "aqua": "#1baf7a",
}

# ordered, best to worst
DIVERGING = ["#184f95", "#86b6ef", "#f5a15e", "#c2410c"]

# magnitude, 0 to 6, zero sits on the surface so a clean cell reads as blank
SEQUENTIAL = ["#ffffff", "#dce9fa", "#b7d3f6", "#86b6ef", "#5598e7", "#2a78d6", "#184f95"]

SURFACE = "#ffffff"
INK = "#1a1a1a"
INK_MUTED = "#767676"
AXIS = "#cccccc"
GRID = "#ebebeb"

MACHADO = {
    "protan": [[0.152286, 1.052583, -0.204868],
               [0.114503, 0.786281, 0.099216],
               [-0.003882, -0.048116, 1.051998]],
    "deutan": [[0.367322, 0.860646, -0.227968],
               [0.280085, 0.672501, 0.047413],
               [-0.011820, 0.042940, 0.968881]],
}


def _lin(hex_colour):
    h = hex_colour.lstrip("#")
    out = []
    for i in (0, 2, 4):
        c = int(h[i : i + 2], 16) / 255
        out.append(c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4)
    return out


def _oklab(rgb):
    r, g, b = rgb
    l = (0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b) ** (1 / 3)
    m = (0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b) ** (1 / 3)
    s = (0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b) ** (1 / 3)
    return [
        0.2104542553 * l + 0.7936177850 * m - 0.0040720468 * s,
        1.9779984951 * l - 2.4285922050 * m + 0.4505937099 * s,
        0.0259040371 * l + 0.7827717662 * m - 0.8086757660 * s,
    ]


def _simulate(rgb, kind):
    M = MACHADO[kind]
    return [min(1, max(0, sum(M[i][j] * rgb[j] for j in range(3)))) for i in range(3)]


def delta_e(a, b, kind=None):
    """OKLab distance x100, optionally through a colour vision deficiency simulation."""
    ra, rb = _lin(a), _lin(b)
    if kind:
        ra, rb = _simulate(ra, kind), _simulate(rb, kind)
    return 100 * math.dist(_oklab(ra), _oklab(rb))


def lightness(hex_colour):
    return _oklab(_lin(hex_colour))[0]


def validate(colours, label):
    """Worst pairwise separation over the whole set, normal and simulated."""
    pairs = [(i, j) for i in range(len(colours)) for j in range(i + 1, len(colours))]
    worst_cvd = min(
        min(delta_e(colours[i], colours[j], "protan"), delta_e(colours[i], colours[j], "deutan"))
        for i, j in pairs
    )
    worst_norm = min(delta_e(colours[i], colours[j]) for i, j in pairs)
    print(f"{label:14} worst CVD dE {worst_cvd:5.1f}   worst normal dE {worst_norm:5.1f}")
    for i, j in pairs:
        p = delta_e(colours[i], colours[j], "protan")
        d = delta_e(colours[i], colours[j], "deutan")
        n = delta_e(colours[i], colours[j])
        print(f"    {colours[i]} vs {colours[j]}   protan {p:5.1f}  deutan {d:5.1f}  normal {n:5.1f}")
    return worst_cvd, worst_norm


if __name__ == "__main__":
    validate(list(CATEGORICAL.values()), "categorical")
    print()
    validate(DIVERGING, "diverging")
    print()
    print("diverging lightness, dark-light-light-dark expected:")
    for c in DIVERGING:
        print(f"    {c}  L = {lightness(c):.3f}")
