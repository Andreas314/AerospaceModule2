
#!/usr/bin/env python3
"""
make_background_box.py

Reads the combined bounding box of multiple ASCII STL files, builds a
background box around them for blockMesh, and computes a locationInMesh
point inside the box but outside the combined bounding box.

Flow is assumed along +x (inlet at x-min, outlet at x-max).

Example:
    python make_background_box.py \
        --stl body.stl wheels.stl underbody.stl \
        --upstream 3 --downstream 8 --lateral 3 --top 3 --bottom 0.5 \
        --cell-size 0.05

Example (absolute sizes in metres):
    python make_background_box.py \
        --stl body.stl wheels.stl \
        --absolute \
        --upstream 1 --downstream 4 --lateral 1.5 --top 1.5 --bottom 0.3 \
        --cell-size 0.05
"""

import argparse
import math
import re
from pathlib import Path


# ----------------------------------------------------------------- STL --
def stl_bounds(path):
    """Return (xmin, ymin, zmin, xmax, ymax, zmax) of an ASCII STL."""

    text = Path(path).read_text(encoding="utf-8", errors="ignore")

    # Check that the file looks like an ASCII STL
    if not re.search(r"(?m)^\s*solid(?:\s|$)", text):
        raise ValueError(f"{path}: not a valid ASCII STL file")

    lo = [math.inf] * 3
    hi = [-math.inf] * 3

    for m in re.finditer(
        r"vertex\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)",
        text
    ):
        for i, v in enumerate(map(float, m.groups())):
            lo[i] = min(lo[i], v)
            hi[i] = max(hi[i], v)

    if math.inf in lo:
        raise ValueError(f"No vertices found in {path}")

    return (*lo, *hi)


def combined_bounds(files, scale=1.0):
    """Calculate the combined bounding box of multiple STL files."""

    boxes = []

    for path in files:
        bb = tuple(v * scale for v in stl_bounds(path))
        boxes.append(bb)

        print(
            f"STL: {path}  "
            f"({bb[:3]} -> {bb[3:]})"
        )

    combined = (
        min(bb[0] for bb in boxes),
        min(bb[1] for bb in boxes),
        min(bb[2] for bb in boxes),
        max(bb[3] for bb in boxes),
        max(bb[4] for bb in boxes),
        max(bb[5] for bb in boxes),
    )

    return combined


# --------------------------------------------------------- domain setup --
def build_domain(bb, up, down, lat, top, bot, half=False):
    xmin, ymin, zmin, xmax, ymax, zmax = bb

    return (
        xmin - up,
        (0.0 if half else ymin - lat),
        zmin - bot,
        xmax + down,
        ymax + lat,
        zmax + top,
    )


def inside_point(bb, dom):
    """
    Pick the middle of the largest gap between the combined bounding box
    and domain wall.

    The point is inside the domain and outside the combined bounding box.
    """

    xmin, ymin, zmin, xmax, ymax, zmax = bb
    dxmin, dymin, dzmin, dxmax, dymax, dzmax = dom

    cx = (xmin + xmax) / 2
    cy = (ymin + ymax) / 2
    cz = (zmin + zmax) / 2

    candidates = [
        (xmin - dxmin, ((xmin + dxmin) / 2, cy, cz)),
        (dxmax - xmax, ((xmax + dxmax) / 2, cy, cz)),
        (ymin - dymin, (cx, (ymin + dymin) / 2, cz)),
        (dymax - ymax, (cx, (ymax + dymax) / 2, cz)),
        (zmin - dzmin, (cx, cy, (zmin + dzmin) / 2)),
        (dzmax - zmax, (cx, cy, (zmax + dzmax) / 2)),
    ]

    gap, pt = max(candidates, key=lambda c: c[0])

    if gap <= 0:
        raise ValueError(
            "Domain does not extend beyond the geometry in any direction."
        )

    jitter = 1.2345e-3 * gap

    return (
        pt[0] + jitter,
        pt[1] + 0.7 * jitter,
        pt[2] + 0.3 * jitter,
    )


# --------------------------------------------------------------- output --
def cells(length, h):
    return max(1, round(length / h))


def write_blockmesh(path, dom, h, half=False):

    x0, y0, z0, x1, y1, z1 = dom

    nx = cells(x1 - x0, h)
    ny = cells(y1 - y0, h)
    nz = cells(z1 - z0, h)

    if half:
        sides = (
            "midplane { type symmetryPlane; faces ((0 1 5 4)); }\n"
            "    sides { type patch; faces ((3 7 6 2)); }"
        )
    else:
        sides = (
            "sides { type patch; faces ((0 1 5 4) (3 7 6 2)); }"
        )

    txt = f"""FoamFile
{{
    version 2.0;
    format  ascii;
    class   dictionary;
    object  blockMeshDict;
}}

convertToMeters 1;

vertices
(
    ({x0:.6g} {y0:.6g} {z0:.6g})  // 0
    ({x1:.6g} {y0:.6g} {z0:.6g})  // 1
    ({x1:.6g} {y1:.6g} {z0:.6g})  // 2
    ({x0:.6g} {y1:.6g} {z0:.6g})  // 3
    ({x0:.6g} {y0:.6g} {z1:.6g})  // 4
    ({x1:.6g} {y0:.6g} {z1:.6g})  // 5
    ({x1:.6g} {y1:.6g} {z1:.6g})  // 6
    ({x0:.6g} {y1:.6g} {z1:.6g})  // 7
);

blocks
(
    hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (1 1 1)
);

edges ();

boundary
(
    inlet  {{ type patch; faces ((0 4 7 3)); }}
    outlet {{ type patch; faces ((1 2 6 5)); }}
    bottom {{ type wall;  faces ((0 3 2 1)); }}
    top    {{ type patch; faces ((4 5 6 7)); }}
    {sides}
);

mergePatchPairs ();
"""

    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(txt)

    return nx, ny, nz


def patch_snappy(path, pt):
    """Replace locationInMesh in an existing snappyHexMeshDict."""

    p = Path(path)

    if not p.exists():
        return False

    s = p.read_text()
    n = 0

    for key in ("insidePoint", "locationInMesh"):
        new = (
            f"{key} ({pt[0]:.6g} "
            f"{pt[1]:.6g} {pt[2]:.6g});"
        )

        s, k = re.subn(key + r"\s*\([^)]*\)\s*;", new, s)
        n += k

    if n:
        p.write_text(s)

    return bool(n)


# ----------------------------------------------------------------- main --
def main():

    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter
    )

    ap.add_argument(
        "--stl",
        nargs="+",
        required=True,
        help="One or more ASCII STL files"
    )

    ap.add_argument("--upstream", type=float, required=True)
    ap.add_argument("--downstream", type=float, required=True)
    ap.add_argument("--lateral", type=float, required=True)
    ap.add_argument("--top", type=float, required=True)
    ap.add_argument("--bottom", type=float, required=True)

    ap.add_argument(
        "--half",
        action="store_true",
        help="Half model: domain starts at the y=0 symmetry plane"
    )

    ap.add_argument(
        "--absolute",
        action="store_true",
        help="Gaps are in metres (default: multiples of combined X-extent)"
    )

    ap.add_argument(
        "--cell-size",
        type=float,
        required=True,
        help="Target background cell size (m)"
    )

    ap.add_argument(
        "--scale",
        type=float,
        default=1.0,
        help="STL unit scale to metres (e.g. 0.001 for mm)"
    )

    ap.add_argument(
        "--case",
        default=".",
        help="OpenFOAM case directory"
    )

    args = ap.parse_args()

    if args.cell_size <= 0 or args.scale <= 0:
        ap.error("--cell-size and --scale must be positive")

    if any(g < 0 for g in (
        args.upstream, args.downstream, args.lateral,
        args.top, args.bottom
    )):
        ap.error("All domain gaps must be non-negative")

    # Combined bounding box of all STL files
    bb = combined_bounds(args.stl, args.scale)

    # Reference length from combined X-extent
    L = bb[3] - bb[0]

    if L <= 0:
        ap.error("Combined STL X-extent must be positive")

    # Convert dimensionless gaps to metres if necessary
    f = 1.0 if args.absolute else L

    gaps = [
        g * f for g in (
            args.upstream,
            args.downstream,
            args.lateral,
            args.top,
            args.bottom,
        )
    ]

    # Background domain
    dom = build_domain(bb, *gaps, half=args.half)

    # Fluid point outside the combined bounding box
    pt = inside_point(bb, dom)

    # Write blockMeshDict
    case = Path(args.case)

    nx, ny, nz = write_blockmesh(
        case / "system" / "blockMeshDict",
        dom,
        args.cell_size,
        args.half
    )

    # Update snappyHexMeshDict
    patched = patch_snappy(
        case / "system" / "snappyHexMeshDict",
        pt
    )

    print("\nCombined geometry:")
    print(f"  Number of STL files: {len(args.stl)}")
    print(f"  Combined bbox: {bb[:3]} -> {bb[3:]}")
    print(f"  Reference length L: {L:.6g} m")

    print(f"\nDomain:")
    print(f"  {dom[:3]} -> {dom[3:]}")

    print(f"\nBackground mesh:")
    print(f"  Cells: {nx} x {ny} x {nz} = {nx*ny*nz:,}")

    print(
        f"\nlocationInMesh "
        f"({pt[0]:.6g} {pt[1]:.6g} {pt[2]:.6g});"
    )

    print(
        "\nsnappyHexMeshDict updated."
        if patched else
        "Copy the locationInMesh line above into snappyHexMeshDict."
    )


if __name__ == "__main__":
    main()
