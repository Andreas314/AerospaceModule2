
#!/usr/bin/env python3
"""
stl_info.py <stl>

Prints: L Aref

L    = X-extent of the whole STL (reference length, flow along +x)
Aref = frontal area of region 'Mesh_6'
       = sum(|n_x| * A) over its triangles.

Input: ASCII STL with named solids (e.g. solid Mesh_6).
Binary STL files are not supported.
"""

import re
import sys
from pathlib import Path


def tris_ascii(text):
    """Extract triangles from an ASCII STL, grouped by solid name."""
    parts = re.split(r"(?m)^\s*solid\s+(\S+)\s*$", text)

    regions = {}

    for i in range(1, len(parts), 2):
        name = parts[i]
        vertices = [
            tuple(map(float, m))
            for m in re.findall(
                r"vertex\s+(\S+)\s+(\S+)\s+(\S+)",
                parts[i + 1]
            )
        ]

        regions[name] = [
            vertices[j:j + 3]
            for j in range(0, len(vertices) - 2, 3)
        ]

    return regions


def main():
    if len(sys.argv) != 2:
        sys.exit(f"Usage: {sys.argv[0]} <ascii_stl_file>")

    path = Path(sys.argv[1])

    if not path.is_file():
        sys.exit(f"Error: STL file not found: {path}")

    data = path.read_text(encoding="utf-8", errors="ignore")

    if not re.search(r"(?m)^\s*solid(?:\s|$)", data):
        sys.exit("Error: Input does not appear to be an ASCII STL file.")

    regions = tris_ascii(data)

    region = "Mesh_6"

    if region not in regions:
        sys.exit(
            f"Error: Region '{region}' not found in STL. "
            f"Available regions: {', '.join(regions.keys())}"
        )

    all_triangles = [
        triangle
        for triangles in regions.values()
        for triangle in triangles
    ]

    if not all_triangles:
        sys.exit("Error: STL contains no triangles.")

    # Reference length: X-extent of the entire STL
    xs = [p[0] for tri in all_triangles for p in tri]
    L = max(xs) - min(xs)

    # Reference area: frontal area of Mesh_6
    s = 0.0

    for a, b, c in regions[region]:
        uy, uz = b[1] - a[1], b[2] - a[2]
        wy, wz = c[1] - a[1], c[2] - a[2]

        # |n_x| * A
        s += abs(uy * wz - uz * wy) / 2

    Aref = s / 2

    print(f"{L:.6g} {Aref:.6g}")


if __name__ == "__main__":
    main()
