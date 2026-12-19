"""Minimal STL reader: triangles, bounding box, frontal area."""
import re
from pathlib import Path

import numpy as np

_VERTEX = re.compile(rb"vertex\s+(\S+)\s+(\S+)\s+(\S+)")


def triangles(path):
    """(n, 3, 3) array of triangle vertices, ASCII or binary STL."""
    data = Path(path).read_bytes()
    if len(data) >= 84:
        n = int.from_bytes(data[80:84], "little")
        if len(data) == 84 + 50 * n:
            rec = np.frombuffer(data, offset=84, count=n,
                                dtype=np.dtype([("normal", "<3f4"), ("v", "<9f4"), ("attr", "<u2")]))
            return rec["v"].reshape(n, 3, 3).astype(float)
    v = np.array(_VERTEX.findall(data), dtype=float)
    if v.size == 0:
        raise ValueError(f"{path}: no vertices found")
    return v.reshape(-1, 3, 3)


def bounds(tris):
    pts = tris.reshape(-1, 3)
    return pts.min(axis=0), pts.max(axis=0)


def frontal_area(tris):
    """Area projected on the y-z plane (flow along x); valid for a closed surface."""
    a, b, c = tris[:, 0], tris[:, 1], tris[:, 2]
    nx = np.cross(b - a, c - a)[:, 0]
    return 0.25 * np.abs(nx).sum()


def open_edges(tris):
    """Number of edges used by only one triangle (0 for a closed surface)."""
    v = np.round(tris, 6).reshape(-1, 3)
    _, ids = np.unique(v, axis=0, return_inverse=True)
    ids = ids.reshape(-1, 3)
    edges = np.sort(np.concatenate([ids[:, [0, 1]], ids[:, [1, 2]], ids[:, [2, 0]]]), axis=1)
    _, counts = np.unique(edges, axis=0, return_counts=True)
    return int((counts == 1).sum())
