"""Turns the quadrature of check_4d.py for IIc into the point cloud shown on the site (assets/cloud-data.js).

Each quadrature node in (K, u, v), with the angle already summed, is one Gaussian:
  centre  the node, with K mapped to X = K/(1+K);
  width   the node's one-dimensional weight in each direction (the size of its cell), times 0.6;
  weight  its contribution to the subtracted integral E, sign included.
Only the largest contributions are drawn. The running total stored next to them uses every node.

Usage:  python3 cloud.py
"""
import base64, json
import numpy as np
from check_4d import tanh_sinh, corner_slices, finite_IIc

GRID = (51, 41, 51, 41)                                   # K, angle, u, v
SHOWN = 0.985                                             # share of the sum of |contribution| that is drawn

if __name__ == "__main__":
    nK, _, nu, nv = GRID
    X, W, t = map(np.array, zip(*corner_slices(*GRID)))
    C = t * W[:, None, None]
    u, _, wu = tanh_sinh(nu); v, _, wv = tanh_sinh(nv)
    a = np.abs(C).ravel(); order = np.argsort(a)[::-1]
    keep = order[:np.searchsorted(np.cumsum(a[order]) / a.sum(), SHOWN) + 1]
    i, j, k = np.unravel_index(np.sort(keep), C.shape)
    index = np.stack([i, j, k], 1).astype(np.uint8); weight = C[i, j, k].astype("<f4")
    E = np.cumsum(C.sum((1, 2)))
    pack = lambda z: base64.b64encode(z.tobytes()).decode()
    r = lambda z: [float(f"{q:.6g}") for q in z]
    data = {"grid": GRID, "nodes": int(C.size), "shown": len(keep), "share": SHOWN,
            "positive": round(float(C[C > 0].sum()), 6), "negative": round(float(C[C < 0].sum()), 6),
            "axes": [r(X), r(u), r(v)], "widths": [r(W), r(wu), r(wv)],
            "running": [round(float(e), 7) for e in E], "index": pack(index), "weight": pack(weight)}
    with open("../assets/cloud-data.js", "w") as f:
        f.write("// written by code/cloud.py\nwindow.CLOUD = " + json.dumps(data) + ";\n")
    print(f"nodes {C.size}, drawn {len(keep)}, E = {E[-1]:.7f}, IIc = {finite_IIc(E[-1]):.7f}, "
          f"positive {data['positive']}, negative {data['negative']}")
