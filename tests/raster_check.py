"""Raster simulation of a planned layout, used by the tests.

Rasterises what would actually be cut (every point that is in the material,
outside the wall bands and outside every rib / boss) and what stays solid, so
tests can check physical properties such as "no piece of the plate ends up
floating, disconnected from the outer wall". Needs numpy + scipy +
matplotlib; tests that use it are skipped if they are missing.
"""
import numpy as np
from matplotlib.path import Path
from scipy import ndimage


def _seg_dist(X, Y, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    l2 = dx * dx + dy * dy
    if l2 < 1e-18:
        return np.hypot(X - a[0], Y - a[1])
    t = np.clip(((X - a[0]) * dx + (Y - a[1]) * dy) / l2, 0.0, 1.0)
    return np.hypot(X - (a[0] + t * dx), Y - (a[1] + t * dy))


def _strip_dist(X, Y, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    L = np.hypot(dx, dy)
    t = ((X - a[0]) * dx + (Y - a[1]) * dy) / (L * L)
    d = np.abs((X - a[0]) * dy - (Y - a[1]) * dx) / L
    return np.where((t >= 0) & (t <= 1), d, np.inf)


class Raster(object):
    def __init__(self, planner, layers, px):
        x0, y0, x1, y1 = planner.bbox
        self.px = px
        self.is_hole = planner.is_hole
        xs = np.arange(x0 + px / 2, x1, px)
        ys = np.arange(y0 + px / 2, y1, px)
        self.X, self.Y = np.meshgrid(xs, ys)
        X, Y = self.X, self.Y
        pts = np.column_stack([X.ravel(), Y.ravel()])

        material = np.ones(X.shape, bool)
        for layer in layers:
            inside = np.zeros(X.shape, bool)
            for loop in layer:
                inside ^= Path(np.array(loop)).contains_points(pts).reshape(X.shape)
            material &= inside
        self.material = material

        def window(a, b, r):
            lo_x, hi_x = min(a[0], b[0]) - r, max(a[0], b[0]) + r
            lo_y, hi_y = min(a[1], b[1]) - r, max(a[1], b[1]) + r
            i0 = max(0, int((lo_y - y0) / px) - 1)
            i1 = min(X.shape[0], int((hi_y - y0) / px) + 2)
            j0 = max(0, int((lo_x - x0) / px) - 1)
            j1 = min(X.shape[1], int((hi_x - x0) / px) + 2)
            return slice(i0, i1), slice(j0, j1)

        wall = np.zeros(X.shape, bool)
        self.loop_band = []
        for loop in planner.loops:
            band = np.zeros(X.shape, bool)
            n = len(loop)
            for k in range(n):
                a, b = loop[k], loop[(k + 1) % n]
                w = window(a, b, planner.wall)
                band[w] |= _seg_dist(X[w], Y[w], a, b) < planner.wall
            self.loop_band.append(band)
            wall |= band
        self.wall = wall

        rib = np.zeros(X.shape, bool)
        h = planner.rib / 2.0
        for a, b in planner.ribs:
            w = window(a, b, h)
            rib[w] |= _strip_dist(X[w], Y[w], a, b) < h
        for c in planner.bosses:
            w = window(c, c, planner.boss_r)
            rib[w] |= np.hypot(X[w] - c[0], Y[w] - c[1]) < planner.boss_r
        self.rib = rib

        self.pocket = material & ~wall & ~rib
        self.solid = material & ~self.pocket

    def floating_pieces(self, min_pixels=4):
        """Solid pieces not connected to the outer outline's wall band.
        Returns a list of (centre_x, centre_y, pixel_count)."""
        labels, n = ndimage.label(self.solid)
        # The anchor is the wall band of every outline (non-hole) loop.
        anchor_mask = np.zeros(self.solid.shape, bool)
        for band, hole in zip(self.loop_band, self.is_hole):
            if not hole:
                anchor_mask |= band
        anchored = set(np.unique(labels[anchor_mask & self.solid]).tolist())
        out = []
        for lab in range(1, n + 1):
            if lab in anchored:
                continue
            m = labels == lab
            cnt = int(m.sum())
            if cnt >= min_pixels:
                out.append((float(self.X[m].mean()), float(self.Y[m].mean()), cnt))
        return out


def simulate(planner, layers, px=None):
    return Raster(planner, layers, px or min(planner.rib, planner.wall) / 4.0)
