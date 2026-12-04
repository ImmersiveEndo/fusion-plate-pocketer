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


# pixels touching at a corner count as connected (thin diagonal ribs)
EIGHT = np.ones((3, 3), bool)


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
        for li, loop in enumerate(planner.loops):
            band = np.zeros(X.shape, bool)
            n = len(loop)
            lw = getattr(planner, 'loop_wall', None)[li] if hasattr(planner, 'loop_wall') else planner.wall
            for k in range(n):
                a, b = loop[k], loop[(k + 1) % n]
                w = window(a, b, lw)
                band[w] |= _seg_dist(X[w], Y[w], a, b) < lw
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
        for patch in getattr(planner, 'patches', []):  # solid bridges across weak joints
            rib |= Path(np.array(patch['poly'])).contains_points(pts).reshape(X.shape)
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


    def hole_attachments(self, centre, radius, probe_gap, min_arc):
        """Count where solid material attaches to a hole's wall ring.

        Samples a circle ``probe_gap`` outside the ring (ring outer radius =
        ``radius``) and returns (strong, weak): the number of solid arcs at
        least ``min_arc`` long, and the number of shorter (tangent-like) ones.
        """
        R = radius + probe_gap
        n = max(90, int(2 * np.pi * R / (self.px * 0.5)))
        ang = np.linspace(0, 2 * np.pi, n, endpoint=False)
        xs = centre[0] + R * np.cos(ang)
        ys = centre[1] + R * np.sin(ang)
        j = np.clip(((xs - self.X[0, 0]) / self.px).round().astype(int), 0, self.X.shape[1] - 1)
        i = np.clip(((ys - self.Y[0, 0]) / self.px).round().astype(int), 0, self.X.shape[0] - 1)
        inside = (xs >= self.X[0, 0]) & (xs <= self.X[0, -1]) & (ys >= self.Y[0, 0]) & (ys <= self.Y[-1, 0])
        solid = np.where(inside, self.solid[i, j], False)
        if solid.all():
            return 1, 0
        # rotate so we start on a non-solid sample, then measure solid runs
        start = int(np.argmin(solid))
        solid = np.roll(solid, -start)
        strong = weak = 0
        run = 0
        for s in list(solid) + [False]:
            if s:
                run += 1
            elif run:
                arc = run * 2 * np.pi * R / n
                if arc >= min_arc:
                    strong += 1
                else:
                    weak += 1
                run = 0
        return strong, weak

    def eroded_solid(self, rho):
        """Solid shrunk by rho: any neck thinner than 2*rho (tangent circles,
        hairline bridges) breaks, while ribs and rings wider than that survive."""
        k = max(1, int(round(rho / self.px)))
        yy, xx = np.mgrid[-k:k + 1, -k:k + 1]
        disk = xx * xx + yy * yy <= k * k
        return ndimage.binary_erosion(self.solid, structure=disk)

    def strong_attachments(self, centre, ring_outer, rho, eroded=None):
        """Number of separate places where material at least ~2*rho wide
        attaches to a circular hole's wall ring (outer radius ring_outer)."""
        S = self.eroded_solid(rho) if eroded is None else eroded
        d = np.hypot(self.X - centre[0], self.Y - centre[1])
        shell = (d > ring_outer + 0.5 * self.px) & (d <= ring_outer + max(rho * 0.5, 1.5 * self.px))
        labels, n = ndimage.label(S & shell, structure=np.ones((3, 3)))
        return n

    def weakly_attached_pieces(self, rho, min_pixels=4):
        """Like floating_pieces, but on the eroded solid: pieces that are only
        held on by necks thinner than 2*rho."""
        S = self.eroded_solid(rho)
        labels, n = ndimage.label(S, structure=EIGHT)
        anchor = np.zeros(S.shape, bool)
        for band, hole in zip(self.loop_band, self.is_hole):
            if not hole:
                anchor |= band
        anchored = set(np.unique(labels[anchor & S]).tolist())
        out = []
        for lab in range(1, n + 1):
            if lab in anchored:
                continue
            m = labels == lab
            if int(m.sum()) >= min_pixels:
                out.append((float(self.X[m].mean()), float(self.Y[m].mean())))
        return out

    def single_connection_holes(self, holes, rho, cut_len, wedge_deg=60, step_deg=15):
        """Holes that are NOT held by at least two strong connections.

        For each hole (centre, ring_outer_radius) a 60-degree wedge of material
        just outside the ring is cut away, at every rotation. If any single cut
        disconnects the ring from the outer wall (in the solid eroded by rho,
        so only connections thicker than ~2*rho count), the hole depends on
        one connection and is reported.
        """
        S = self.eroded_solid(rho)
        anchor = np.zeros(S.shape, bool)
        for band, hole in zip(self.loop_band, self.is_hole):
            if not hole:
                anchor |= band
        fails = []
        for centre, R in holes:
            d = np.hypot(self.X - centre[0], self.Y - centre[1])
            ang = np.degrees(np.arctan2(self.Y - centre[1], self.X - centre[0]))
            ring = S & (d <= R)
            shell = (d > R) & (d <= R + cut_len)
            # only work in a window around the hole plus whatever it connects to
            for th in range(0, 360, step_deg):
                diff = np.abs((ang - th + 180.0) % 360.0 - 180.0)
                S2 = S & ~(shell & (diff <= wedge_deg / 2.0))
                labels, _ = ndimage.label(S2, structure=EIGHT)
                ring_labels = set(np.unique(labels[ring & S2]).tolist()) - {0}
                anchor_labels = set(np.unique(labels[anchor & S2]).tolist()) - {0}
                if not ring_labels & anchor_labels:
                    fails.append((centre, th))
                    break
        return fails

    def pocket_sizes(self, edge_band):
        """Areas of the pocket pieces touching the outer edge zone vs the rest."""
        labels, n = ndimage.label(self.pocket)
        edge_mask = np.zeros(self.pocket.shape, bool)
        for band, hole in zip(self.loop_band, self.is_hole):
            if not hole:
                edge_mask |= band
        edge_mask = ndimage.binary_dilation(edge_mask, iterations=max(1, int(edge_band / self.px)))
        edge_labels = set(np.unique(labels[edge_mask & self.pocket]).tolist()) - {0}
        sizes = ndimage.sum(np.ones_like(labels), labels, index=np.arange(1, n + 1)) * self.px ** 2
        edge = [float(sizes[k - 1]) for k in range(1, n + 1) if k in edge_labels]
        inner = [float(sizes[k - 1]) for k in range(1, n + 1) if k not in edge_labels]
        return edge, inner


def simulate(planner, layers, px=None):
    return Raster(planner, layers, px or min(planner.rib, planner.wall) / 4.0)
