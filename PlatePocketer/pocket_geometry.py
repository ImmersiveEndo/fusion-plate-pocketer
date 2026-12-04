"""Pure-Python 2D geometry for the Plate Pocketer add-in.

Everything in this module works on plain (x, y) tuples in sketch space,
in centimetres (Fusion's internal length unit). It has no dependency on the
Fusion API so it can be unit-tested with a normal Python interpreter.

The planner works like this:

1. The plate is described by layers: the selected face plus sections through
   the solid, each a set of polygonised loops. Material = solid in every
   layer, so features that don't break the top face are respected.
2. Ribs come from the chosen pattern. Standard / Truss: nodes at hole
   centres, plate corners (and edge points + an infill lattice for Standard)
   joined by a Delaunay triangulation, dropping edges that cross voids, hug
   walls or leave sliver pockets. Isogrid / Orthogrid / Honeycomb: regular
   grids aligned with the plate's longest edge. Voronoi: cells around
   jittered seeds.
4. After Fusion splits the sketch into profiles, ``classify`` decides which
   profiles are pockets: a pocket must lie in the material, be at least
   ``wall`` away from every plate edge and hole, stay out of every rib and be
   big enough for the cutter (inscribed radius > corner radius).
"""
import math

import random

STRATEGY_STANDARD = 'standard'   # truss between holes/corners + infill
STRATEGY_TRUSS = 'truss'         # truss between holes/corners only
STRATEGY_ISOGRID = 'isogrid'     # equilateral triangle grid
STRATEGY_ORTHOGRID = 'orthogrid'  # square grid
STRATEGY_HONEYCOMB = 'honeycomb'  # hexagonal cells
STRATEGY_VORONOI = 'voronoi'     # organic cells from jittered seeds
STRATEGY_OPEN = 'open'           # no ribs
STRATEGY_AUTO = STRATEGY_STANDARD  # backwards-compatible alias

# Scanline positions used to find an interior point of a region. Slightly
# irrational-looking values avoid landing exactly on polygon vertices.
_SCAN_FRACTIONS = (0.5013, 0.2511, 0.7517, 0.3763, 0.6261, 0.1259, 0.8753,
                   0.0631, 0.9377)


# --------------------------------------------------------------------------
# Basic helpers
# --------------------------------------------------------------------------
def dist(a, b):
    return math.hypot(a[0] - b[0], a[1] - b[1])


def dist_point_seg(p, a, b):
    ax, ay = a
    dx, dy = b[0] - ax, b[1] - ay
    l2 = dx * dx + dy * dy
    if l2 < 1e-18:
        return math.hypot(p[0] - ax, p[1] - ay)
    t = ((p[0] - ax) * dx + (p[1] - ay) * dy) / l2
    t = 0.0 if t < 0.0 else (1.0 if t > 1.0 else t)
    return math.hypot(p[0] - (ax + t * dx), p[1] - (ay + t * dy))


def dist_point_strip(p, a, b):
    """Perpendicular distance from p to segment ab, or inf if p projects
    outside the segment (i.e. the rib band is a rectangle with no end caps)."""
    ax, ay = a
    dx, dy = b[0] - ax, b[1] - ay
    l2 = dx * dx + dy * dy
    if l2 < 1e-18:
        return float('inf')
    t = ((p[0] - ax) * dx + (p[1] - ay) * dy) / l2
    if t < 0.0 or t > 1.0:
        return float('inf')
    return abs((p[0] - ax) * dy - (p[1] - ay) * dx) / math.sqrt(l2)


def dedupe(points, tol=1e-7):
    out = []
    for p in points:
        if not out or dist(out[-1], p) > tol:
            out.append(p)
    if len(out) > 2 and dist(out[0], out[-1]) <= tol:
        out.pop()
    return out


def chain_curves(curves, tol=1e-3):
    """Join polylines (in any order / direction) into one ordered closed loop."""
    pieces = [list(c) for c in curves if len(c) >= 2]
    if not pieces:
        return []
    loop = pieces.pop(0)
    while pieces:
        end = loop[-1]
        best_i, best_rev, best_d = 0, False, float('inf')
        for i, c in enumerate(pieces):
            d0, d1 = dist(end, c[0]), dist(end, c[-1])
            if d0 < best_d:
                best_i, best_rev, best_d = i, False, d0
            if d1 < best_d:
                best_i, best_rev, best_d = i, True, d1
        c = pieces.pop(best_i)
        if best_rev:
            c.reverse()
        loop.extend(c[1:] if best_d <= tol else c)
    return dedupe(loop, 1e-6)


def loop_segments(loop):
    n = len(loop)
    return [(loop[i], loop[(i + 1) % n]) for i in range(n)] if n >= 2 else []


def polyline_segments(pts):
    return [(pts[i], pts[i + 1]) for i in range(len(pts) - 1)]


def bbox_of_segments(segs):
    xs = [p[0] for s in segs for p in s]
    ys = [p[1] for s in segs for p in s]
    return min(xs), min(ys), max(xs), max(ys)


def point_in_segments(p, segs):
    """Even-odd containment against an unordered soup of closed-loop segments."""
    x, y = p
    inside = False
    for (x1, y1), (x2, y2) in segs:
        if (y1 > y) != (y2 > y):
            xi = x1 + (y - y1) * (x2 - x1) / (y2 - y1)
            if xi > x:
                inside = not inside
    return inside


def fit_circle(loop, rel_tol=0.01):
    """Return (centre, radius) if the polygon is (a stroked) circle."""
    if len(loop) < 8:
        return None
    xs = [p[0] for p in loop]
    ys = [p[1] for p in loop]
    c = ((min(xs) + max(xs)) / 2.0, (min(ys) + max(ys)) / 2.0)
    radii = [dist(c, p) for p in loop]
    r = sum(radii) / len(radii)
    if r <= 0 or (max(radii) - min(radii)) > rel_tol * r:
        return None
    return c, r


def loop_perimeter(loop):
    return sum(dist(a, b) for a, b in loop_segments(loop))


def _dp_open(pts, tol):
    keep = [False] * len(pts)
    keep[0] = keep[-1] = True
    stack = [(0, len(pts) - 1)]
    while stack:
        i, j = stack.pop()
        best, idx = -1.0, -1
        for k in range(i + 1, j):
            d = dist_point_seg(pts[k], pts[i], pts[j])
            if d > best:
                best, idx = d, k
        if idx >= 0 and best > tol:
            keep[idx] = True
            stack.append((i, idx))
            stack.append((idx, j))
    return [p for p, k in zip(pts, keep) if k]


def simplify_closed(loop, tol):
    n = len(loop)
    if n < 4:
        return list(loop)
    far = max(range(n), key=lambda i: dist(loop[0], loop[i]))
    if far == 0:
        return list(loop)
    a = _dp_open(loop[:far + 1], tol)
    b = _dp_open(loop[far:] + [loop[0]], tol)
    return a[:-1] + b[:-1]


def corners(loop, simplify_tol, min_turn_deg=30.0):
    """Points where the (simplified) loop turns sharply: plate corners."""
    pts = simplify_closed(loop, simplify_tol)
    n = len(pts)
    out = []
    if n < 3:
        return out
    for i in range(n):
        a, b, c = pts[i - 1], pts[i], pts[(i + 1) % n]
        v1 = (b[0] - a[0], b[1] - a[1])
        v2 = (c[0] - b[0], c[1] - b[1])
        l1, l2 = math.hypot(*v1), math.hypot(*v2)
        if l1 < 1e-9 or l2 < 1e-9:
            continue
        cosang = max(-1.0, min(1.0, (v1[0] * v2[0] + v1[1] * v2[1]) / (l1 * l2)))
        if math.degrees(math.acos(cosang)) >= min_turn_deg:
            out.append(b)
    return out


def perimeter_samples(loop, spacing):
    """Points every ``spacing`` along a closed loop (offset by half a step)."""
    if spacing <= 0:
        return []
    segs = loop_segments(loop)
    total = sum(dist(a, b) for a, b in segs)
    count = int(total // spacing)
    if count < 2:
        return []
    step = total / count
    targets = [step * (k + 0.5) for k in range(count)]
    out, acc, ti = [], 0.0, 0
    for a, b in segs:
        L = dist(a, b)
        while ti < len(targets) and targets[ti] <= acc + L:
            t = (targets[ti] - acc) / L if L > 0 else 0.0
            out.append((a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t))
            ti += 1
        acc += L
    return out


def tri_lattice(bbox, spacing):
    xmin, ymin, xmax, ymax = bbox
    if spacing <= 0:
        return []
    h = spacing * math.sqrt(3.0) / 2.0
    rows = int((ymax - ymin) / h) + 1
    cols = int((xmax - xmin) / spacing) + 2
    y0 = ymin + ((ymax - ymin) - (rows - 1) * h) / 2.0
    x0 = xmin + ((xmax - xmin) - (cols - 1) * spacing) / 2.0
    pts = []
    for j in range(rows):
        shift = spacing / 2.0 if j % 2 else 0.0
        for i in range(cols):
            pts.append((x0 + i * spacing + shift - spacing / 4.0, y0 + j * h))
    return pts


# --------------------------------------------------------------------------
# Delaunay triangulation (Bowyer-Watson) - fine for the few hundred nodes a
# plate needs.
# --------------------------------------------------------------------------
def _circumcircle(a, b, c):
    d = 2.0 * (a[0] * (b[1] - c[1]) + b[0] * (c[1] - a[1]) + c[0] * (a[1] - b[1]))
    if abs(d) < 1e-14:
        return (0.0, 0.0), float('inf')
    a2 = a[0] ** 2 + a[1] ** 2
    b2 = b[0] ** 2 + b[1] ** 2
    c2 = c[0] ** 2 + c[1] ** 2
    ux = (a2 * (b[1] - c[1]) + b2 * (c[1] - a[1]) + c2 * (a[1] - b[1])) / d
    uy = (a2 * (c[0] - b[0]) + b2 * (a[0] - c[0]) + c2 * (b[0] - a[0])) / d
    return (ux, uy), math.hypot(a[0] - ux, a[1] - uy)


def delaunay_triangles(points):
    """Return the Delaunay triangles as (i, j, k) index triples."""
    n = len(points)
    if n < 3:
        return []
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    mx, my = (min(xs) + max(xs)) / 2.0, (min(ys) + max(ys)) / 2.0
    d = max(max(xs) - min(xs), max(ys) - min(ys), 1e-6) * 20.0
    pts = list(points) + [(mx - d, my - d), (mx + d, my - d), (mx, my + d)]
    tris = {(n, n + 1, n + 2): _circumcircle(pts[n], pts[n + 1], pts[n + 2])}
    for i in range(n):
        p = pts[i]
        bad = [t for t, (c, r) in tris.items() if dist(p, c) <= r * (1 + 1e-12)]
        edge_count = {}
        for t in bad:
            for e in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                key = (min(e), max(e))
                edge_count[key] = edge_count.get(key, 0) + 1
            del tris[t]
        for (a, b), cnt in edge_count.items():
            if cnt == 1:
                t = (a, b, i)
                tris[t] = _circumcircle(pts[a], pts[b], pts[i])
    return [t for t in tris if max(t) < n]


def delaunay_edges(points):
    """Return the set of (i, j) index pairs of the Delaunay triangulation."""
    n = len(points)
    if n < 2:
        return set()
    if n == 2:
        return {(0, 1)}
    edges = set()
    for t in delaunay_triangles(points):
        for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            edges.add((min(a, b), max(a, b)))
    if not edges:  # all points collinear
        far = max(range(n), key=lambda k: dist(points[0], points[k]))
        ux, uy = points[far][0] - points[0][0], points[far][1] - points[0][1]
        order = sorted(range(n), key=lambda k: points[k][0] * ux + points[k][1] * uy)
        edges = {(min(order[k], order[k + 1]), max(order[k], order[k + 1]))
                 for k in range(n - 1)}
    return edges


# --------------------------------------------------------------------------
# Spatial index for "is any segment within distance d of point p?"
# --------------------------------------------------------------------------
class SegIndex(object):
    def __init__(self, segs, cell):
        self.cell = max(cell, 1e-6)
        self.grid = {}
        self.segs = list(segs)
        c = self.cell
        for idx, (a, b) in enumerate(self.segs):
            i0, i1 = int(math.floor(min(a[0], b[0]) / c)), int(math.floor(max(a[0], b[0]) / c))
            j0, j1 = int(math.floor(min(a[1], b[1]) / c)), int(math.floor(max(a[1], b[1]) / c))
            for i in range(i0, i1 + 1):
                for j in range(j0, j1 + 1):
                    self.grid.setdefault((i, j), []).append(idx)

    def _candidates(self, p, d):
        c = self.cell
        seen = set()
        for i in range(int(math.floor((p[0] - d) / c)), int(math.floor((p[0] + d) / c)) + 1):
            for j in range(int(math.floor((p[1] - d) / c)), int(math.floor((p[1] + d) / c)) + 1):
                for idx in self.grid.get((i, j), ()):
                    if idx not in seen:
                        seen.add(idx)
                        yield self.segs[idx]

    def any_within(self, p, d, metric=dist_point_seg):
        if d <= 0:
            return False
        for a, b in self._candidates(p, d):
            if metric(p, a, b) < d:
                return True
        return False

    def min_dist(self, p, cap):
        best = cap
        for a, b in self._candidates(p, cap):
            dd = dist_point_seg(p, a, b)
            if dd < best:
                best = dd
        return best

    def ids_within(self, p, d):
        """Indices of the segments closer than d to p."""
        c = self.cell
        out = set()
        for i in range(int(math.floor((p[0] - d) / c)), int(math.floor((p[0] + d) / c)) + 1):
            for j in range(int(math.floor((p[1] - d) / c)), int(math.floor((p[1] + d) / c)) + 1):
                for idx in self.grid.get((i, j), ()):
                    if idx not in out:
                        a, b = self.segs[idx]
                        if dist_point_seg(p, a, b) < d:
                            out.add(idx)
        return out


def closest_point_on_seg(p, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    l2 = dx * dx + dy * dy
    if l2 < 1e-18:
        return a
    t = max(0.0, min(1.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2))
    return (a[0] + t * dx, a[1] + t * dy)


def seg_seg_closest(s1, s2):
    """Distance between two segments and the midpoint of their closest points."""
    (a, b), (c, d) = s1, s2
    r = (b[0] - a[0], b[1] - a[1])
    s = (d[0] - c[0], d[1] - c[1])
    den = r[0] * s[1] - r[1] * s[0]
    if abs(den) > 1e-15:
        t = ((c[0] - a[0]) * s[1] - (c[1] - a[1]) * s[0]) / den
        u = ((c[0] - a[0]) * r[1] - (c[1] - a[1]) * r[0]) / den
        if 0.0 <= t <= 1.0 and 0.0 <= u <= 1.0:
            return 0.0, (a[0] + t * r[0], a[1] + t * r[1])
    best = None
    for p, (e, f) in ((a, s2), (b, s2), (c, s1), (d, s1)):
        q = closest_point_on_seg(p, e, f)
        dd = dist(p, q)
        if best is None or dd < best[0]:
            best = (dd, ((p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0))
    return best


def sample_segment(a, b, step):
    n = max(1, int(math.ceil(dist(a, b) / max(step, 1e-6))))
    return [(a[0] + (b[0] - a[0]) * k / float(n), a[1] + (b[1] - a[1]) * k / float(n))
            for k in range(n + 1)]


class _StripIndex(object):
    """Horizontal strips for fast even-odd ray casting."""

    def __init__(self, segs, height):
        self.h = max(height, 1e-6)
        self.strips = {}
        for s in segs:
            (x1, y1), (x2, y2) = s
            for k in range(int(math.floor(min(y1, y2) / self.h)),
                           int(math.floor(max(y1, y2) / self.h)) + 1):
                self.strips.setdefault(k, []).append(s)

    def contains(self, p):
        return point_in_segments(p, self.strips.get(int(math.floor(p[1] / self.h)), ()))


def interior_point(segs):
    """Find a point well inside the region bounded by ``segs``.

    Returns (point, clearance) where clearance is the distance from the point
    to the region boundary - a lower bound on the region's inscribed radius.
    """
    if not segs:
        return None, 0.0
    xmin, ymin, xmax, ymax = bbox_of_segments(segs)
    cands = []
    for f in _SCAN_FRACTIONS:
        y = ymin + (ymax - ymin) * f
        hits = sorted(x1 + (y - y1) * (x2 - x1) / (y2 - y1)
                      for (x1, y1), (x2, y2) in segs if (y1 > y) != (y2 > y))
        for k in range(0, len(hits) - 1, 2):
            cands.append(((hits[k] + hits[k + 1]) / 2.0, y))
        x = xmin + (xmax - xmin) * f
        hits = sorted(y1 + (x - x1) * (y2 - y1) / (x2 - x1)
                      for (x1, y1), (x2, y2) in segs if (x1 > x) != (x2 > x))
        for k in range(0, len(hits) - 1, 2):
            cands.append((x, (hits[k] + hits[k + 1]) / 2.0))
    best, best_d = None, -1.0
    for c in cands:
        d = min(dist_point_seg(c, a, b) for a, b in segs)
        if d > best_d:
            best, best_d = c, d
    return best, max(best_d, 0.0)


# --------------------------------------------------------------------------
# The planner
# --------------------------------------------------------------------------
class Classification(object):
    def __init__(self, is_pocket, reason, sample=None, clearance=0.0):
        self.is_pocket = is_pocket
        self.reason = reason
        self.sample = sample
        self.clearance = clearance

    def __repr__(self):
        return 'Classification(%r, %r, clearance=%.4f)' % (self.is_pocket, self.reason, self.clearance)


def _same_loop(a, b, tol=0.005):
    ba, bb = bbox_of_segments(loop_segments(a)), bbox_of_segments(loop_segments(b))
    if any(abs(x - y) > tol for x, y in zip(ba, bb)):
        return False
    pa, pb = loop_perimeter(a), loop_perimeter(b)
    return abs(pa - pb) <= max(0.01 * max(pa, pb), tol)


def group_loops(polylines, tol=1e-3):
    """Group unordered polylines (e.g. the edges of a plane section) into
    closed loops. Returns a list of (indices, ordered_loop)."""
    n = len(polylines)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    ends = [(pl[0], pl[-1]) for pl in polylines]
    for i in range(n):
        for j in range(i + 1, n):
            if min(dist(p, q) for p in ends[i] for q in ends[j]) <= tol:
                parent[find(i)] = find(j)
    groups = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)
    out = []
    for idx in groups.values():
        loop = chain_curves([polylines[i] for i in idx], tol)
        if len(loop) >= 3:
            out.append((idx, loop))
    return out


class PocketPlanner(object):
    """Plans ribs for a plate and decides which sketch regions are pockets.

    layers:         list of cross-sections of the plate. Each layer is a list of
                    closed polylines [(x, y), ...] in sketch space (cm). Layer 0
                    is normally the selected face; the others are slices
                    through the solid, so holes, counterbores, steps and side
                    holes that don't break the top face are respected too.
                    A point is "material" only if it is solid in every layer.
    wall:           minimum material left around the plate edge and holes
    rib_width:      width of the ribs between pockets
    corner_radius:  fillet radius of the pocket corners (= cutter radius)
    strategy:       one of the STRATEGY_* constants
    cell_size:      max pocket span (standard) / grid or cell size (patterns)
    angle_deg:      extra rotation for grid patterns (added to the auto angle
                    that aligns the pattern with the plate's longest edge)
    seed:           random seed for the Voronoi pattern
    min_pocket:     smallest pocket width worth cutting
    """

    CHECK_TOL = 0.01  # 0.1 mm tolerance for the safety checks (cm)

    def __init__(self, layers, wall, rib_width, corner_radius,
                 strategy=STRATEGY_STANDARD, cell_size=0.0, angle_deg=0.0, seed=1,
                 min_pocket=0.0, connect_islands=True, void_layers=()):
        self.wall = float(wall)
        self.rib = float(rib_width)
        self.corner_r = float(corner_radius)
        self.strategy = strategy
        self.max_span = float(cell_size)
        self.angle_deg = float(angle_deg)
        self.seed = int(seed)
        self.min_clearance = max(self.corner_r * 1.02, float(min_pocket) / 2.0)
        self.boss_r = 0.8 * self.rib

        # Unique loops across all layers (a through hole shows up in every
        # slice), remembering where each came from.
        self.loops, self.sources, self.is_hole = [], [], []
        layer_segs = []
        void_segs = []
        # Void layers (sources indexed after the normal layers) describe what
        # must be EMPTY, e.g. a section just past the plate's bottom face:
        # through pockets must not run into anything below the plate.
        all_layers = [(l, False) for l in layers] + [(l, True) for l in void_layers]
        for li, (layer, is_void) in enumerate(all_layers):
            layer = [list(l) for l in layer if len(l) >= 3]
            segs = []
            for l in layer:
                segs.extend(loop_segments(l))
            if not segs:
                continue
            (void_segs if is_void else layer_segs).append(segs)
            for ei, l in enumerate(layer):
                if any(_same_loop(l, u) for u in self.loops):
                    continue
                # nested an odd number of times inside its layer -> it's a hole
                # (inverted for void layers: their outermost loops are obstacles)
                depth = sum(1 for o in layer if o is not l
                            and point_in_segments(l[0], loop_segments(o)))
                self.loops.append(l)
                self.sources.append((li, ei))
                self.is_hole.append((depth % 2 == 1) != is_void)
        if not self.loops:
            raise ValueError('no boundary loops')

        self.segs = []
        for l in self.loops:
            self.segs.extend(loop_segments(l))
        self.bbox = bbox_of_segments(self.segs)
        diag = math.hypot(self.bbox[2] - self.bbox[0], self.bbox[3] - self.bbox[1])
        self.diag = diag
        self.cell = max(diag / 60.0, self.wall / 2.0, 1e-3)
        self.index = SegIndex(self.segs, self.cell)
        self.layer_strips = [_StripIndex(s, self.cell) for s in layer_segs]
        self.void_strips = [_StripIndex(s, self.cell) for s in void_segs]

        self.circles = {}
        for i, l in enumerate(self.loops):
            if self.is_hole[i]:
                c = fit_circle(l)
                if c:
                    self.circles[i] = c

        self.base_angle = self._auto_angle() + math.radians(self.angle_deg)
        self.nodes = []
        self.ribs = []
        self.bosses = []
        if strategy != STRATEGY_OPEN and self.rib > 0:
            planners = {
                STRATEGY_STANDARD: self._plan_truss,
                STRATEGY_TRUSS: self._plan_truss,
                STRATEGY_ISOGRID: self._plan_isogrid,
                STRATEGY_ORTHOGRID: self._plan_orthogrid,
                STRATEGY_HONEYCOMB: self._plan_honeycomb,
                STRATEGY_VORONOI: self._plan_voronoi,
            }
            needs_cell = strategy not in (STRATEGY_STANDARD, STRATEGY_TRUSS)
            if not (needs_cell and self.max_span <= self.rib):
                planners.get(strategy, self._plan_truss)()
            if needs_cell:
                self._clip_ribs()
        self.connectors = []
        if connect_islands and self.rib > 0:
            self._connect_islands()
        if self.ribs:
            self._seal_junctions()
        self.rib_index = SegIndex(self.ribs, self.cell)
        self.boss_index = SegIndex([(b, b) for b in self.bosses], self.cell)

    def _clip_ribs(self):
        """Trim pattern ribs to the part that matters (in the plate or near
        its walls). Grid lines and Voronoi edges otherwise run far outside the
        plate, where they cross each other and make hundreds of useless
        sketch profiles that Fusion has to compute and we have to classify."""
        reach = self.wall + self.rib
        clipped = []
        for a, b in self.ribs:
            L = dist(a, b)
            if L < 1e-9:
                continue
            steps = max(2, min(1000, int(L / max(self.rib * 0.5, L / 1000.0, 1e-3))))
            ts = []
            for k in range(steps + 1):
                t = k / float(steps)
                p = (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)
                if self.in_material(p) or self.index.any_within(p, reach):
                    ts.append(t)
            if not ts:
                continue
            pad = (self.rib + L / steps) / L
            t0, t1 = max(0.0, ts[0] - pad), min(1.0, ts[-1] + pad)
            lerp = lambda t: (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)
            # keep exact endpoints when untouched so junction keys still match
            clipped.append((a if t0 == 0.0 else lerp(t0), b if t1 == 1.0 else lerp(t1)))
        self.ribs = clipped

    def _seal_junctions(self):
        """Put a boss on every rib end inside the pocket area whose ribs leave
        a gap of 180 degrees or more (including dangling single ribs). Without
        it the pocket next to the junction leaks into the rib band, the
        region fails the safety check and the whole cell is left solid."""
        q = 1e-5
        ends = {}
        for a, b in self.ribs:
            for u, v in ((a, b), (b, a)):
                key = (round(u[0] / q), round(u[1] / q))
                ends.setdefault(key, (u, []))[1].append(math.atan2(v[1] - u[1], v[0] - u[0]))
        have = set((round(b[0] / q), round(b[1] / q)) for b in self.bosses)
        h = self.rib / 2.0
        for key, (p, angs) in ends.items():
            if key in have or not self.in_material(p):
                continue
            if self.index.any_within(p, self.wall - self.boss_r):
                continue  # buried in the wall band, nothing can leak
            angs.sort()
            n = len(angs)
            gaps = [(angs[(i + 1) % n] - angs[i]) % (2 * math.pi) for i in range(n)]
            if not (n == 1 or max(gaps) >= math.pi - 1e-6):
                continue
            # A rib that ends inside another rib (e.g. a connector meeting a
            # rib in a T) is already sealed if its corners are covered.
            corners = []
            for ang in angs:
                nx, ny = -math.sin(ang) * h, math.cos(ang) * h
                corners += [(p[0] + nx, p[1] + ny), (p[0] - nx, p[1] - ny)]
            if all(self._covered_by_other_rib(c, p) for c in corners):
                continue
            self.bosses.append(p)

    def _covered_by_other_rib(self, c, end):
        """Is point c inside a rib band that doesn't end at ``end``?"""
        h = self.rib / 2.0 - 1e-6
        for a, b in self.ribs:
            if dist(a, end) < 1e-5 or dist(b, end) < 1e-5:
                continue
            if dist_point_strip(c, a, b) < h:
                return True
        return False

    # -- connectivity ---------------------------------------------------------
    def _connect_islands(self):
        """Tie every hole ring and rib to the outer wall.

        Grid / Voronoi patterns don't know where the holes are, so a hole's
        wall ring can end up in the middle of a pocket with nothing touching
        it - with through pockets that ring would fall out of the plate. This
        works out which pieces of material touch (wall bands, hole rings,
        ribs), then adds the shortest valid connector rib for each floating
        piece, nearest first, so chains of holes link up naturally. Holes get a
        second connector from another direction where one is reasonably close.
        """
        nL = len(self.loops)
        h = self.rib / 2.0
        step = max(min(self.wall, self.rib) / 2.0, 1e-3)
        seg_loop = []
        for i, l in enumerate(self.loops):
            seg_loop.extend([i] * len(l))

        parent = {}

        def find(x):
            parent.setdefault(x, x)
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        def union(x, y):
            rx, ry = find(x), find(y)
            if rx != ry:
                parent[rx] = ry

        # Pieces only count as joined when they overlap solidly - a rib that
        # merely grazes a hole ring would leave a weak, thin neck.
        # wall band <-> wall band: overlap at least half a wall deep
        for i, l in enumerate(self.loops):
            find(i)
            for a, b in loop_segments(l):
                for p in sample_segment(a, b, step):
                    for sid in self.index.ids_within(p, 1.5 * self.wall):
                        if seg_loop[sid] != i:
                            union(i, seg_loop[sid])

        # rib <-> wall band
        def link_rib(k):
            a, b = self.ribs[k]
            find(nL + k)
            for p in sample_segment(a, b, step):
                for sid in self.index.ids_within(p, self.wall):  # centreline inside the band
                    union(nL + k, seg_loop[sid])

        for k in range(len(self.ribs)):
            link_rib(k)

        # rib <-> rib (bands overlap somewhere in the material)
        boxes = [(min(a[0], b[0]) - 2 * h, min(a[1], b[1]) - 2 * h,
                  max(a[0], b[0]) + 2 * h, max(a[1], b[1]) + 2 * h) for a, b in self.ribs]
        for k1 in range(len(self.ribs)):
            b1 = boxes[k1]
            for k2 in range(k1 + 1, len(self.ribs)):
                b2 = boxes[k2]
                if b1[0] > b2[2] or b2[0] > b1[2] or b1[1] > b2[3] or b2[1] > b1[3]:
                    continue
                d, m = seg_seg_closest(self.ribs[k1], self.ribs[k2])
                if d < h and (self.in_material(m) or self.index.any_within(m, self.wall)):
                    union(nL + k1, nL + k2)

        anchors = [i for i in range(nL) if not self.is_hole[i]]
        if not anchors:
            return

        def anchored(x):
            r = find(x)
            return any(find(a) == r for a in anchors)

        # Floating components and the anchored structure to connect them to.
        comps = {}
        for i in range(nL):
            if not anchored(i):
                comps.setdefault(find(i), {'loops': [], 'ribs': []})['loops'].append(i)
        for k in range(len(self.ribs)):
            if not anchored(nL + k):
                comps.setdefault(find(nL + k), {'loops': [], 'ribs': []})['ribs'].append(k)
        if not comps:
            return

        targets = []
        for i in range(nL):
            if anchored(i):
                targets.extend((a, b, i) for a, b in loop_segments(self.loops[i]))
        for k in range(len(self.ribs)):
            if anchored(nL + k):
                targets.append((self.ribs[k][0], self.ribs[k][1], nL + k))

        def sources(comp):
            out = []
            for i in comp['loops']:
                if i in self.circles:
                    c, r = self.circles[i]
                    out.append((c, r))
                else:
                    l = self.loops[i]
                    stride = max(1, len(l) // 48)
                    out.extend((l[j], 0.0) for j in range(0, len(l), stride))
            for k in comp['ribs']:
                a, b = self.ribs[k]
                out.extend((p, 0.0) for p in sample_segment(a, b, max(step, dist(a, b) / 24.0)))
            return out

        def candidates(srcs, tgts):
            out = []
            for s, void_r in srcs:
                for a, b, node in tgts:
                    q = closest_point_on_seg(s, a, b)
                    out.append((dist(s, q) - void_r, s, q, void_r, node))
            out.sort(key=lambda c: c[0])
            return out

        def valid(c):
            _, s, q, void_r, _ = c
            if dist(s, q) - void_r < 1e-6:
                return False
            for p in sample_segment(s, q, step):
                if dist(p, s) <= void_r + 1e-6:
                    continue
                if not self.in_material(p) and not self.index.any_within(p, 1e-3):
                    return False
            return True

        def first_valid(cands, pred=lambda c: True):
            for c in cands:
                if pred(c) and valid(c):
                    return c
            return None

        src_cache = dict((r, sources(c)) for r, c in comps.items())
        best = dict((r, first_valid(candidates(src_cache[r], targets))) for r in comps)
        want_second = self.strategy != STRATEGY_OPEN

        def add_connector(root, c):
            _, s, q, _, node = c
            self.ribs.append((s, q))
            self.connectors.append((s, q))
            k = len(self.ribs) - 1
            union(nL + k, root)
            union(nL + k, node)
            return (s, q, nL + k)

        while comps:
            live = [(c[0], r) for r, c in best.items() if c is not None]
            if not live:
                break  # whatever is left can't be reached without crossing a void
            _, root = min(live)
            comp = comps.pop(root)
            first = best.pop(root)
            new_targets = [add_connector(root, first)]
            if want_second and comp['loops']:
                fs, fq = first[1], first[2]
                ang1 = math.atan2(fq[1] - fs[1], fq[0] - fs[0])
                limit = 2.0 * first[0] + 2.0 * self.wall

                def other_direction(c):
                    if c[0] > limit:
                        return False
                    a2 = math.atan2(c[2][1] - c[1][1], c[2][0] - c[1][0])
                    diff = abs((a2 - ang1 + math.pi) % (2 * math.pi) - math.pi)
                    return diff >= math.radians(60)

                hole_srcs = [s for s in src_cache[root] if s[1] > 0] or src_cache[root]
                second = first_valid([c for c in candidates(hole_srcs, targets)
                                      if c[0] <= limit], other_direction)
                if second:
                    new_targets.append(add_connector(root, second))
            # the component is anchored now: its pieces become targets
            for i in comp['loops']:
                new_targets.extend((a, b, i) for a, b in loop_segments(self.loops[i]))
            for k in comp['ribs']:
                new_targets.append((self.ribs[k][0], self.ribs[k][1], nL + k))
            targets.extend(new_targets)
            for r in list(best):
                c = first_valid(candidates(src_cache[r], new_targets))
                if c is not None and (best[r] is None or c[0] < best[r][0]):
                    best[r] = c

    # -- queries ------------------------------------------------------------
    def in_material(self, p):
        return (all(s.contains(p) for s in self.layer_strips)
                and not any(s.contains(p) for s in self.void_strips))

    def _auto_angle(self):
        """Direction of the longest straight edge of the plate outline."""
        outers = [l for l, h in zip(self.loops, self.is_hole) if not h]
        if not outers:
            return 0.0
        outer = max(outers, key=lambda l: (lambda b: (b[2] - b[0]) * (b[3] - b[1]))(
            bbox_of_segments(loop_segments(l))))
        pts = simplify_closed(outer, max(self.diag * 0.002, 1e-3))
        best, ang = 0.0, 0.0
        for a, b in loop_segments(pts):
            L = dist(a, b)
            if L > best:
                best, ang = L, math.atan2(b[1] - a[1], b[0] - a[0])
        return ang

    def boundary_distance(self, p, cap):
        return self.index.min_dist(p, cap)

    def _in_rib(self, p, shrink):
        half = self.rib / 2.0 - shrink
        if self.ribs and self.rib_index.any_within(p, half, dist_point_strip):
            return True
        return bool(self.bosses) and self.boss_index.any_within(p, self.boss_r - shrink)

    # -- pattern ribs (isogrid / orthogrid / honeycomb / voronoi) ------------
    def _touches_pocket(self, a, b):
        """True if some part of segment ab lies where a pocket could be."""
        L = dist(a, b)
        if L < 1e-6:
            return False
        steps = max(2, min(600, int(L / max(self.rib, L / 600.0, 1e-3))))
        clear = self.wall + 0.5 * self.rib
        for k in range(steps + 1):
            t = k / float(steps)
            p = (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)
            if self.in_material(p) and not self.index.any_within(p, clear):
                return True
        return False

    def _centre(self):
        return ((self.bbox[0] + self.bbox[2]) / 2.0, (self.bbox[1] + self.bbox[3]) / 2.0)

    def _plan_lines(self, angles, spacing):
        """Families of parallel full-length ribs through the plate centre."""
        cx, cy = self._centre()
        reach = self.diag / 2.0 + spacing
        k = int(reach / spacing) + 1
        for ang in angles:
            dx, dy = math.cos(ang), math.sin(ang)
            nx, ny = -dy, dx
            for i in range(-k, k + 1):
                ox, oy = cx + nx * i * spacing, cy + ny * i * spacing
                a = (ox - dx * reach, oy - dy * reach)
                b = (ox + dx * reach, oy + dy * reach)
                if self._touches_pocket(a, b):
                    self.ribs.append((a, b))

    def _plan_isogrid(self):
        t = self.base_angle
        h = self.max_span * math.sqrt(3.0) / 2.0  # line spacing of a triangle grid
        self._plan_lines([t, t + math.pi / 3.0, t + 2.0 * math.pi / 3.0], h)

    def _plan_orthogrid(self):
        t = self.base_angle
        self._plan_lines([t, t + math.pi / 2.0], self.max_span)

    def _lattice(self, spacing, angle, margin):
        """Triangular lattice (rotated by ``angle``) covering the plate."""
        cx, cy = self._centre()
        e1 = (math.cos(angle) * spacing, math.sin(angle) * spacing)
        e2 = (math.cos(angle + math.pi / 3.0) * spacing, math.sin(angle + math.pi / 3.0) * spacing)
        reach = self.diag / 2.0 + margin
        k = int(reach / (spacing * 0.8)) + 2
        x0, y0, x1, y1 = (self.bbox[0] - margin, self.bbox[1] - margin,
                          self.bbox[2] + margin, self.bbox[3] + margin)
        pts = []
        for j in range(-k, k + 1):
            for i in range(-k, k + 1):
                p = (cx + i * e1[0] + j * e2[0], cy + i * e1[1] + j * e2[1])
                if x0 <= p[0] <= x1 and y0 <= p[1] <= y1:
                    pts.append(p)
        return pts

    def _plan_honeycomb(self):
        s = self.max_span                 # centre-to-centre distance of cells
        R = s / math.sqrt(3.0)            # hexagon circumradius
        t = self.base_angle
        seen = set()
        q = max(self.rib * 0.1, 1e-4)
        for c in self._lattice(s, t, s):
            verts = [(c[0] + R * math.cos(t + math.pi / 6.0 + k * math.pi / 3.0),
                      c[1] + R * math.sin(t + math.pi / 6.0 + k * math.pi / 3.0)) for k in range(6)]
            for k in range(6):
                a, b = verts[k], verts[(k + 1) % 6]
                key = (round((a[0] + b[0]) / 2.0 / q), round((a[1] + b[1]) / 2.0 / q))
                if key in seen:
                    continue
                seen.add(key)
                if self._touches_pocket(a, b):
                    self.ribs.append((a, b))

    def _plan_voronoi(self):
        s = self.max_span
        rng = random.Random(self.seed)
        seeds = []
        keep_off = self.wall + 0.25 * s
        for p in self._lattice(s, self.base_angle, 0.0):
            q = (p[0] + rng.uniform(-0.38, 0.38) * s, p[1] + rng.uniform(-0.38, 0.38) * s)
            if self.in_material(q) and not self.index.any_within(q, keep_off):
                seeds.append(q)
        n_real = len(seeds)
        if n_real < 2:
            return
        # Ring of ghost seeds outside the plate so every real cell is closed.
        x0, y0, x1, y1 = self.bbox
        m = 1.5 * s
        gx = max(2, int((x1 - x0 + 2 * m) / s) + 1)
        gy = max(2, int((y1 - y0 + 2 * m) / s) + 1)
        for i in range(gx + 1):
            x = x0 - m + (x1 - x0 + 2 * m) * i / gx
            seeds += [(x, y0 - m), (x, y1 + m)]
        for j in range(1, gy):
            y = y0 - m + (y1 - y0 + 2 * m) * j / gy
            seeds += [(x0 - m, y), (x1 + m, y)]
        tris = delaunay_triangles(seeds)
        centres = [_circumcircle(seeds[a], seeds[b], seeds[c])[0] for a, b, c in tris]
        edge_tris = {}
        for ti, (a, b, c) in enumerate(tris):
            for e in ((a, b), (b, c), (c, a)):
                edge_tris.setdefault((min(e), max(e)), []).append(ti)
        for (i, j), ts in sorted(edge_tris.items()):
            if len(ts) != 2:
                continue
            a, b = centres[ts[0]], centres[ts[1]]
            if dist(a, b) > 1e-6 and self._touches_pocket(a, b):
                self.ribs.append((a, b))

    # -- truss ribs (standard / truss) --------------------------------------
    def _plan_truss(self):
        merge = max(self.wall, 1.5 * self.rib + 2.0 * self.corner_r)
        nodes = []

        # An edge node this close to a hole would only create a sliver rib
        # running through the hole's keep-out band.
        hole_gap = 2.0 * self.wall + self.rib + 2.0 * self.corner_r

        def add(p, void_r, kind):
            for n in nodes:
                limit = merge
                if kind != 'hole' and n['kind'] == 'hole':
                    limit = max(merge, n['void_r'] + hole_gap)
                if dist(n['p'], p) < limit:
                    return
            nodes.append({'p': p, 'void_r': void_r, 'kind': kind})

        for i in sorted(self.circles):
            c, r = self.circles[i]
            add(c, r, 'hole')
        simp = max(self.rib * 0.5, 0.01)
        for i, l in enumerate(self.loops):
            if i not in self.circles:
                for c in corners(l, simp):
                    add(c, 0.0, 'edge')
        if self.strategy == STRATEGY_STANDARD and self.max_span > 0:
            for i, l in enumerate(self.loops):
                if i not in self.circles:
                    for p in perimeter_samples(l, self.max_span):
                        add(p, 0.0, 'edge')
            keep_off = self.wall + 0.35 * self.max_span
            for p in tri_lattice(self.bbox, self.max_span):
                if self.in_material(p) and not self.index.any_within(p, keep_off):
                    add(p, 0.0, 'fill')

        self.nodes = nodes
        pts = [n['p'] for n in nodes]
        # Shortest edges first: they make the best-shaped triangles, and the
        # long sliver edges along the hull get rejected once their neighbours
        # are in place.
        edges = sorted(delaunay_edges(pts), key=lambda e: dist(pts[e[0]], pts[e[1]]))
        used = set()
        for i, j in edges:
            if self._rib_ok(nodes[i], nodes[j]):
                self.ribs.append((pts[i], pts[j]))
                used.update((i, j))
        self.bosses = [pts[i] for i in sorted(used) if nodes[i]['kind'] == 'fill']

    def _rib_ok(self, na, nb):
        a, b = na['p'], nb['p']
        L = dist(a, b)
        if L < 1e-6:
            return False
        ux, uy = (b[0] - a[0]) / L, (b[1] - a[1]) / L
        # Minimum useful pocket width beside a rib: two cutter diameters (or
        # twice the wall), otherwise the rib just leaves a sliver pocket.
        side = 0.5 * self.rib + max(4.0 * self.corner_r, 2.0 * self.wall)
        steps = max(4, min(200, int(L / max(self.rib, 1e-3))))
        clear = self.wall + 0.5 * self.rib
        in_zone = open_both = 0
        for k in range(1, steps):
            t = k / float(steps)
            p = (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)
            if dist(p, a) <= na['void_r'] + 1e-6 or dist(p, b) <= nb['void_r'] + 1e-6:
                continue  # inside the hole the rib radiates from
            if not self.in_material(p) and not self.index.any_within(p, 1e-4):
                return False  # crosses a cutout or leaves the plate
            if self.index.any_within(p, clear):
                continue  # this stretch is inside the wall band anyway
            in_zone += 1
            # Is there room for a cutter-sized pocket on both sides?
            ok = True
            for sgn in (1.0, -1.0):
                q = (p[0] - uy * side * sgn, p[1] + ux * side * sgn)
                if (not self.in_material(q) or self.index.any_within(q, self.wall)
                        or self._near_existing_rib(q)):
                    ok = False
                    break
            if ok:
                open_both += 1
        return in_zone > 0 and open_both >= 0.5 * in_zone

    def _near_existing_rib(self, q):
        half = self.rib / 2.0
        return any(dist_point_strip(q, a, b) < half for a, b in self.ribs)

    # -- region classification ---------------------------------------------
    def classify(self, region_segs):
        """Decide whether a sketch region (given as boundary segments) is a pocket."""
        segs = [s for s in region_segs if dist(s[0], s[1]) > 1e-9]
        if not segs:
            return Classification(False, 'empty')
        sample, clearance = interior_point(segs)
        if sample is None:
            return Classification(False, 'degenerate')
        tol = self.CHECK_TOL
        if not self.in_material(sample):
            return Classification(False, 'outside plate', sample, clearance)
        if self.index.any_within(sample, self.wall - tol):
            return Classification(False, 'wall', sample, clearance)
        if self._in_rib(sample, tol):
            return Classification(False, 'rib', sample, clearance)
        # Safety net: every point of the region boundary must respect the
        # wall and rib clearances, otherwise a missing keep-out curve would
        # let the pocket eat into the wall.
        # Sample densely enough that the boundary can't jump across a wall
        # band or a rib between two samples.
        step = max(min(self.wall, self.rib if self.ribs else self.wall) / 3.0, 0.005)
        for a, b in segs:
            n = max(1, int(math.ceil(dist(a, b) / step)))
            for k in range(n):
                t = k / float(n)
                p = (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)
                if self.index.any_within(p, self.wall - tol) or self._in_rib(p, tol):
                    return Classification(False, 'unsafe', sample, clearance)
        if clearance < self.min_clearance:
            return Classification(False, 'too small for cutter', sample, clearance)
        return Classification(True, 'pocket', sample, clearance)
