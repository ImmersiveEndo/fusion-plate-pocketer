import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'PlatePocketer'))
import pocket_geometry as geo  # noqa: E402

try:
    import numpy as np
    import raster_check  # needs numpy, scipy, matplotlib
except ImportError:  # pragma: no cover
    np = raster_check = None


def rect(x0, y0, x1, y1):
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]


def circle(cx, cy, r, n=48):
    return [(cx + r * math.cos(2 * math.pi * k / n), cy + r * math.sin(2 * math.pi * k / n))
            for k in range(n)]


def segs_of(*loops):
    out = []
    for l in loops:
        out.extend(geo.loop_segments(l))
    return out


# A 200 x 100 mm plate (units are cm) with four corner bolt holes and a bore.
PLATE = rect(0, 0, 20, 10)
HOLES = [circle(1, 1, 0.3), circle(19, 1, 0.3), circle(1, 9, 0.3), circle(19, 9, 0.3),
         circle(10, 5, 1.0)]


class HelperTests(unittest.TestCase):
    def test_chain_curves_handles_reversed_pieces(self):
        pieces = [[(0, 0), (1, 0)], [(1, 1), (1, 0)], [(0, 1), (1, 1)], [(0, 1), (0, 0)]]
        loop = geo.chain_curves(pieces)
        self.assertEqual(len(loop), 4)
        self.assertAlmostEqual(geo.loop_perimeter(loop), 4.0)

    def test_fit_circle(self):
        c, r = geo.fit_circle(circle(3, 4, 2))
        self.assertAlmostEqual(c[0], 3, places=6)
        self.assertAlmostEqual(c[1], 4, places=6)
        self.assertAlmostEqual(r, 2, places=2)
        self.assertIsNone(geo.fit_circle(rect(0, 0, 1, 1)))
        self.assertIsNone(geo.fit_circle(circle(0, 0, 1, n=6)))

    def test_corners_of_rectangle(self):
        self.assertEqual(len(geo.corners(PLATE, 0.05)), 4)

    def test_delaunay_square_with_centre(self):
        pts = [(0, 0), (1, 0), (1, 1), (0, 1), (0.5, 0.5)]
        self.assertEqual(len(geo.delaunay_edges(pts)), 8)

    def test_delaunay_collinear(self):
        self.assertEqual(geo.delaunay_edges([(0, 0), (2, 0), (1, 0)]), {(0, 2), (1, 2)})

    def test_interior_point_of_annulus(self):
        segs = segs_of(rect(0, 0, 10, 10), rect(2, 2, 8, 8))
        p, d = geo.interior_point(segs)
        self.assertTrue(geo.point_in_segments(p, segs))
        self.assertGreater(d, 0.9)


class ClassificationTests(unittest.TestCase):
    def planner(self, strategy=geo.STRATEGY_OPEN, holes=()):
        return geo.PocketPlanner([[PLATE] + list(holes)], wall=0.4, rib_width=0.3,
                                 corner_radius=0.2, strategy=strategy, cell_size=5.0)

    def test_open_pocket_accepted(self):
        p = self.planner()
        c = p.classify(segs_of(rect(0.4, 0.4, 19.6, 9.6)))
        self.assertTrue(c.is_pocket, c)

    def test_wall_band_rejected(self):
        p = self.planner()
        c = p.classify(segs_of(PLATE, rect(0.4, 0.4, 19.6, 9.6)))
        self.assertFalse(c.is_pocket)
        self.assertEqual(c.reason, 'wall')

    def test_pocket_that_eats_wall_rejected(self):
        p = self.planner()
        c = p.classify(segs_of(rect(0.1, 0.4, 19.6, 9.6)))
        self.assertFalse(c.is_pocket)
        self.assertEqual(c.reason, 'unsafe')

    def test_tiny_pocket_rejected(self):
        p = self.planner()
        c = p.classify(segs_of(rect(5, 5, 5.3, 5.3)))
        self.assertEqual(c.reason, 'too small for cutter')

    def test_quick_reject_keeps_reasons(self):
        # Thin regions skip the full check but keep the same verdict and reason.
        p = self.planner()
        c = p.classify(segs_of(rect(0.05, 2, 0.3, 8)))  # strip inside the edge wall band
        self.assertFalse(c.is_pocket)
        self.assertEqual(c.reason, 'wall')
        c = p.classify(segs_of(rect(5, 2, 5.3, 8)))     # thin strip in open material
        self.assertEqual(c.reason, 'too small for cutter')

    def test_hole_interior_rejected(self):
        p = self.planner(holes=HOLES)
        c = p.classify(segs_of(circle(10, 5, 1.0)))
        self.assertEqual(c.reason, 'outside plate')

    def test_hole_keepout_ring_rejected(self):
        p = self.planner(holes=HOLES)
        c = p.classify(segs_of(circle(10, 5, 1.0), circle(10, 5, 1.4)))
        self.assertEqual(c.reason, 'wall')


class RibPlanningTests(unittest.TestCase):
    def check_ribs(self, planner):
        for a, b in planner.ribs:
            for k in range(1, 20):
                t = k / 20.0
                q = (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)
                in_hole = any(geo.dist(q, c) < r + 1e-6 for c, r in planner.circles.values())
                self.assertTrue(planner.in_material(q) or in_hole
                                or planner.index.any_within(q, 1e-3),
                                'rib %r-%r leaves the plate at %r' % (a, b, q))

    def test_truss_connects_holes(self):
        p = geo.PocketPlanner([[PLATE] + HOLES], 0.4, 0.3, 0.2, geo.STRATEGY_TRUSS)
        self.assertGreaterEqual(len(p.ribs), 4)
        self.assertEqual(p.bosses, [])
        # every rib should touch the central bore
        bore = [r for r in p.ribs if min(geo.dist(r[0], (10, 5)), geo.dist(r[1], (10, 5))) < 1e-6]
        self.assertGreaterEqual(len(bore), 4)
        self.check_ribs(p)

    def test_auto_adds_infill_and_limits_span(self):
        p = geo.PocketPlanner([[PLATE] + HOLES], 0.4, 0.3, 0.2, geo.STRATEGY_AUTO, 4.0)
        truss = geo.PocketPlanner([[PLATE] + HOLES], 0.4, 0.3, 0.2, geo.STRATEGY_TRUSS)
        self.assertGreater(len(p.ribs), len(truss.ribs))
        self.check_ribs(p)

    def test_ribs_do_not_cross_cutouts(self):
        # L-shaped plate: no rib may cut across the missing corner
        l_plate = [(0, 0), (20, 0), (20, 10), (10, 10), (10, 20), (0, 20)]
        p = geo.PocketPlanner([[l_plate]], 0.4, 0.3, 0.2, geo.STRATEGY_AUTO, 5.0)
        self.assertTrue(p.ribs)
        self.check_ribs(p)

    def test_open_has_no_ribs_except_connectors(self):
        p = geo.PocketPlanner([[PLATE] + HOLES], 0.4, 0.3, 0.2, geo.STRATEGY_OPEN, 4.0)
        self.assertEqual(p.ribs, p.connectors)   # only what ties the holes in
        for i, hole in enumerate(p.is_hole):
            if hole:
                self.assertTrue(p._spread_ok(p.hole_connections(i)), 'hole %d' % i)
        p = geo.PocketPlanner([[PLATE] + HOLES], 0.4, 0.3, 0.2, geo.STRATEGY_OPEN, 4.0,
                              connect_islands=False)
        self.assertEqual(p.ribs, [])

    def test_rib_region_rejected(self):
        p = geo.PocketPlanner([[PLATE] + HOLES], 0.4, 0.3, 0.2, geo.STRATEGY_TRUSS)
        a, b = p.ribs[0]
        dx, dy = b[0] - a[0], b[1] - a[1]
        L = math.hypot(dx, dy)
        nx, ny = -dy / L * 0.15, dx / L * 0.15
        mid = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
        ux, uy = dx / L * 0.5, dy / L * 0.5
        band = [(mid[0] - ux + nx, mid[1] - uy + ny), (mid[0] + ux + nx, mid[1] + uy + ny),
                (mid[0] + ux - nx, mid[1] + uy - ny), (mid[0] - ux - nx, mid[1] - uy - ny)]
        c = p.classify(segs_of(band))
        self.assertFalse(c.is_pocket)


class LayerTests(unittest.TestCase):
    """Features that don't break the selected face show up in deeper slices."""

    def test_hidden_hole_blocks_pocket(self):
        # Top face is a plain rectangle; a slice lower down shows a hole
        # (e.g. drilled from the bottom) at (10, 5).
        top = [PLATE]
        slice_ = [PLATE, circle(10, 5, 0.5)]
        p = geo.PocketPlanner([top, slice_], 0.4, 0.3, 0.2, geo.STRATEGY_OPEN)
        self.assertEqual(len(p.loops), 2)            # outline de-duplicated
        self.assertTrue(p.is_hole[1])
        self.assertIn(1, p.circles)
        self.assertFalse(p.in_material((10, 5)))
        c = p.classify(segs_of(rect(0.4, 0.4, 19.6, 9.6)))
        self.assertIn(c.reason, ('unsafe', 'outside plate'))  # never cut over the hidden hole

    def test_side_notch_in_slice_moves_wall(self):
        notched = [(0, 0), (9, 0), (9, 2), (11, 2), (11, 0), (20, 0), (20, 10), (0, 10)]
        p = geo.PocketPlanner([[PLATE], [notched]], 0.4, 0.3, 0.2, geo.STRATEGY_OPEN)
        self.assertFalse(p.in_material((10, 1)))
        c = p.classify(segs_of(rect(0.4, 0.4, 19.6, 9.6)))
        self.assertFalse(c.is_pocket)

    def test_group_loops(self):
        sq = rect(0, 0, 1, 1)
        pieces = [[sq[0], sq[1]], [sq[2], sq[1]], [sq[2], sq[3]], [sq[0], sq[3]],
                  circle(5, 5, 1) + [circle(5, 5, 1)[0]]]
        loops = geo.group_loops(pieces)
        self.assertEqual(sorted(len(idx) for idx, _ in loops), [1, 4])

    def test_min_pocket_width(self):
        p = geo.PocketPlanner([[PLATE]], 0.4, 0.3, 0.2, geo.STRATEGY_OPEN, min_pocket=1.0)
        self.assertEqual(p.classify(segs_of(rect(5, 5, 5.8, 9))).reason, 'too small for cutter')
        self.assertTrue(p.classify(segs_of(rect(5, 5, 6.2, 9))).is_pocket)


class PatternTests(unittest.TestCase):
    def make(self, strategy, **kw):
        return geo.PocketPlanner([[PLATE] + HOLES], 0.4, 0.3, 0.2, strategy, 3.0, **kw)

    def test_each_pattern_makes_ribs(self):
        for s in (geo.STRATEGY_ISOGRID, geo.STRATEGY_ORTHOGRID, geo.STRATEGY_HONEYCOMB,
                  geo.STRATEGY_VORONOI):
            self.assertGreater(len(self.make(s).ribs), 5, s)

    def test_grid_aligns_to_longest_edge(self):
        tilted = [(math.cos(0.3) * x - math.sin(0.3) * y, math.sin(0.3) * x + math.cos(0.3) * y)
                  for x, y in PLATE]
        p = geo.PocketPlanner([[tilted]], 0.4, 0.3, 0.2, geo.STRATEGY_ORTHOGRID, 3.0)
        self.assertAlmostEqual(p.base_angle % (math.pi / 2), 0.3, places=6)

    def test_voronoi_seed_changes_pattern(self):
        a = self.make(geo.STRATEGY_VORONOI, seed=1).ribs
        self.assertEqual(a, self.make(geo.STRATEGY_VORONOI, seed=1).ribs)
        self.assertNotEqual(a, self.make(geo.STRATEGY_VORONOI, seed=2).ribs)

    def test_honeycomb_has_no_duplicate_edges(self):
        ribs = self.make(geo.STRATEGY_HONEYCOMB).ribs
        mids = {(round((a[0] + b[0]) * 500), round((a[1] + b[1]) * 500)) for a, b in ribs}
        self.assertEqual(len(mids), len(ribs))

    def test_no_open_junctions(self):
        """Every rib junction in the pocket area must be closed (or bossed),
        otherwise the neighbouring cell leaks into the rib and stays solid."""
        for strategy in (geo.STRATEGY_STANDARD, geo.STRATEGY_ISOGRID, geo.STRATEGY_HONEYCOMB,
                         geo.STRATEGY_VORONOI):
            for seed in range(1, 8):
                for cell in (2.5, 3.0, 5.0):
                    p = geo.PocketPlanner([[PLATE] + HOLES], 0.4, 0.3, 0.2, strategy, cell,
                                          seed=seed)
                    ends = {}
                    for a, b in p.ribs:
                        for u, v in ((a, b), (b, a)):
                            ends.setdefault((round(u[0], 5), round(u[1], 5)), []).append(
                                math.atan2(v[1] - u[1], v[0] - u[0]))
                    for k, angs in ends.items():
                        if not p.in_material(k) or p.index.any_within(k, p.wall - p.boss_r):
                            continue
                        angs.sort()
                        gaps = [(angs[(i + 1) % len(angs)] - angs[i]) % (2 * math.pi)
                                for i in range(len(angs))]
                        if len(angs) == 1 or max(gaps) >= math.pi - 1e-6:
                            # sealed by a boss, or ends inside another rib (T-junction)
                            h = p.rib / 2.0
                            corners = [(k[0] + sg * -math.sin(a) * h, k[1] + sg * math.cos(a) * h)
                                       for a in angs for sg in (1, -1)]
                            others = [r for r in p.ribs if min(geo.dist(r[0], k),
                                                               geo.dist(r[1], k)) > 1e-4]
                            covered = all(any(geo.dist_point_strip(c, a, b) < h for a, b in others)
                                          for c in corners)
                            self.assertTrue(covered or any(geo.dist(k, b) < 1e-4 for b in p.bosses),
                                            '%s seed %d cell %s: open junction at %r'
                                            % (strategy, seed, cell, k))

    def test_cell_smaller_than_rib_gives_no_ribs(self):
        p = geo.PocketPlanner([[PLATE]], 0.4, 0.3, 0.2, geo.STRATEGY_ISOGRID, 0.2)
        self.assertEqual(p.ribs, [])


# A bigger plate with a bolt pattern and two bores: the layout where users saw
# hole rings floating in the middle of Voronoi pockets.
BIG_PLATE = [rect(0, 0, 40, 20)] +     [circle(x, y, 0.25) for x in (2, 10, 20, 30, 38) for y in (2, 18)] +     [circle(14, 10, 1.1), circle(27, 9, 0.8), circle(20, 10, 0.25), circle(6, 10, 0.25),
     circle(34, 12, 0.25)]


class SymmetryTests(unittest.TestCase):
    """PLATE + HOLES is mirror-symmetric about x = 10."""

    @staticmethod
    def mirror_share(planner, tol=0.02):
        """Share of ribs that have a mirror-image rib (about x = 10)."""
        def close(r, q):
            (a, b), (c, d) = r, q
            return ((geo.dist(a, c) < tol and geo.dist(b, d) < tol)
                    or (geo.dist(a, d) < tol and geo.dist(b, c) < tol))
        ribs = planner.ribs
        hits = sum(1 for a, b in ribs
                   if any(close(((20 - a[0], a[1]), (20 - b[0], b[1])), q) for q in ribs))
        return hits / float(len(ribs))

    def test_symmetric_by_default_and_off_centre_when_asked(self):
        for strategy in (geo.STRATEGY_ORTHOGRID, geo.STRATEGY_ISOGRID, geo.STRATEGY_HONEYCOMB):
            args = ([[PLATE] + HOLES], 0.4, 0.3, 0.16, strategy, 3.0)
            self.assertGreater(self.mirror_share(geo.PocketPlanner(*args)), 0.85, strategy)
            for seed in (1, 2, 3):
                p = geo.PocketPlanner(*args, seed=seed, symmetric=False)
                self.assertLess(self.mirror_share(p), 0.6, (strategy, seed))
                self.assertTrue(p.ribs)

    def test_offsets_differ_by_seed(self):
        self.assertNotEqual(geo._pattern_shift(1), geo._pattern_shift(2))
        for seed in range(50):
            for f in geo._pattern_shift(seed):
                self.assertTrue(0.1 < f < 0.4 or 0.6 < f < 0.9, f)


@unittest.skipIf(raster_check is None, 'numpy/scipy/matplotlib not installed')
class ConnectivityTests(unittest.TestCase):
    """Physical check: rasterise what would be cut and make sure every piece of
    the plate is still attached to the outer wall (nothing falls out)."""

    def assert_connected(self, layers, strategy, cell, **kw):
        p = geo.PocketPlanner(layers, 0.4, 0.3, 0.16, strategy, cell, **kw)
        floating = raster_check.simulate(p, layers, px=0.075).floating_pieces(min_pixels=6)
        self.assertEqual(floating, [], '%s %r: floating pieces at %r' % (strategy, kw, floating))
        return p

    def test_no_floating_holes_any_pattern(self):
        for s in (geo.STRATEGY_STANDARD, geo.STRATEGY_TRUSS, geo.STRATEGY_ISOGRID,
                  geo.STRATEGY_ORTHOGRID, geo.STRATEGY_HONEYCOMB, geo.STRATEGY_OPEN):
            self.assert_connected([BIG_PLATE], s, 5.0)
        for seed in (1, 2, 3):
            self.assert_connected([BIG_PLATE], geo.STRATEGY_VORONOI, 5.0, seed=seed)

    def test_hidden_hole_is_connected_too(self):
        layers = [[rect(0, 0, 30, 15)], [rect(0, 0, 30, 15), circle(15, 7.5, 0.5)]]
        p = self.assert_connected(layers, geo.STRATEGY_VORONOI, 6.0, seed=4)
        hole = [i for i, h in enumerate(p.is_hole) if h][0]
        self.assertTrue(p._spread_ok(p.hole_connections(hole)))

    def test_every_hole_held_from_two_sides(self):
        for s in (geo.STRATEGY_VORONOI, geo.STRATEGY_HONEYCOMB, geo.STRATEGY_OPEN):
            p = geo.PocketPlanner([BIG_PLATE], 0.4, 0.3, 0.16, s, 5.0, seed=1)
            for i, hole in enumerate(p.is_hole):
                if hole:
                    self.assertTrue(p._spread_ok(p.hole_connections(i)), '%s hole %d' % (s, i))


class VoidLayerAndClipTests(unittest.TestCase):
    def test_void_layer_blocks_pockets_above_it(self):
        # Something solid continues below the plate in this footprint (e.g. a
        # flange or a thicker rim): through pockets must stay away from it.
        below = [rect(14, 0, 16, 10)]
        p = geo.PocketPlanner([[PLATE]], 0.4, 0.3, 0.2, geo.STRATEGY_OPEN, void_layers=[below])
        self.assertFalse(p.in_material((15, 5)))
        self.assertTrue(p.is_hole[-1])
        self.assertFalse(p.classify(segs_of(rect(0.4, 0.4, 19.6, 9.6))).is_pocket)
        self.assertTrue(p.classify(segs_of(rect(0.4, 0.4, 13.6, 9.6))).is_pocket)

    def test_pattern_ribs_are_clipped_to_the_plate(self):
        for s in (geo.STRATEGY_ISOGRID, geo.STRATEGY_ORTHOGRID, geo.STRATEGY_VORONOI):
            p = geo.PocketPlanner([[PLATE] + HOLES], 0.4, 0.3, 0.2, s, 3.0)
            margin = p.wall + 3 * p.rib + 1e-6
            for a, b in p.ribs:
                for q in (a, b):
                    self.assertTrue(-margin <= q[0] <= 20 + margin and -margin <= q[1] <= 10 + margin,
                                    '%s rib end %r far outside the plate' % (s, q))


# Holes placed to make weak joints: rings exactly tangent, overlapping by a
# hair, and a ring that only just touches the edge band - the "connected by a
# tangent" cases testers reported.
TRICKY = [rect(0, 0, 40, 20)] +     [circle(x, y, 0.25) for x in (2, 10, 20, 30, 38) for y in (2, 18)] +     [circle(14, 10, 1.1), circle(27, 9, 0.8), circle(20, 10, 0.25), circle(6, 10, 0.25),
     circle(34, 12, 0.25), circle(8, 5, 0.25), circle(9.3, 5, 0.25), circle(25, 1.0, 0.25),
     circle(31.5, 9.0, 0.3), circle(32.85, 9.0, 0.3)]


@unittest.skipIf(raster_check is None, 'numpy/scipy/matplotlib not installed')
class StrongConnectionTests(unittest.TestCase):
    """Physical checks on the rasterised cut plate."""

    def holes(self, p):
        return [(p.circles[i][0], p.circles[i][1] + p.loop_wall[i])
                for i in sorted(p.circles) if p.is_hole[i]]

    def test_every_hole_has_two_strong_connections(self):
        # Cutting away any single 60-degree wedge of material around a hole
        # must leave it attached through material at least ~a rib thick.
        for s in (geo.STRATEGY_STANDARD, geo.STRATEGY_TRUSS, geo.STRATEGY_ISOGRID,
                  geo.STRATEGY_ORTHOGRID, geo.STRATEGY_HONEYCOMB, geo.STRATEGY_VORONOI,
                  geo.STRATEGY_OPEN):
            p = geo.PocketPlanner([TRICKY], 0.4, 0.3, 0.16, s, 5.0, seed=1, min_pocket=0.5)
            r = raster_check.simulate(p, [TRICKY], px=0.05)
            rho = 0.4 * min(p.rib, p.wall)  # thinner of rib / hole wall
            self.assertEqual(r.single_connection_holes(self.holes(p), rho, 1.5 * p.rib), [], s)
            self.assertEqual(r.weakly_attached_pieces(rho), [], s)

    def test_tangent_rings_are_bridged_solid(self):
        layers = [[rect(0, 0, 20, 12), circle(8, 6, 0.25), circle(9.3, 6, 0.25)]]
        p = geo.PocketPlanner(layers, 0.4, 0.3, 0.16, geo.STRATEGY_VORONOI, 4.0, seed=2)
        a, b = sorted(i for i in p.circles)
        self.assertTrue(any(set(q['links']) == {a, b} for q in p.patches))
        r = raster_check.simulate(p, layers, px=0.03)
        near_touch = np.hypot(r.X - 8.65, r.Y - 6.0) < p._pinch_gap()
        self.assertFalse((r.pocket & near_touch).any(), 'pocket left in the tangent pinch')


class EdgeBiasTests(unittest.TestCase):
    def test_edge_margin_is_separate_from_hole_wall(self):
        p = geo.PocketPlanner([[PLATE, circle(10, 5, 0.5)]], 0.4, 0.3, 0.2, geo.STRATEGY_OPEN,
                              edge_wall=1.0, connect_islands=False)
        self.assertEqual(p.loop_wall, [1.0, 0.4])
        self.assertEqual(p.classify(segs_of(rect(0.6, 0.6, 5, 9))).reason, 'unsafe')
        self.assertTrue(p.classify(segs_of(rect(1.0, 1.0, 5, 9))).is_pocket)
        # 0.45 from the hole edge is fine with a 0.4 hole wall
        self.assertTrue(p.classify(segs_of(rect(10.95, 3, 15, 7))).is_pocket)

    def test_small_partial_cells_on_the_edge_stay_solid(self):
        p = geo.PocketPlanner([[PLATE]], 0.4, 0.3, 0.16, geo.STRATEGY_ORTHOGRID, 3.0,
                              edge_cell_frac=0.4, connect_islands=False)
        # grid lines run through the plate centre every 3 cm (x = 1, 4, 7...,
        # y = 2, 5, 8); these regions sit between them
        small_on_edge = segs_of(rect(0.4, 2.15, 0.85, 4.85))  # 1.2 cm2 < 40% of 9 cm2
        small_inside = segs_of(rect(4.15, 2.15, 5.0, 4.85))
        self.assertEqual(p.classify(small_on_edge).reason, 'partial edge cell')
        self.assertTrue(p.classify(small_inside).is_pocket)
        p0 = geo.PocketPlanner([[PLATE]], 0.4, 0.3, 0.16, geo.STRATEGY_ORTHOGRID, 3.0,
                               edge_cell_frac=0.0, connect_islands=False)
        self.assertTrue(p0.classify(small_on_edge).is_pocket)

    @unittest.skipIf(raster_check is None, 'numpy/scipy/matplotlib not installed')
    def test_voronoi_edge_cells_are_not_the_biggest(self):
        # The released version let the cells along the edge balloon, so the
        # biggest pockets hugged the edge. Now they should be smaller than the
        # ones in the middle.
        layers = [[rect(0, 0, 30, 18)]]
        for seed in (1, 2, 3):
            p = geo.PocketPlanner(layers, 0.4, 0.3, 0.16, geo.STRATEGY_VORONOI, 4.0, seed=seed,
                                  edge_wall=0.6)
            edge, inner = raster_check.simulate(p, layers, px=0.06).pocket_sizes(0.2)
            self.assertLess(np.mean(edge), np.mean(inner), 'seed %d' % seed)


# A plate like the ones testers used: corner bolt holes, two tight
# goBILDA-style rows of small holes, a bearing bore.
ROWS_PLATE = [rect(0, 0, 24, 12)] +     [circle(x, y, 0.2, 32) for x, y in ((1, 1), (23, 1), (1, 11), (23, 11), (12, 6))] +     [circle(5 + 0.8 * i, 8.5, 0.2, 32) for i in range(4)] +     [circle(16.5, 3 + 0.8 * i, 0.2, 32) for i in range(3)] + [circle(7, 3.5, 1.1, 64)]


class TidyConnectionTests(unittest.TestCase):
    """Testers saw "random connections that are not needed"."""

    def plan(self, strategy):
        return geo.PocketPlanner([ROWS_PLATE], 0.4, 0.3, 0.16, strategy, 4.0, seed=1, min_pocket=0.5)

    def test_hole_row_is_one_piece(self):
        p = self.plan(geo.STRATEGY_TRUSS)
        rows = [m for m in p._hole_clusters() if len(m) > 1]
        self.assertEqual(sorted(len(m) for m in rows), [3, 4])

    def test_no_rib_fan_from_hole_rows(self):
        # Each tight row sends ribs from one hole only, not from every hole.
        for s in (geo.STRATEGY_STANDARD, geo.STRATEGY_TRUSS):
            p = self.plan(s)
            for members in p._hole_clusters():
                if len(members) < 2:
                    continue
                centres = [p.circles[i][0] for i in members]
                used = set(k for k, c in enumerate(centres)
                           for a, b in p.ribs if geo.dist(a, c) < 1e-6 or geo.dist(b, c) < 1e-6)
                self.assertLessEqual(len(used), 1, '%s: ribs from %d holes of one row' % (s, len(used)))

    def test_few_connectors_and_none_on_corner_holes(self):
        corners = [(1, 1), (23, 1), (1, 11), (23, 11)]
        for s in (geo.STRATEGY_STANDARD, geo.STRATEGY_TRUSS, geo.STRATEGY_ISOGRID,
                  geo.STRATEGY_ORTHOGRID, geo.STRATEGY_HONEYCOMB, geo.STRATEGY_VORONOI):
            p = self.plan(s)
            self.assertLessEqual(len(p.connectors), 3, s)
            for a, b in p.connectors:
                for c in corners:
                    self.assertGreater(min(geo.dist(a, c), geo.dist(b, c)), 0.5,
                                       '%s: connector on corner hole %r' % (s, c))
            for i, hole in enumerate(p.is_hole):
                if hole:
                    self.assertTrue(p.hole_is_held(i), '%s hole %d' % (s, i))

    def test_grid_connectors_follow_the_pattern(self):
        for s in (geo.STRATEGY_ISOGRID, geo.STRATEGY_ORTHOGRID, geo.STRATEGY_HONEYCOMB):
            p = self.plan(s)
            dirs = p._pattern_dirs()
            for a, b in p.connectors:
                ang = math.atan2(b[1] - a[1], b[0] - a[0])
                off = min(abs((ang - d + math.pi) % (2 * math.pi) - math.pi) for d in dirs)
                self.assertLess(off, math.radians(1), '%s connector at an odd angle' % s)


if __name__ == '__main__':
    unittest.main()
