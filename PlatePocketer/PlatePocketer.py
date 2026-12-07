"""Plate Pocketer - a Fusion 360 add-in that lightens plates.

Select a plate (its top face, or the body), set the edge margin, hole wall and the
cutter/corner radius, and the add-in will:

  1. slice the solid at several depths so holes, counterbores, steps and
     side holes that don't break the selected face are found too,
  2. sketch keep-out curves: every outline offset inwards and every hole or
     cutout offset outwards by the hole wall,
  3. plan ribs in the chosen pattern (standard truss + infill, truss,
     isogrid, orthogrid, honeycomb, voronoi or none),
  4. pick the sketch profiles that are real pockets (clear of walls and ribs,
     big enough for the cutter) and cut them,
  5. fillet every internal pocket corner with the cutter radius (and
     optionally the pocket floor).

Copyright (C) 2026 Adit Sood. Made by FTC Team 26438 CROWN.
Licensed under the GNU GPL v3.0; see LICENSE.
"""
import math
import os
import time
import traceback

import adsk.core
import adsk.fusion

from . import pocket_geometry as geo

CMD_ID = 'platePocketerCmd'
CMD_NAME = 'Pocket Plate'
CMD_TOOLTIP = ('Automatically pocket a plate: leaves walls around the edge and holes, '
               'adds ribs between holes and fillets the pocket corners.')
PANEL_IDS = ('SolidModifyPanel',)

STROKE_TOL = 0.002  # cm, chord tolerance used to polygonise curves

_app = None
_ui = None
_handlers = []

_STRATEGIES = [
    ('Standard (truss + infill)', geo.STRATEGY_STANDARD),
    ('Truss (connect holes only)', geo.STRATEGY_TRUSS),
    ('Isogrid (triangles)', geo.STRATEGY_ISOGRID),
    ('Orthogrid (squares)', geo.STRATEGY_ORTHOGRID),
    ('Honeycomb (hexagons)', geo.STRATEGY_HONEYCOMB),
    ('Voronoi (organic)', geo.STRATEGY_VORONOI),
    ('Open (one pocket per area, no ribs)', geo.STRATEGY_OPEN),
]
_GRID_STRATEGIES = (geo.STRATEGY_ISOGRID, geo.STRATEGY_ORTHOGRID, geo.STRATEGY_HONEYCOMB)


# ---------------------------------------------------------------------------
# Add-in entry points
# ---------------------------------------------------------------------------
def run(context):
    global _app, _ui
    try:
        _app = adsk.core.Application.get()
        _ui = _app.userInterface
        cmd_def = _ui.commandDefinitions.itemById(CMD_ID)
        if not cmd_def:
            cmd_def = _ui.commandDefinitions.addButtonDefinition(
                CMD_ID, CMD_NAME, CMD_TOOLTIP,
                os.path.join(os.path.dirname(os.path.abspath(__file__)), 'resources', ''))
        on_created = _CommandCreatedHandler()
        cmd_def.commandCreated.add(on_created)
        _handlers.append(on_created)
        for pid in PANEL_IDS:
            panel = _ui.allToolbarPanels.itemById(pid)
            if panel and not panel.controls.itemById(CMD_ID):
                panel.controls.addCommand(cmd_def)
    except Exception:
        if _ui:
            _ui.messageBox('Plate Pocketer failed to start:\n{}'.format(traceback.format_exc()))


def stop(context):
    try:
        for pid in PANEL_IDS:
            panel = _ui.allToolbarPanels.itemById(pid)
            ctrl = panel.controls.itemById(CMD_ID) if panel else None
            if ctrl:
                ctrl.deleteMe()
        cmd_def = _ui.commandDefinitions.itemById(CMD_ID)
        if cmd_def:
            cmd_def.deleteMe()
        _handlers.clear()
    except Exception:
        if _ui:
            _ui.messageBox('Plate Pocketer failed to stop:\n{}'.format(traceback.format_exc()))


# ---------------------------------------------------------------------------
# Command UI
# ---------------------------------------------------------------------------
class _CommandCreatedHandler(adsk.core.CommandCreatedEventHandler):
    def notify(self, args):
        try:
            cmd = args.command
            design = adsk.fusion.Design.cast(_app.activeProduct)
            if not design:
                _ui.messageBox('Switch to the Design workspace to use Plate Pocketer.')
                return
            units = design.unitsManager.defaultLengthUnits
            inputs = cmd.commandInputs

            sel = inputs.addSelectionInput('plate', 'Plate',
                                           'Select the face to pocket from (or the plate body)')
            sel.addSelectionFilter('PlanarFaces')
            sel.addSelectionFilter('SolidBodies')
            sel.setSelectionLimits(1, 1)

            strat = inputs.addDropDownCommandInput(
                'strategy', 'Pattern', adsk.core.DropDownStyles.TextListDropDownStyle)
            for i, (label, _) in enumerate(_STRATEGIES):
                strat.listItems.add(label, i == 0, '')

            def value(id_, name, expr, tip):
                vi = inputs.addValueInput(id_, name, units, adsk.core.ValueInput.createByString(expr))
                vi.tooltip = tip
                return vi

            value('wall', 'Hole wall', '4 mm',
                  'Material left around every hole and cutout.')
            value('edge', 'Edge margin', '6 mm',
                  'Solid border left along the outside edge of the plate. A thicker '
                  'border keeps the pockets toward the middle of the plate.')
            value('rib', 'Rib width', '3 mm', 'Width of the ribs between pockets.')
            value('span', 'Cell size / max span', '50 mm',
                  'Standard: infill ribs keep pockets roughly this size. '
                  'Grids / Voronoi: the size of each cell.')
            angle = inputs.addValueInput('angle', 'Pattern rotation', 'deg',
                                         adsk.core.ValueInput.createByString('0 deg'))
            angle.tooltip = ('Grids are aligned to the longest straight edge of the plate; '
                             'this rotates them further.')
            angle.isVisible = False
            sym = inputs.addBoolValueInput('symmetric', 'Symmetric pattern', True, '', True)
            sym.tooltip = ('Centres the pattern on the plate, so a symmetric plate gets a '
                           'symmetric layout. Untick to move the pattern off-centre; change '
                           'the random seed to try other positions.')
            sym.isVisible = False  # grids only
            seed = inputs.addIntegerSpinnerCommandInput('seed', 'Random seed', 0, 99999, 1, 1)
            seed.tooltip = ('Change to get a different Voronoi pattern, or a different '
                            'off-centre position when the pattern is not symmetric.')
            seed.isVisible = False
            value('corner', 'Corner radius', '1.6 mm',
                  'Pocket corner fillet radius. Set to your end mill radius (or a bit more).')
            value('minPocket', 'Min pocket width', '5 mm',
                  'Regions narrower than this are left solid instead of becoming sliver pockets.')
            edge_cells = inputs.addIntegerSpinnerCommandInput(
                'edgeCells', 'Fill partial edge cells under (%)', 0, 100, 5, 40)
            edge_cells.tooltip = ('Grids only: where the plate edge cuts a grid cell, the leftover '
                                  'piece is left solid if it is smaller than this share of a full '
                                  'cell. Keeps the border clean. 0 = pocket every piece.')
            edge_cells.isVisible = False

            inputs.addBoolValueInput('through', 'Through pockets', True, '', True)
            floor = value('floor', 'Floor thickness', '1 mm',
                          'Material left at the bottom of blind pockets.')
            floor.isVisible = False
            ffil = value('floorFillet', 'Floor fillet', '0 mm',
                         'Fillet between pocket walls and floor (0 = none, ball/bull-nose cutters).')
            ffil.isVisible = False
            inputs.addBoolValueInput('preview', 'Live preview', True, '', False)
            # Kept at the top level: inputs inside a collapsible group made
            # Fusion grey out OK until the plate was selected twice.
            timing = inputs.addBoolValueInput('timing', 'Show timing details', True, '', False)
            timing.tooltip = ('Adds how long each step took to the summary at the end. '
                              'Useful for reporting a slow plate.')

            for handler, event in ((_ExecuteHandler(), cmd.execute),
                                   (_PreviewHandler(), cmd.executePreview),
                                   (_InputChangedHandler(), cmd.inputChanged),
                                   (_ValidateHandler(), cmd.validateInputs)):
                event.add(handler)
                _handlers.append(handler)
        except Exception:
            _ui.messageBox('Failed:\n{}'.format(traceback.format_exc()))


class _InputChangedHandler(adsk.core.InputChangedEventHandler):
    def notify(self, args):
        try:
            self._update(args.input.parentCommand.commandInputs)
        except Exception:
            pass  # visibility tweaks only; never block the dialog

    @staticmethod
    def _update(inputs):
        through = inputs.itemById('through').value
        inputs.itemById('floor').isVisible = not through
        inputs.itemById('floorFillet').isVisible = not through
        strategy = _read_strategy(inputs)
        # Open mode still needs a rib width for the connectors that tie holes
        # to the wall when pockets go through.
        inputs.itemById('rib').isVisible = strategy != geo.STRATEGY_OPEN or through
        inputs.itemById('span').isVisible = strategy not in (geo.STRATEGY_OPEN, geo.STRATEGY_TRUSS)
        inputs.itemById('angle').isVisible = strategy in _GRID_STRATEGIES
        inputs.itemById('edgeCells').isVisible = strategy in _GRID_STRATEGIES
        can_shift = strategy in _GRID_STRATEGIES
        symmetric = inputs.itemById('symmetric').value
        inputs.itemById('symmetric').isVisible = can_shift
        inputs.itemById('seed').isVisible = (strategy == geo.STRATEGY_VORONOI
                                             or (can_shift and not symmetric))


class _ValidateHandler(adsk.core.ValidateInputsEventHandler):
    def notify(self, args):
        inputs = args.inputs
        ok = inputs.itemById('plate').selectionCount == 1
        for id_ in ('wall', 'edge', 'corner'):
            vi = inputs.itemById(id_)
            ok = ok and vi.isValidExpression and vi.value > 0
        for id_ in ('rib', 'span', 'floor', 'floorFillet', 'minPocket'):
            vi = inputs.itemById(id_)
            ok = ok and vi.isValidExpression and vi.value >= 0
        ok = ok and inputs.itemById('angle').isValidExpression
        strategy = _read_strategy(inputs)
        if ok and (strategy != geo.STRATEGY_OPEN or inputs.itemById('through').value):
            ok = inputs.itemById('rib').value > 0
        if ok and strategy in _GRID_STRATEGIES + (geo.STRATEGY_VORONOI,):
            ok = inputs.itemById('span').value > inputs.itemById('rib').value
        args.areInputsValid = ok


class _PreviewHandler(adsk.core.CommandEventHandler):
    def notify(self, args):
        inputs = args.command.commandInputs
        if not inputs.itemById('preview').value:
            return
        try:
            pocket_plate(*_read_inputs(inputs))
            args.isValidResult = True
        except Exception:
            args.isValidResult = False


class _ExecuteHandler(adsk.core.CommandEventHandler):
    def notify(self, args):
        try:
            result = pocket_plate(*_read_inputs(args.command.commandInputs))
            _ui.messageBox(result.summary(), CMD_NAME)
        except PocketError as e:
            _ui.messageBox(str(e), CMD_NAME)
            args.executeFailed = True
        except Exception:
            _ui.messageBox('Plate Pocketer failed:\n{}'.format(traceback.format_exc()), CMD_NAME)
            args.executeFailed = True


def _read_strategy(inputs):
    item = inputs.itemById('strategy').selectedItem
    if item:
        for label, key in _STRATEGIES:
            if label == item.name:
                return key
    return geo.STRATEGY_STANDARD


def _read_inputs(inputs):
    entity = inputs.itemById('plate').selection(0).entity
    through = inputs.itemById('through').value
    params = {
        'strategy': _read_strategy(inputs),
        'wall': inputs.itemById('wall').value,
        'rib': inputs.itemById('rib').value,
        'span': inputs.itemById('span').value,
        'corner': inputs.itemById('corner').value,
        'angle_deg': math.degrees(inputs.itemById('angle').value),
        'seed': inputs.itemById('seed').value,
        'symmetric': inputs.itemById('symmetric').value,
        'min_pocket': inputs.itemById('minPocket').value,
        'edge': inputs.itemById('edge').value,
        'edge_cells': inputs.itemById('edgeCells').value / 100.0,
        'through': through,
        'floor': 0.0 if through else inputs.itemById('floor').value,
        'floor_fillet': 0.0 if through else inputs.itemById('floorFillet').value,
        'timing': inputs.itemById('timing').value,
    }
    return entity, params


# ---------------------------------------------------------------------------
# The pocketing operation
# ---------------------------------------------------------------------------
class PocketError(Exception):
    pass


class _Timer(object):
    """Wall-clock time of each step, for the summary."""

    def __init__(self):
        self.start = self._last = time.perf_counter()
        self.stages = []

    def lap(self, name, detail=''):
        now = time.perf_counter()
        self.stages.append((name, now - self._last, detail))
        self._last = now

    @property
    def total(self):
        return self._last - self.start


class PocketResult(object):
    def __init__(self):
        self.timer = _Timer()
        self.show_timing = False
        self.pockets = 0
        self.skipped = {}
        self.filleted = 0
        self.fillet_failed = 0   # Fusion refused the fillet
        self.fillet_no_fit = 0   # corner too tight for the radius, not tried
        self.connectors = 0
        self.bridges = 0
        self.mass_before = 0.0
        self.mass_after = 0.0
        self.warnings = []

    def summary(self):
        lines = ['Cut {} pocket(s).'.format(self.pockets)]
        if self.mass_before > 0:
            removed = 100.0 * (self.mass_before - self.mass_after) / self.mass_before
            lines.append('Removed {:.1f}% of the plate volume.'.format(removed))
        lines.append('Filleted {} pocket corner(s).'.format(self.filleted))
        if self.bridges:
            lines.append('Filled {} weak joint(s) (holes or ribs that only just touched) with '
                         'solid bridges.'.format(self.bridges))
        if self.connectors:
            lines.append('Added {} connector rib(s) so every hole has two strong connections and nothing floats.'.format(
                self.connectors))
        if self.fillet_no_fit:
            lines.append('WARNING: {} corner(s) are too tight for the corner radius and were '
                         'left sharp (a smaller Corner radius fillets more of '
                         'them).'.format(self.fillet_no_fit))
        if self.fillet_failed:
            lines.append('WARNING: Fusion could not fillet {} corner(s); they were left sharp '
                         'and can be filleted by hand.'.format(self.fillet_failed))
        small = self.skipped.get('too small for cutter', 0)
        if small:
            lines.append('{} region(s) were narrower than the min pocket width / cutter and '
                         'left solid.'.format(small))
        partial = self.skipped.get('partial edge cell', 0)
        if partial:
            lines.append('{} partial cell(s) along the edge were left solid.'.format(partial))
        unsafe = self.skipped.get('unsafe', 0)
        if unsafe:
            lines.append('{} region(s) were left solid because their outline came closer than '
                         'the edge margin, hole wall or rib width allows.'.format(unsafe))
        lines.extend('WARNING: ' + w for w in self.warnings)
        lines.append('')
        lines.append('Done in {:.1f} s.'.format(self.timer.total))
        if self.show_timing:
            for name, secs, detail in self.timer.stages:
                lines.append('  {}: {:.1f} s{}'.format(
                    name, secs, '  ({})'.format(detail) if detail else ''))
        return '\n'.join(lines)


def _pick_face(entity):
    face = adsk.fusion.BRepFace.cast(entity)
    if face:
        return face
    body = adsk.fusion.BRepBody.cast(entity)
    best, best_key = None, None
    for f in body.faces:
        if f.geometry.surfaceType != adsk.core.SurfaceTypes.PlaneSurfaceType:
            continue
        ok, n = f.evaluator.getNormalAtPoint(f.pointOnFace)
        key = (round(f.area, 6), n.z)
        if best_key is None or key > best_key:
            best, best_key = f, key
    if not best:
        raise PocketError('The selected body has no planar faces.')
    return best


def _face_normal(face):
    ok, n = face.evaluator.getNormalAtPoint(face.pointOnFace)
    n.normalize()
    return n


def _plate_bottom(face, normal):
    """Find the plate's bottom: of all flat faces facing the opposite way, the
    depth with the most total area wins (so the floor of a blind hole drilled
    from below, or the end of a bracket leg, isn't mistaken for the bottom).
    Returns (thickness, largest bottom face at that depth) or (None, None)."""
    origin = face.pointOnFace
    by_depth = {}
    for f in face.body.faces:
        if f == face or f.geometry.surfaceType != adsk.core.SurfaceTypes.PlaneSurfaceType:
            continue
        if _face_normal(f).dotProduct(normal) > -0.9999:
            continue
        d = -origin.vectorTo(f.pointOnFace).dotProduct(normal)
        if d <= 1e-6:
            continue
        key = round(d, 4)
        area, best_face, _ = by_depth.get(key, (0.0, None, d))
        if best_face is None or f.area > best_face.area:
            best_face = f
        by_depth[key] = (area + f.area, best_face, d)
    if not by_depth:
        return None, None
    area, bottom, d = max(by_depth.values(), key=lambda v: v[0])
    return d, bottom


def _curve_points(curve3d):
    ev = curve3d.evaluator
    ok, s, e = ev.getParameterExtents()
    ok, pts = ev.getStrokes(s, e, STROKE_TOL)
    return [(p.x, p.y) for p in pts]


def pocket_plate(entity, params):
    design = adsk.fusion.Design.cast(_app.activeProduct)
    face = _pick_face(entity)
    if face.assemblyContext:
        face = face.nativeObject
    body = face.body
    comp = body.parentComponent
    feats = comp.features
    result = PocketResult()
    result.show_timing = params.get('timing', False)
    timer = result.timer
    result.mass_before = body.volume

    is_parametric = design.designType == adsk.fusion.DesignTypes.ParametricDesignType
    timeline = design.timeline if is_parametric else None
    start_marker = timeline.markerPosition if timeline else 0

    wall, corner = params['wall'], params['corner']
    normal = _face_normal(face)

    # --- depth -------------------------------------------------------------
    depth = None
    thickness, bottom_face = _plate_bottom(face, normal)
    if not params['through']:
        if thickness is None:
            raise PocketError('Could not find the opposite face of the plate to measure its '
                              'thickness. Use through pockets instead.')
        depth = thickness - params['floor']
        if depth <= 1e-4:
            raise PocketError('Floor thickness is not less than the plate thickness.')

    # --- sketch with the plate boundary -------------------------------------
    sketch = comp.sketches.addWithoutEdges(face)
    sketch.name = 'Pocket Layout'
    model_to_sketch = sketch.transform.copy()
    model_to_sketch.invert()

    # Layer 0 is the selected face itself...
    face_layer = []
    for loop in face.loops:
        curves = []
        for edge in loop.edges:
            for ent in sketch.project(edge):
                c = adsk.fusion.SketchCurve.cast(ent)
                if c:
                    curves.append(c)
        poly = geo.chain_curves([_curve_points(c.geometry) for c in curves])
        if len(poly) >= 3:
            face_layer.append({'poly': poly, 'curves': curves, 'geoms': None})
    if not face_layer:
        raise PocketError('Could not read the outline of the selected face.')
    timer.lap('Reading the plate')
    # ...the rest are sections through the solid, so holes from the other
    # side, counterbores, steps and side holes are kept clear as well. A
    # plain flat plate with straight-through holes looks the same at every
    # depth, so it doesn't need slicing.
    if _is_simple_plate(body, face, normal, thickness):
        slices, void_slices = [], []
        timer.lap('Slicing the plate', 'not needed, simple flat plate')
    else:
        slices, void_slices = _slice_layers(body, face, normal, model_to_sketch, thickness,
                                            params['through'])
        timer.lap('Slicing the plate', '{} slices'.format(len(slices) + len(void_slices)))
    layers = [face_layer] + slices
    all_layers = layers + void_slices  # planner.sources index into this

    # Through pockets must never leave a ring or rib floating (it would fall
    # out); with a floor, Open mode may leave bosses standing on the floor.
    connect = params['through'] or params['strategy'] != geo.STRATEGY_OPEN
    planner = geo.PocketPlanner([[e['poly'] for e in layer] for layer in layers],
                                wall, params['rib'], corner, params['strategy'], params['span'],
                                params['angle_deg'], params['seed'], params['min_pocket'],
                                connect_islands=connect,
                                void_layers=[[e['poly'] for e in layer] for layer in void_slices],
                                edge_wall=params['edge'], edge_cell_frac=params['edge_cells'],
                                symmetric=params['symmetric'])
    result.bridges = len(planner.patches)
    result.connectors = len(planner.connectors)
    timer.lap('Planning the layout', '{} ribs'.format(len(planner.ribs)))

    # --- keep-out curves ----------------------------------------------------
    # Fusion re-solves the sketch after every curve unless this is deferred;
    # it is switched back on once everything is drawn.
    sketch.isComputeDeferred = True
    circles = sketch.sketchCurves.sketchCircles
    for i, poly in enumerate(planner.loops):
        if i in planner.circles:
            (cx, cy), r = planner.circles[i]
            circles.addByCenterRadius(adsk.core.Point3D.create(cx, cy, 0), r + planner.loop_wall[i])
            continue
        li, ei = planner.sources[i]
        entry = all_layers[li][ei]
        curves = entry['curves'] or _add_geometry(sketch, entry['geoms'])
        if not curves or not _offset_loop(sketch, curves, poly, planner.is_hole[i],
                                          planner.loop_wall[i]):
            result.warnings.append(
                'Could not offset one of the plate {}; pockets next to it were skipped.'.format(
                    'cutouts' if planner.is_hole[i] else 'outlines'))

    # --- ribs ---------------------------------------------------------------
    lines = sketch.sketchCurves.sketchLines
    half = params['rib'] / 2.0
    for a, b in planner.ribs:
        L = geo.dist(a, b)
        nx, ny = -(b[1] - a[1]) / L * half, (b[0] - a[0]) / L * half
        for s in (1.0, -1.0):
            lines.addByTwoPoints(adsk.core.Point3D.create(a[0] + s * nx, a[1] + s * ny, 0),
                                 adsk.core.Point3D.create(b[0] + s * nx, b[1] + s * ny, 0))
    for patch in planner.patches:  # solid bridges across weak joints
        poly = patch['poly']
        for k in patch.get('draw', range(len(poly))):
            a, b = poly[k], poly[(k + 1) % len(poly)]
            lines.addByTwoPoints(adsk.core.Point3D.create(a[0], a[1], 0),
                                 adsk.core.Point3D.create(b[0], b[1], 0))
    for c in planner.bosses:
        circles.addByCenterRadius(adsk.core.Point3D.create(c[0], c[1], 0), planner.boss_r)
    sketch.isComputeDeferred = False
    timer.lap('Drawing the sketch', '{} curves'.format(sketch.sketchCurves.count))

    # --- choose pocket profiles --------------------------------------------
    to_sketch = _profile_space_converter(sketch)
    pocket_profiles = adsk.core.ObjectCollection.create()
    profiles = sketch.profiles
    for prof in profiles:
        segs = []
        for ploop in prof.profileLoops:
            for pc in ploop.profileCurves:
                segs.extend(geo.polyline_segments(to_sketch(_curve_points(pc.geometry), pc)))
        c = planner.classify(segs)
        if c.is_pocket:
            pocket_profiles.add(prof)
        else:
            result.skipped[c.reason] = result.skipped.get(c.reason, 0) + 1
    timer.lap('Choosing pockets', '{} regions checked'.format(profiles.count))
    if pocket_profiles.count == 0:
        sketch.deleteMe()
        raise PocketError('No pockets fit with these settings. Try a smaller edge margin, hole wall, '
                          'rib width or corner radius.')

    # --- cut ----------------------------------------------------------------
    sk_normal = sketch.xDirection.crossProduct(sketch.yDirection)
    into_plate = (adsk.fusion.ExtentDirections.NegativeExtentDirection
                  if sk_normal.dotProduct(normal) > 0
                  else adsk.fusion.ExtentDirections.PositiveExtentDirection)
    # Through pockets stop at the plate's bottom face rather than going
    # "through all", so they can't bite into anything further down the body.
    if depth is not None:
        extents = [lambda: adsk.fusion.DistanceExtentDefinition.create(
            adsk.core.ValueInput.createByReal(depth))]
    elif thickness is not None:
        extents = [lambda: adsk.fusion.ToEntityExtentDefinition.create(bottom_face, False),
                   lambda: adsk.fusion.DistanceExtentDefinition.create(
                       adsk.core.ValueInput.createByReal(thickness)),
                   adsk.fusion.ThroughAllExtentDefinition.create]
    else:
        extents = [adsk.fusion.ThroughAllExtentDefinition.create]
    ext, last_error = None, None
    for make_extent in extents:
        try:
            ext_in = feats.extrudeFeatures.createInput(
                pocket_profiles, adsk.fusion.FeatureOperations.CutFeatureOperation)
            ext_in.setOneSideExtent(make_extent(), into_plate)
            ext_in.participantBodies = [body]
            ext = feats.extrudeFeatures.add(ext_in)
            break
        except Exception as e:
            last_error = e
    if ext is None:
        raise last_error
    ext.name = 'Plate Pockets'
    result.pockets = pocket_profiles.count
    sketch.isVisible = False

    if ext.bodies.count:
        body = ext.bodies.item(0)
    timer.lap('Cutting')

    # --- corner fillets -----------------------------------------------------
    floor_tokens = [f.entityToken for f in ext.endFaces] if depth is not None else []
    corner_edges = _pocket_corner_edges(ext, body, normal, corner)
    # Corners whose fillet clearly can't fit are left out up front, and ones
    # that might clash with a neighbour are done last, so the big batch of
    # normal corners succeeds as one fillet instead of failing and being
    # retried piece by piece.
    sure, unsure, no_fit = _sort_corners(corner_edges, normal, corner)
    stats = {'attempts': 0}
    # Tokens are taken now: the first fillet changes the body.
    sure_tokens = [e.entityToken for e in sure]
    unsure_tokens = [e.entityToken for e in unsure]
    ok_a, fail_a = _fillet_edges(design, feats, sure_tokens, corner, stats=stats)
    ok_b, fail_b = _fillet_edges(design, feats, unsure_tokens, corner, stats=stats)
    result.filleted = ok_a + ok_b
    result.fillet_failed = fail_a + fail_b
    result.fillet_no_fit = len(no_fit)
    timer.lap('Corner fillets', '{} corners, {} fillet attempt(s)'.format(
        len(corner_edges), stats['attempts']))

    # --- floor fillet -------------------------------------------------------
    if params['floor_fillet'] > 0 and floor_tokens:
        tokens = []
        for t in floor_tokens:
            for f in design.findEntityByToken(t):
                f = adsk.fusion.BRepFace.cast(f)
                if f:
                    tokens.extend(e.entityToken for e in f.edges)
        _, ffail = _fillet_edges(design, feats, tokens, params['floor_fillet'], tangent_chain=True)
        if ffail:
            result.warnings.append('{} floor edge(s) could not be filleted.'.format(ffail))
        timer.lap('Floor fillets')

    result.mass_after = body.volume if body.isValid else result.mass_before

    # --- group the timeline -------------------------------------------------
    if timeline:
        end = timeline.markerPosition - 1
        if end > start_marker:
            try:
                group = timeline.timelineGroups.add(start_marker, end)
                group.name = 'Plate Pockets'
            except Exception:
                pass
    return result


def _profile_space_converter(sketch):
    """ProfileCurve geometry should already be in sketch space; verify once and
    fall back to converting from model space if it is not."""
    state = {}

    def convert(points, pc):
        if 'model' not in state:
            ref = geo.polyline_segments(_curve_points(pc.sketchEntity.geometry))
            p0 = points[0]
            gap = min((geo.dist_point_seg(p0, a, b) for a, b in ref), default=0.0)
            state['model'] = gap > 1e-3
        if not state['model']:
            return points
        geom = pc.geometry
        ev = geom.evaluator
        ok, s, e = ev.getParameterExtents()
        ok, pts3 = ev.getStrokes(s, e, STROKE_TOL)
        out = []
        for p in pts3:
            q = sketch.modelToSketchSpace(p)
            out.append((q.x, q.y))
        return out

    return convert


def _is_simple_plate(body, face, normal, thickness):
    """True when the body is a plain extrusion straight down from the selected
    face: every face is either flat and parallel to it at the top or bottom,
    a flat wall square to it, or a cylinder (hole) running straight through.
    Every slice of such a plate matches the selected face, so slicing adds
    nothing. Countersinks, counterbores, steps, chamfers, edge fillets or side
    holes all make it non-simple, and the full slicing is used."""
    if thickness is None:
        return False
    origin = face.pointOnFace
    tol = 1e-4
    for f in body.faces:
        geom = f.geometry
        st = geom.surfaceType
        if st == adsk.core.SurfaceTypes.PlaneSurfaceType:
            d = _face_normal(f).dotProduct(normal)
            if abs(d) > 1.0 - 1e-6:
                h = -origin.vectorTo(f.pointOnFace).dotProduct(normal)
                if abs(h) > tol and abs(h - thickness) > tol:
                    return False
            elif abs(d) > 1e-6:
                return False
        elif st == adsk.core.SurfaceTypes.CylinderSurfaceType:
            axis = adsk.core.Cylinder.cast(geom).axis
            axis.normalize()
            if abs(axis.dotProduct(normal)) < 1.0 - 1e-6:
                return False
        else:
            return False
    return True


def _slice_layers(body, face, normal, model_to_sketch, plate_thickness, through):
    """Cut the body with planes parallel to the selected face.

    Returns (layers, void_layers), each a list of layers of loops in sketch
    space. Layers are taken through the plate: just inside the top and bottom,
    just above/below every parallel face (counterbore floors, steps...) and at
    a few evenly spaced depths. For through pockets there is also one void
    layer just past the bottom face: anything solid there (a flange, a thicker
    rim) must be kept clear because the cut would run into it.
    """
    origin = face.pointOnFace
    thickness = plate_thickness
    if thickness is None:  # no flat bottom: fall back to the body's full depth
        probe_pts = [v.geometry for v in body.vertices] + [f.pointOnFace for f in body.faces]
        thickness = max([-origin.vectorTo(p).dotProduct(normal) for p in probe_pts] + [0.0])
    if thickness < 1e-4:
        return [], []
    eps = min(0.005, thickness * 0.02)
    heights = {eps, thickness - eps}
    heights.update(thickness * k / 5.0 for k in range(1, 5))
    for f in body.faces:
        if f.geometry.surfaceType != adsk.core.SurfaceTypes.PlaneSurfaceType:
            continue
        if abs(_face_normal(f).dotProduct(normal)) < 0.9999:
            continue
        h = -origin.vectorTo(f.pointOnFace).dotProduct(normal)
        for hh in (h - eps, h + eps):
            if eps <= hh <= thickness - eps:
                heights.add(hh)
    heights = sorted({round(h, 4) for h in heights})

    tbm = adsk.fusion.TemporaryBRepManager.get()

    def section_at(h):
        o = origin.copy()
        v = normal.copy()
        v.scaleBy(-h)
        o.translateBy(v)
        try:
            section = tbm.planeIntersection(body, adsk.core.Plane.create(o, normal))
        except Exception:
            return []
        if not section:
            return []
        geoms, polys = [], []
        for e in section.edges:
            g = e.geometry
            g.transformBy(model_to_sketch)
            pts = _curve_points(g)
            if len(pts) >= 2:
                geoms.append(g)
                polys.append(pts)
        return [{'poly': poly, 'curves': None, 'geoms': [geoms[i] for i in idx]}
                for idx, poly in geo.group_loops(polys)]

    layers = [l for l in (section_at(h) for h in heights) if l]
    void_layers = []
    if through and plate_thickness is not None:
        below = section_at(plate_thickness + eps)
        if below:
            void_layers.append(below)
    return layers, void_layers


def _flat(p):
    return adsk.core.Point3D.create(p.x, p.y, 0)


def _add_geometry(sketch, geoms):
    """Add section curves (already in sketch space, but at the slice depth)
    to the sketch, flattened onto the sketch plane."""
    sc = sketch.sketchCurves
    out = []
    for g in geoms or []:
        try:
            line = adsk.core.Line3D.cast(g)
            arc = adsk.core.Arc3D.cast(g)
            circ = adsk.core.Circle3D.cast(g)
            if line:
                out.append(sc.sketchLines.addByTwoPoints(_flat(line.startPoint), _flat(line.endPoint)))
            elif arc:
                ok, s, e = arc.evaluator.getParameterExtents()
                ok, mid = arc.evaluator.getPointAtParameter((s + e) / 2.0)
                out.append(sc.sketchArcs.addByThreePoints(
                    _flat(arc.startPoint), _flat(mid), _flat(arc.endPoint)))
            elif circ:
                out.append(sc.sketchCircles.addByCenterRadius(_flat(circ.center), circ.radius))
            else:
                nurbs = adsk.core.NurbsCurve3D.cast(g) or g.asNurbsCurve
                ok, s, e = nurbs.evaluator.getParameterExtents()
                ok, p = nurbs.evaluator.getPointAtParameter(s)
                m = adsk.core.Matrix3D.create()
                m.translation = adsk.core.Vector3D.create(0, 0, -p.z)
                nurbs.transformBy(m)
                out.append(sc.sketchFixedSplines.addByNurbsCurve(nurbs))
        except Exception:
            pass
    return out


def _offset_loop(sketch, curves, poly, is_hole, wall):
    """Offset a loop by ``wall`` towards the material (inwards for an outline,
    outwards for a hole). Returns True if a valid offset was created."""
    coll = adsk.core.ObjectCollection.create()
    for c in curves:
        coll.add(c)
    segs = geo.loop_segments(poly)
    a, b = poly[0], poly[1]
    L = geo.dist(a, b) or 1.0
    mid = ((a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0)
    nx, ny = -(b[1] - a[1]) / L, (b[0] - a[0]) / L
    step = min(wall * 0.25, L * 0.25)
    cands = [(mid[0] + nx * step, mid[1] + ny * step), (mid[0] - nx * step, mid[1] - ny * step)]
    cands.sort(key=lambda p: 0 if geo.point_in_segments(p, segs) != is_hole else 1)
    if _try_offset(sketch, coll, cands, segs, is_hole, wall):
        return True
    if sketch.isComputeDeferred:
        # Offsets normally work with the sketch compute deferred; if this one
        # didn't, redo it the slow way rather than lose the wall.
        sketch.isComputeDeferred = False
        return _try_offset(sketch, coll, cands, segs, is_hole, wall)
    return False


def _try_offset(sketch, coll, cands, segs, is_hole, wall):
    for p in cands:
        try:
            created = sketch.offset(coll, adsk.core.Point3D.create(p[0], p[1], 0), wall)
        except Exception:
            continue
        if created and created.count and _offset_valid(created, segs, is_hole, wall):
            return True
        for i in range(created.count if created else 0):
            try:
                created.item(i).deleteMe()
            except Exception:
                pass
    return False


def _offset_valid(created, segs, is_hole, wall):
    """The offset must sit on the material side of its own loop, ``wall`` away."""
    for i in range(created.count):
        c = adsk.fusion.SketchCurve.cast(created.item(i))
        if not c:
            continue
        pts = _curve_points(c.geometry)
        p = pts[len(pts) // 2]
        if geo.point_in_segments(p, segs) == is_hole:
            return False
        d = min(geo.dist_point_seg(p, a, b) for a, b in segs)
        return abs(d - wall) < max(0.05 * wall, 0.01)
    return False


def _pocket_corner_edges(ext, body, normal, radius):
    """Vertical, concave (internal) edges of the cut - the corners a round
    cutter can't make sharp."""
    edges, seen = [], set()
    eps = min(0.002, radius * 0.1)
    for f in ext.sideFaces:
        for e in f.edges:
            if e.tempId in seen:
                continue
            seen.add(e.tempId)
            line = adsk.core.Line3D.cast(e.geometry)
            if not line or e.faces.count != 2:
                continue
            d = line.startPoint.vectorTo(line.endPoint)
            if d.length < 1e-6:
                continue
            d.normalize()
            if abs(d.dotProduct(normal)) < 0.999:
                continue
            mid = adsk.core.Point3D.create((line.startPoint.x + line.endPoint.x) / 2.0,
                                           (line.startPoint.y + line.endPoint.y) / 2.0,
                                           (line.startPoint.z + line.endPoint.z) / 2.0)
            f1, f2 = e.faces.item(0), e.faces.item(1)
            ok1, n1 = f1.evaluator.getNormalAtPoint(mid)
            ok2, n2 = f2.evaluator.getNormalAtPoint(mid)
            if not (ok1 and ok2):
                continue
            if n1.angleTo(n2) < math.radians(1.0):
                continue  # tangent edge, nothing to fillet
            probe = adsk.core.Vector3D.create(n1.x - n2.x, n1.y - n2.y, n1.z - n2.z)
            probe.normalize()
            probe.scaleBy(eps)
            p = mid.copy()
            p.translateBy(probe)
            if body.pointContainment(p) == adsk.fusion.PointContainment.PointInsidePointContainment:
                edges.append(e)
    return edges


def _add_fillet(feats, edges, radius, tangent_chain):
    fi = feats.filletFeatures.createInput()
    coll = adsk.core.ObjectCollection.create()
    for e in edges:
        coll.add(e)
    rad = adsk.core.ValueInput.createByReal(radius)
    try:
        fi.edgeSetInputs.addConstantRadiusEdgeSet(coll, rad, tangent_chain)
    except AttributeError:  # older API
        fi.addConstantRadiusEdgeSet(coll, rad, tangent_chain)
    fi.isRollingBallCorner = True
    return feats.filletFeatures.add(fi)


def _vertical_line(e, normal):
    line = adsk.core.Line3D.cast(e.geometry)
    if not line:
        return None
    d = line.startPoint.vectorTo(line.endPoint)
    if d.length < 1e-6:
        return None
    d.normalize()
    return line if abs(d.dotProduct(normal)) >= 0.999 else None


def _setback(e, radius):
    """How far a fillet of ``radius`` on vertical edge ``e`` reaches along each
    of its faces: r * tan(phi / 2), phi being the angle between the faces'
    normals (90 degrees for a square pocket corner gives r)."""
    line = adsk.core.Line3D.cast(e.geometry)
    if not line or e.faces.count != 2:
        return None
    s, t = line.startPoint, line.endPoint
    mid = adsk.core.Point3D.create((s.x + t.x) / 2.0, (s.y + t.y) / 2.0, (s.z + t.z) / 2.0)
    ok1, n1 = e.faces.item(0).evaluator.getNormalAtPoint(mid)
    ok2, n2 = e.faces.item(1).evaluator.getNormalAtPoint(mid)
    if not (ok1 and ok2):
        return None
    phi = n1.angleTo(n2)
    if phi >= math.pi - 1e-3:
        return float('inf')
    return radius * math.tan(phi / 2.0)


def _sort_corners(edges, normal, radius):
    """Split pocket corner edges into (sure, unsure, no_fit).

    Along every flat side face of a pocket the fillets at its two vertical
    corners need setback(a) + setback(b) of room. If even one corner's
    setback is longer than the face (plus 10%), that fillet can't fit
    whatever happens: no_fit. If only the two together don't fit, one of
    them may still work: unsure, filleted after the rest. Curved faces
    aren't measured, so corners on them count as sure; if the guess is
    wrong, the split-and-retry fallback still catches it."""
    setback, edge_ids = {}, set()
    for e in edges:
        edge_ids.add(e.tempId)
        setback[e.tempId] = _setback(e, radius)
    sure, unsure, no_fit = [], [], []
    tol = 1e-4
    for e in edges:
        mine = setback[e.tempId]
        if mine is None:
            sure.append(e)
            continue
        verdict = 'sure'
        for f in e.faces:
            if f.geometry.surfaceType != adsk.core.SurfaceTypes.PlaneSurfaceType:
                continue
            verticals = [x for x in f.edges if x.tempId != e.tempId and _vertical_line(x, normal)]
            if len(verticals) != 1:
                continue  # not a simple side face; don't guess
            other = verticals[0]
            bend = _setback(other, 1.0)
            if bend is None or bend < 0.01:
                continue  # the face runs smoothly on into the next one: no hard limit
            a = adsk.core.Line3D.cast(e.geometry).startPoint
            b = adsk.core.Line3D.cast(other.geometry).startPoint
            v = a.vectorTo(b)
            along = v.dotProduct(normal)
            room = math.sqrt(max(v.length ** 2 - along ** 2, 0.0))
            theirs = (setback.get(other.tempId) or 0.0) if other.tempId in edge_ids else 0.0
            if mine > room * 1.1 + tol:
                verdict = 'no_fit'
                break
            if mine + theirs > room + tol:
                verdict = 'unsure'
        {'sure': sure, 'unsure': unsure, 'no_fit': no_fit}[verdict].append(e)
    return sure, unsure, no_fit


def _fillet_edges(design, feats, tokens, radius, tangent_chain=False, stats=None):
    """Fillet as many edges as possible. Tries all at once; if Fusion rejects
    the set, splits it in half recursively so only the offending edges are
    left out. Returns (filleted, failed)."""
    if not tokens:
        return 0, 0
    if stats is not None:
        stats['attempts'] = stats.get('attempts', 0) + 1

    def resolve(toks):
        out = []
        for t in toks:
            for ent in design.findEntityByToken(t):
                e = adsk.fusion.BRepEdge.cast(ent)
                if e and e.isValid:
                    out.append(e)
                    break
        return out

    edges = resolve(tokens)
    if not edges:
        return 0, len(tokens)
    try:
        feat = _add_fillet(feats, edges, radius, tangent_chain)
        feat.name = 'Pocket Fillets'
        return len(edges), len(tokens) - len(edges)
    except Exception:
        if len(tokens) == 1:
            return 0, 1
    mid = len(tokens) // 2
    a_ok, a_fail = _fillet_edges(design, feats, tokens[:mid], radius, tangent_chain, stats)
    b_ok, b_fail = _fillet_edges(design, feats, tokens[mid:], radius, tangent_chain, stats)
    return a_ok + b_ok, a_fail + b_fail
