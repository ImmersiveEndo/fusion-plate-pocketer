# Plate Pocketer — Fusion 360 add-in

Select a plate, choose how much material to leave around the edge and holes, and the add-in pockets it and fillets the pocket corners for you.

Made by FTC Team 26438 CROWN.

## Install

1. Download `PlatePocketer.zip` from the [latest release](https://github.com/ImmersiveEndo/fusion-plate-pocketer/releases/latest) and unzip it somewhere permanent, like Documents. Fusion loads it from that folder every time.
2. In Fusion: **Utilities → Add-Ins → Scripts and Add-Ins** (Shift+S).
3. On the **Add-Ins** tab click **+** and choose the unzipped `PlatePocketer` folder.
4. Select **PlatePocketer** and click **Run** (tick *Run on Startup* if you want it every time).
5. The **Pocket Plate** button appears in **Solid → Modify**.

Works on Windows and Mac with no extra installs.

## Use

| Input | Meaning |
|---|---|
| Plate | The face to pocket from (usually the top face), or the plate body (the largest flat face is used). |
| Pattern | See the table below. |
| Hole wall | Material left around every hole and cutout, including ones that don't reach the selected face. |
| Edge margin | Solid border along the outside edge of the plate. Thicker than the hole wall by default, so pockets sit toward the middle. |
| Rib width | Width of the ribs between pockets. |
| Cell size / max span | Standard: the target spacing of the infill ribs. Grids and Voronoi: the size of each cell. |
| Pattern rotation | Grids only. Grids line up with the plate's longest straight edge; this rotates them further. |
| Symmetric pattern | Grids only. On: the pattern is centred on the plate, so a symmetric plate gets a symmetric layout. Off: the pattern is moved off-centre. |
| Random seed | Voronoi: change it to get a different pattern. With *Symmetric pattern* off: change it to try other off-centre positions. |
| Corner radius | Fillet radius for the inside corners of the pockets. Set it to your end mill radius or a little more. |
| Min pocket width | Regions narrower than this stay solid instead of becoming sliver pockets. |
| Fill partial edge cells under (%) | Grids only. Where the plate edge cuts a grid cell, the leftover piece stays solid if it's smaller than this share of a full cell. 0 pockets every piece. |
| Through pockets / Floor thickness | Cut down to the plate's bottom face, or leave a floor of this thickness. |
| Floor fillet | Optional fillet between the pocket walls and the floor (for blind pockets). |
| Live preview | Shows the result before you click OK (slower on big plates). |
| Show timing details | Adds how long each step took to the summary. Handy for reporting a slow plate: screenshot the summary and include it in your report. |

The result is a hidden `Pocket Layout` sketch, a `Plate Pockets` extrude-cut and `Pocket Fillets`, grouped in the timeline. To change the layout, undo and run the command again with new settings. You can also edit the sketch by hand. The summary at the end says how long the run took.

### Patterns

| Pattern | Look | Good for |
|---|---|---|
| Standard | Ribs run from hole to hole and to the corners, with triangulated infill. | General structural plates; ribs follow the load paths between bolts. |
| Truss | Only hole-to-hole and corner ribs. | Fewest, largest pockets; lightest. |
| Isogrid | A grid of equilateral triangles. | Stiff in every direction, like aerospace panels. |
| Orthogrid | A square grid. | Simple to machine; bending in two directions. |
| Honeycomb | Hexagonal cells. | Even weight removal and a nice look. |
| Voronoi | Organic, random-looking cells: small along the edges, big in the middle. | Looks, with pockets concentrated in the centre. |
| Open | No ribs, apart from the connectors that tie holes to the walls. | Maximum weight removal on lightly loaded plates. |

## How it chooses the pockets

1. **Plate thickness**: the plate's bottom is the depth with the most downward-facing flat area. That way the floor of a blind hole drilled from below, or the end of a bracket leg, isn't mistaken for the bottom. Through pockets cut down to that face rather than "through all", and anything solid just below it (a flange or a thicker rim) is kept clear like a hole.
2. **Finding every feature**: as well as the selected face, the solid is sliced just below the top, just above the bottom, at a few depths in between, and just above and below every flat face parallel to the plate (counterbore floors, steps). A point only counts as material if it is solid in every slice. That way, holes drilled from the other side, counterbores, side holes and steps all get a wall around them. A plain flat plate with only straight-through holes looks the same at every depth, so it skips the slicing.
3. **Keep-outs**: the plate outline is offset inwards by the edge margin and every hole is offset outwards by the hole wall. Circular holes get a concentric circle; other shapes use Fusion's sketch offset.
4. **Ribs**: grid patterns are lined up with the plate's longest straight edge, and Voronoi cells grow from randomly scattered seed points that are closer together near the edges, so the big pockets end up in the middle. For Standard and Truss, rib nodes are hole centres and plate corners; a row of holes (see step 6) counts as one node, so it doesn't send a fan of ribs to the same spot. Standard also adds points spaced along the edges and a triangular infill grid at the *Cell size*. The nodes are joined by a Delaunay triangulation, which gives well-shaped triangles. Ribs are accepted shortest first. A rib is dropped if it crosses a cutout, stays inside the wall band, or would leave a sliver pocket narrower than about two cutter diameters beside it.
5. **Pocket selection**: Fusion splits the sketch into regions. A region is cut only if it is inside the plate, at least the edge margin from the plate edge and the hole wall from every hole, clear of every rib, and big enough for the cutter (inscribed radius > corner radius). As a safety check, every point on the region's boundary is also tested, so a missing keep-out curve can never eat into a wall.
6. **Strong connections**: grid and Voronoi patterns don't know where your holes are. A hole's wall ring could end up floating in a pocket, or held on only by a tangent touch with a neighbouring ring or a rib. Three steps make every hole solidly held:
   - **Hole rows become one piece.** A tight, straight row of holes, like a goBILDA or REV mounting pattern, gets one smooth rounded outline around all of it instead of a chain of bumpy rings. If a rib passes too close to the row for a cutter to fit between, the outline stretches to meet the rib.
   - **Weak joints become bridges.** Where two rings, a ring and the edge, or a ring and a rib only just touch, overlap by a hair or miss by less than a cutter can fit through, a solid bridge fills the gap. It's widened until the pocket left on either side is wide enough to cut and fillet cleanly.
   - **Nothing floats.** Any piece not tied to the outer wall gets the shortest connector rib that doesn't cross a void, nearest first, so chains of holes link up.
   - **Two connections per hole.** Every hole needs at least two strong connections to ribs or the plate edge, at least 90° apart, so it's held from two different sides. A neighbouring hole doesn't count, and neither does a rib that only grazes the ring. A row of holes is held as one piece. Missing connections get connector ribs, chosen to avoid running alongside a wall. In the grid patterns they follow the grid's own directions where possible, so they look like part of the pattern. A hole tucked into a corner is joined to both edges.

   The summary dialog says how many bridges and connectors were added. In Open mode with a floor, bosses can stand on the floor, so connectors are skipped there.
7. **Fillets**: every vertical *internal* edge of the cut is filleted with the corner radius. Outside corners stay sharp because a cutter can make those. Before filleting, each corner is measured: corners where the fillet can't fit on the wall next to it are left sharp straight away, and corners that might clash with a neighbour are done last. That way the main batch goes through as one fillet. If Fusion still rejects a fillet, the edge set is split in half recursively, so only the problem corners are skipped. The summary dialog reports any skipped corners, and says whether they were too tight for the corner radius (a smaller radius fills more of them in) or rejected by Fusion (you can fillet those by hand).

## Tests

The geometry module is pure Python and does not need Fusion to run its tests:

```
python -m unittest discover tests
```

The connectivity tests rasterise the cut plate and check that no piece is left floating, nothing hangs by a thin neck, and cutting away any single 60° wedge of material around a hole still leaves it attached. They need numpy, scipy and matplotlib, and are skipped without them.

## License

Copyright (C) 2026 Adit Sood

Plate Pocketer is free software: you can redistribute it and/or modify it under the terms of the [GNU General Public License v3.0](LICENSE). Anyone can use, change and share it. Any version that is shared, modified or not, must stay under the same license with its source code available.
