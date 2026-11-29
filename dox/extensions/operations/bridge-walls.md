<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Bridge Surface from walls

`BRepExt::bridgeWalls` (`BRepSurfaceExt_Bridge.hxx`) takes pairs of
rectangular planar wall faces instead of two boundary edges. The two walls of a pair span the same
stretch of the line their planes meet in, with sides along and square to that line. The finite
walls can touch, cross or stop short of the line. Width and tolerance are positive model lengths.
Tension defaults to 1 and uses the range (0, 10] of the bridge between edges, which builds the
face: Smooth asks it for G2 at both rails, Chamfer for straight sections.
Smooth raises `no_solution` when the transverse derivative cannot be certified to advance
from rail to rail. The usable tension therefore depends on the angle between the walls.
[Bridge Surface manual](https://doc.plasticity.xyz/solid/bridge-surface)

## Width

Each wall gets a rail parallel to the intersection line. For unit directions **a** and **b** from
the line toward the kept sides of the two walls, rails at the same setback s are a chord
s |**a** − **b**| apart, so the fork uses s = width / |**a** − **b**|. Equal setbacks are the only
choice that does not depend on the order of the walls. The archived trial on
`adjoining-sheets.step` (two walls at a right angle, 5 mm, Trim walls Both, tension 1) fixes the
meaning of the width: its rails lie 3.53553 mm from the corner on both walls, 5 mm apart. Other
angles follow from the chord equation; the archive holds one angle and one width.

On this trial, sampling the archived triangle meshes and fork faces in both directions gives a
maximum sampled distance of 0.00000277 mm for Chamfer and 0.18431 mm for Smooth. The Chamfer
areas are 858.57864 mm² (fork) and 858.57869 mm² (archive). The Smooth areas are 873.55444 mm²
and 876.19739 mm² respectively. Both Smooth rails meet their walls with G2 continuity in the
fork. The largest difference is in the section between the rails. A STEP export of the same
smooth bridge would allow comparison of the section independently of the OBJ tessellation.

## Sense

A wall lying wholly on one side of the intersection line is kept on that side. A wall crossing
the line is kept on the side the other wall's normal points to, and `flip` takes the other side.
The manual says only that Sense 1 and Sense 2 reverse the direction for intersecting surfaces:
which side is the unflipped one is the fork's choice. A sense with no wall on it, or a setback
that leaves nothing of the kept side, raises `no_solution`.
[Bridge Surface manual](https://doc.plasticity.xyz/solid/bridge-surface)

## Trim

Both (the default) keeps the part of each wall beyond its rail and joins the two parts and the
bridge into one sheet. None returns the bridge and both walls whole. First and Second trim one
wall, named by its place in the pair; the other is returned whole. A wall left whole meets the
bridge inside its face and cannot be part of the sheet: the result is then a compound of the
sheet and the whole walls. Short and Long compare how far the walls reach from the intersection
line on their kept sides. The manual calls them the shorter and the longer side without saying
what is measured, so this reading is the fork's, and walls of equal reach within tolerance are
refused with `invalid_input` instead of guessed. The sheet has the side of the first wall, as the
bridge between edges has; a second wall facing the other way is turned over in it.
[Bridge Surface manual](https://doc.plasticity.xyz/solid/bridge-surface)

## Further pairs

Every pair is bridged on its own with the same options, as the manual's "Add left-right wall
pair" describes; several pairs return a compound of their results. A face in two pairs would be
cut back twice and raises `invalid_input`. Invalid arguments raise `invalid_input`, walls outside
the class above `unsupported_geometry`, and a construction that fails `no_solution`.

The public manual does not describe the dialog's Propagate setting, so the fork has none.
[Bridge Surface manual](https://doc.plasticity.xyz/solid/bridge-surface)
