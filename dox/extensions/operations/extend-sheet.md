<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Extend Sheet

The selected-edge overload of `BRepExt::extendSheet` grows a planar face from one straight outer edge.
Its remaining boundary may be curved or concave and may enclose holes. The command describes selection
of outside edges and an outward distance or target. One edge and one finite planar target give an
unambiguous construction. The older UV-side overload retains its rectangular input and continuity
contract. [Extend Sheet manual](https://doc.plasticity.xyz/solid/extend-sheet)

On the forward face, let **t** follow the selected edge and **n** be the parameter normal.
The outward unit vector is **d** = unit(**t** × **n**). At a specified positive distance L,
each point P of the boundary moves to P + L **d**. For a target plane through Q with normal **m**,
the intersection distance is ((Q − P) · **m**) / (**d** · **m**). This is affine along a straight
edge, so its two endpoint hits determine the entire new edge. OCCT cuts this edge by the finite
target face to check coverage, including interior holes. The face grows by the union with the
resulting strip and retains its orientation. These rules follow from line–plane intersection
and planar set union.

Lengths and tolerance are in model units. Both distance and target default to zero. With a target,
zero distance suffices and a supplied nonnegative distance is ignored. Without a target, distance
must exceed tolerance. Invalid selection or arguments raise `invalid_input`. An unsupported support
or boundary raises `unsupported_geometry`. A parallel, rearward or partial target, overlap with the
original face or an invalid result raises `no_solution`. The operation stores only a complete result.
The manual leaves side-rail behavior on an oblique trim unspecified. This overload extends perpendicular
to the selected edge within the plane. A same-input export on a trapezoid would discriminate between
this construction and continuation of its adjacent edges.

## Shapes and output

An outside edge of a rectangular cylinder or a surface of linear extrusion can also be extended
by distance. For a normal section C perpendicular to a unit ruling **g**, every section of
S(u,v) = C(u) + v **g** differs by a translation. At either end of C the kernel continues that
section with `extendCurve` and extrudes the new segment through the original ruling length.
Length, tangency, normal curvature and reflection in the plane through the selected ruling
perpendicular to the section tangent therefore agree with their curve counterparts. For an
edge across the rulings the continuation is simply more of the same straight ruling.

Natural continues the section's own geometry. Linear follows its tangent. Soft joins at G2,
with zero terminal curvature for the selected cubic continuation. Reflective mirrors the part
of the section within the requested arc length and refuses a length exceeding the section.
On a flat support all four continuations coincide. These shape descriptions come from the
manual. The choice of the Soft end condition and the distance convention come from the fork's
documented curve law, applied to translated sections. Curve-only Arc, a seam, an oblique
section, a partial side of a curved face, or a curved sheet extended to a target is refused.
[Extend Sheet manual](https://doc.plasticity.xyz/solid/extend-sheet)

The fork defaults to Linear and Modify on for the selected-edge overload. With Modify the result
is a single connected sheet: one face where the strip continues the support, otherwise a shell of
the face and the strip. Without it the returned face is the new strip and the caller owns
document retention. This is an explicit output convention. Strip and sheet keep the side of the
input face, which the tangent plane they share at the join determines. The archived Linear, Soft
and Reflective trials on `rectangle.step` (y = 0 edge, 5 mm, Modify on) establish the joined
planar outline: every exported vertex and triangle sample lies on the fork's sheet, with zero gap
and 700 mm² on both sides. They do not settle the dialog defaults, the topology returned with
Modify off, or any difference between the shapes, which a plane cannot show.
[Extend Sheet manual](https://doc.plasticity.xyz/solid/extend-sheet)

## Target intersections

A planar-walled solid is supported where each ruling crosses the same two finite transverse
walls in the same order along the entire selected edge. A wall's signed hit distance varies
affinely along that edge. Checking its complete intersection segment against the wall excludes
holes, changes of wall midway along the front, and partial coverage. Walls parallel to the
rulings supply no transverse hit. For this class the two intersections bound one material
interval on each line. First and Last select the nearest and farthest forward crossing. When the
edge starts inside the solid both select its exit. An edge straddling the entry wall needs an
explicit OutsideOnly choice, which grows only the portion before that wall and stops on it.
The zero of the affine entry distance locates the dividing point exactly.

The manual calls its limits Minimal, Outside and Inside. It specifies outside-only growth for
Inside when part of the starting sheet is inside. A single finite face has one forward hit.
First and Last are explicit choices for a two-wall target. A paired slab export is needed to
map the dialog's “outer” and “inner” descriptions to those two crossings. [Extend Sheet manual](https://doc.plasticity.xyz/solid/extend-sheet)
