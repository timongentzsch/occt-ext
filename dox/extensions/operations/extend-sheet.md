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
