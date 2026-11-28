<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# BRepSkinExt loft controls

## Closed section correspondence

`skinThrough` accepts ordered section wires in model length units. On a
smooth loft through three or more parallel planar rings, the existing
landmark construction can match unlike rational profiles. The first wire
sets the seam and traversal direction. This construction applies to sheets
and to solids with planar caps.

For a topologically closed edge on a periodic curve, measure its trimmed
parameter span against one period. If the difference is within the curve's
parameter resolution for the edge tolerance, use one exact period for
matching. The identity `C(u + period) = C(u)` then preserves both the seam
and its tangent under rounding of the exchanged trim bounds. All other
trims keep their supplied bounds. This introduces no option or change of
units. The existing validity checks and `Failure` results apply.

In the three-ellipse trial the upper bound in STEP is 6.28318530718 radians.
On the last ellipse that rounding moves the endpoint by less than 2e-12 mm,
but changes its tangent by more than the kernel's angular precision.
The ordered profiles and end tensions of 1 come from the trial. The manual
specifies selection order and leaves closed-profile correspondence open.
[Loft manual](https://doc.plasticity.xyz/solid/loft)

## End support and tension

`skinBetween` takes two `LoftEnd` selections in flow order and a positive
finite modelling tolerance. Each end supplies a profile, an optional
adjacent support face, a continuity order (0, 1 or 2; default 0) and a
positive, dimensionless tension (default 1). The Loft manual describes
independent continuity and tension controls on selected edges and faces.

* For two distinct open boundary edges with their adjacent faces, the
  existing `bridgeSurface` constructs the strip. G0 interpolates the edge.
  At G1 the across-edge derivative points along the support toward the
  opposite edge and has length equal to the joining chord length times
  tension. G2 also matches the support's normal curvature in that direction.
  These are the fork's Hermite construction and its tension convention.
  Its admitted tensions are in (0, 10]. G0 imposes position only.
* Two standalone planar faces, each with a single closed boundary, provide
  caps. With unit tensions their boundaries define a capped two-section
  loft for any requested end orders. There are no adjacent side faces in
  this selection. On the archived independent rectangular faces (20 × 30
  and 10 × 15 at heights 0 and 10 mm) the G0, G1 and G2 exports are
  byte-identical. This cap policy makes no tangency claim to the cap plane.
* Two free edges or wires with positional ends and unit tensions use the
  existing two-section sheet construction.

A wrong order, tension or tolerance raises `invalid_input`. A missing
support for a requested edge derivative, a mixed cap/edge selection, a cap
with holes, or nonunit cap tension raises `unsupported_geometry`.
Degenerate or unbuildable fits report the underlying construction failure.
The mapping of the application's tension to a derivative requires a
non-unit-tension export with actual side supports.
[Loft manual](https://doc.plasticity.xyz/solid/loft)

## Simplify

`LoftOptions::simplify` on `skinSections` is off by default, which keeps the
loft's own faces: one spline or ruled face for each pair of matched edges.
The Loft manual gives the setting as a choice between trimmed planar sections
and uniform geometry, on by default in the application.
[Loft manual](https://doc.plasticity.xyz/solid/loft)

With it on, every face whose surface lies in a plane within the modelling
tolerance takes that plane as its surface. The plane faces the way the
surface did and the face keeps its edges, so it covers the same region.
Faces that then share a plane merge into one, and edges that share a line
merge, by stock `ShapeUpgrade_UnifySameDomain`. Curved faces stay as built.
The manual names the planar result; merging neighbours in one plane is the
fork's reading of it and needs an export of a loft between two coplanar
polylines with the setting on and off. An invalid result raises
`no_solution`.
