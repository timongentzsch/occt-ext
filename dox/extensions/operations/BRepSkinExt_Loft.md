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

The correspondence between the three landmarks runs in each ring's own
parameter. For a conic edge that is the conic's angle, taken from the conic
itself. A spline made of a conic has another parameter (up to 0.039 rad
from the angle on a full ellipse of three arcs), so a ring that comes as a
spline edge is matched in that spline's parameter. Between landmarks the
common parameter maps to the own parameter by the existing cyclic cubic.

The rule is measured on the trial's export (ellipses centred at (0,0,0),
(4,0,7) and (1,0,17) mm, semiaxes (12,5), (9,6) and (11,4) mm, major axes
along (1,0), (3,1) and (1,1); 1,048 mesh vertices). The largest distance
from a vertex to the sheet was 0.502 mm with the rounded period, 0.0826 mm
with the correspondence in the spline parameter and is 0.0370 mm with it in
the angle. The top row of the mesh has vertices at the three projected
landmarks, to 0.00002 of a 128th of a turn.

Most of the remaining distance on this input is explained by the longitudinal
position of the middle section. Assuming the mesh rows occur at multiples
of 1/32 in that parameter, a natural cubic through heights 0, 7 and 17 mm
fits all 28 row heights within 0.0000046 mm at a middle station of 0.413724.
The fork's shortest-landmark-chord rule gives 0.408735. Substituting the
fitted station in an experimental build reduced the maximum vertex distance
to 0.000801 mm. The worst vertex lies on the top mesh row and is already
that far from the input ellipse. Deriving a station rule requires exports
with independently varied heights and lateral offsets of the middle ring.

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

## Limit points

`skinSections` lofts two or more ordered, simple connected edge or wire profiles.
Each `LoftRange` names a profile, optional start and end point handles
(vertices in model coordinates), and a traversal direction. Zero omits a
point. The default direction follows the oriented wire. The default bounds
are its ends, which coincide at the seam of a closed wire. With no limits
the operation keeps the complete profile. `solid` and `ruled` have the
same meaning as in `skinThrough`.

The Loft manual permits two picked limit points on each curve and reversing
the direction. The API identifies which bound a single pick supplies. It
exposes the choice of arc on a closed profile through the traversal direction.
Starting from the first point, follow that direction to the second, crossing
the seam if necessary. This is the directed interval on a circle. The
fork uses the stored seam for an omitted bound on a closed profile. The
application's one-pick convention needs a measured export.
[Loft manual](https://doc.plasticity.xyz/solid/loft)

Project each pick onto the finite edges within the positive finite model
tolerance. Retain intervening edges whole and trim the end edges at their
native curve parameters. This preserves circular, spline and composite
profile geometry. A pick off the wire, coincident bounds, reversed bounds on
an open wire, a wire that cannot be traversed in full, and open contours for
a solid raise `invalid_input`. Picks on different edges retain the intervening
span. A disconnected trim result raises `no_solution`.
The operation never substitutes a loft apex for a limit point.

## Loop through ordered sections

Set `LoftOptions::loop` on `skinSections` for a smooth sheet through at
least three distinct ordered profiles, optionally with limit points. Give
the first profile once. All retained sections must be open, or all closed.
The default is an ordinary open-ended loft. A loop with caps, ruled
interpolation, mixed section closure or repeated selections raises
`invalid_input`. The Loft manual describes an ordered loop sheet and its
limit points. [Loft manual](https://doc.plasticity.xyz/solid/loft)

The loop repeats the *same wire* internally and uses the fork's compatible
wire construction and cyclic cubic interpolation. The last span rejoins
the first with matching position, first derivative and second derivative.
Each matched edge contributes one face. The loop must admit a common spline
basis and close as a cyclic construction or the operation raises
`no_solution`. Section matching and station spacing are the existing
geometric choices of `skinThrough`. A circle swept around the loop is
a closed sheet without caps. An open polyline gives an annular sheet.
The two cases describe topology. The interpolation follows the ordered input.

## Continuous lofting

The manual's continuous loft takes one selected edge and uses its two
adjacent edges as guides. Its video shows the new strip ending in a curved
far section that nobody selected. The manual does not say how that section
follows from the profile and the guides, so the fork has no operation for
it. With the far section given, the four boundaries are a `skinGordon`
network of two profiles and two guides.
[Continuous lofting](https://doc.plasticity.xyz/solid/loft)

## Overlap of profiles and guides

`skinTrimmed` takes two or more ordered open profiles, one or more ordered
open guides crossing each profile once, and a positive finite tolerance in
model units. Profiles and guides may be edges or connected wires. It returns
a sheet. Both trimming flags default to true, as shown in the Loft dialog.
The manual distinguishes trimming the profile and guide sides. Its video
shows profile tails appearing when **Trim profiles** is switched off.
[Loft with a guide](https://doc.plasticity.xyz/solid/loft)

* Trimming guides permits clipping them at the first and last profiles.
  Trimming profiles permits clipping them at the first and last guides.
  One guide supplies one crossing and cannot bound a profile interval.
* When both families are bounded, the existing Gordon network interpolates
  the shared grid. When one family extends past the other and must be kept,
  the existing open guided-skin construction keeps that family whole and
  ends at the outer curves of the other family, leaving out what those have
  beyond, as the Gordon network does.
  The first profile direction and the order of profiles set the material side.
  When guides supply the full-length sections, the order of the outer
  crossings on both families determines the face orientation.
* Turning a flag off retains the entire corresponding family. With both
  off, a complete rectangular grid, or a grid with just one family extending
  beyond it, is determined by the same constructions. If both families extend
  beyond the intersections, the four exterior corners and the continuation
  there have no definition in the manual. The operation raises
  `unsupported_geometry` for that request.

A closed or malformed selection, missing sections or nonpositive tolerance
is refused. Missing crossings and inconsistent nets produce the existing
typed construction failures. These rules follow bounded curve intersections
and the two existing interpolants. Curved overhanging grids still need
paired application exports for each setting.

## Bridge between vertices

`skinBridgeVertices` takes two distinct vertex handles, each optionally
naming its incident open edge. It returns an edge attached to the two
vertices. Two positional ends (G0, the fork default) give the straight
segment. An end order of 1, 2 or 3 continues the selected edge's tangent,
curvature or third-order contact respectively. The bridge leaves each
support at its selected end, independently of the stored edge orientation.
The Loft manual refers vertex lofts to Bridge Vertex, whose manual specifies
independent G0–G3 orders and controls affecting the next one to three poles.
[Loft](https://doc.plasticity.xyz/solid/loft) ·
[Bridge Vertex](https://doc.plasticity.xyz/sketch/bridge-vertex)

The fork's three dimensionless end controls give the speed, acceleration and
jerk of **arc length** with respect to the unit bridge parameter directed into
the new edge from each end. In model units those derivatives are the joining
chord length times the respective controls. Speed is positive and defaults to
1. Acceleration and jerk may be signed and default to 0. These explicit
quantities give a parametrization-independent mathematical construction.
The application's numerical tension mapping needs measured bridge exports.

For the outward unit-speed continuation with tangent T, curvature vector K
and third arc-length derivative J, the chain rule gives the endpoint jets
`v T`, `v² K + a T`, and `v³ J + 3 v a K + j T`. A Bézier curve of
degree `orderA + orderB + 1` has exactly the coefficients needed for the
two endpoint Hermite data sets. Its endpoint finite differences determine
the control poles. The second control affects the second and third endpoint
poles, and the third control affects the third pole. G0 at both ends
recovers the straight chord.

The tolerance is a positive finite model length. Coincident vertices, a
missing or unrelated support for a derivative, invalid orders or invalid
controls raise `invalid_input`. A closed or irregular support end raises
`unsupported_geometry`. This operation bridges the specified endpoints.
Parameter sliders that move those endpoints and trimming the source curves
need a separate curve-editing contract.

## Simplify

`LoftOptions::simplify` on `skinSections` is off by default, which keeps the
loft's own faces: one spline or ruled face for each pair of matched edges.
The Loft manual gives the setting as a choice between trimmed planar sections
and uniform geometry, on by default in the application.
[Loft manual](https://doc.plasticity.xyz/solid/loft)

With Simplify on, a B-spline or Bézier face takes a fitted plane when the poles of its
trimmed parameter range fit within both the modelling and face tolerances.
Their convex hull bounds the whole surface. The plane faces the way the
surface did and the face keeps its edges, so it covers the same region.
Faces that then share a plane merge into one, and edges that share a line
merge, by stock `ShapeUpgrade_UnifySameDomain`. Edges and vertices on curved
faces are protected during the merge.
The manual names the planar result; merging neighbours in one plane is the
fork's reading of it and needs an export of a loft between two coplanar
polylines with the setting on and off. An invalid result raises
`no_solution`.
