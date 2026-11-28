<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Loft between vertices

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
