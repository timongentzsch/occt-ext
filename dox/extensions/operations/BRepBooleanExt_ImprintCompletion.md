<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Curve imprint completion

`BRepExt::imprintCurves(kernel, shape, curves, method, direction, both,
hideOccluded, completion, hashes, bound)` projects curves onto a solid or sheet
and splits its faces along the projected edges. `completion` says what becomes
of a projected edge that ends inside a face.

| `ImprintCompletion` | Endpoint behaviour |
| --- | --- |
| `None` (0) | Keep the projected endpoint. |
| `Extend` (1) | Continue to the first edge of the face. |
| `Boundary` (2) | Cross face divisions to a free edge of the body. |

On a flat sheet divided into three coplanar faces, Extend can stop at an internal division. Boundary continues to the sheet outline.

Completion counts loose ends on the union of the projected edges. Coincident or
partly overlapping projections contribute a single trace along their common span.

Boundary is Extend carried out on the body with its faces united by support.
Stock `ShapeUpgrade_UnifySameDomain` unites the faces on a copy, so the divisions
between faces of one support are gone and what bounds a united face is either a
free edge (one face has it) or an edge to another support. The end is carried
on as for Extend, straight in the parameters of the support along the edge's
direction at its end, to the first edge it meets. A hole is a free edge and
stops it. The original body is then split along the projected and the
carried-on edges, so every face division it had is kept. An edge that closes or
ends on a free edge needs nothing. For `ImprintMethod::Direction` the check of
Extend applies unchanged: the carried-on edge must stay in the plane of
projection.

Continuing across a crease, a seam of a closed support or an edge left inside a face, or completing a loose end to a free boundary on a solid, raises `unsupported_geometry`. A closed projection on a solid
already has every end joined and is imprinted as projected. A support whose faces cannot be
united, a singular direction and an end that meets no edge fail with
`no_solution`, and a completion outside the three values with `invalid_input`.
Boundary adds no length and no tolerance.

Reference exports cover directional and normal projection with completion set to None.
