<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Curve imprint completion

`BRepExt::imprintCurves(kernel, body, curves, method, direction, both,
hideOccluded, completion, hashes, bound)` projects curves onto a solid or sheet
and splits its faces along the projected edges. `completion` says what becomes
of a projected edge that ends inside a face. The three values are the three
choices of the [Imprint Curve Body manual](https://doc.plasticity.xyz/solid/imprint-curve-body):

| Manual | `ImprintCompletion` | The loose end |
| --- | --- | --- |
| None | `None` (0) | stays where the projection ends |
| Edge | `Extend` (1) | is carried on to the first edge of its face |
| Boundary | `Boundary` (2) | is carried on across face divisions to a free edge of the body |

The manual's [completion diagram](https://doc.plasticity.xyz/img/imprint-curve-body-completion.svg)
shows a polyline above a flat sheet of three faces side by side. With Edge each
end stops on the nearest division. With Boundary each end crosses the divisions
and stops on the outline of the sheet. That is the origin of the Boundary rule;
no export of a completed imprint is archived.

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

The manual does not say how an end goes on where the support ends at a crease,
at a seam of a closed support or at an edge left inside a face, nor what
Boundary means for a loose end on a solid, which has no free edge. Such a
continuation raises `unsupported_geometry`. A closed projection on a solid
already has every end joined and is imprinted as projected. A support whose faces cannot be
united, a singular direction and an end that meets no edge fail with
`no_solution`, and a completion outside the three values with `invalid_input`.
Boundary adds no length and no tolerance.

Wanted from Plasticity: the export of a Boundary imprint on a sheet with a
crease between the end and the outline, and on a face of a box divided in
three. The archived `imprint-normal` and `imprint-vector` exports use None.
