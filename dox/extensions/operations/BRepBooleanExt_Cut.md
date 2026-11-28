<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Cut a solid or sheet with bodies and curve cutters

`BRepExt::cutBodies(kernel, target, cutters, direction, extension, fuzzy,
hashes, bound)` partitions the target and returns a compound of its pieces.
A solid cuts along its boundary, including cavity shells. A sheet cuts along its trimmed faces. An edge or wire generates a cutting surface
along the supplied direction, in both senses. These are the [Cut manual's
body and curve cutters](https://doc.plasticity.xyz/solid/cut). The caller
supplies the view direction for a screen-space cut.

Choose Trimmed to use each curve as drawn. Tangent extends both ends of an
open curve along their outgoing tangents. These are the unique straight-line
continuations for straight ends. The manual says to extend short curve cutters
and leaves the law for curved ends unspecified. Tangent explicitly chooses
that law. Closed curves have no ends. Face trims are kept with either choice.
There is no signed distance input. Direction is dimensionless, need not be
unit length, and is used only for curves. Fuzzy is a finite nonnegative length
in model units, with zero selecting the usual checked Boolean policy.

For a unit sweep direction D, the wall through endpoint P with tangent T spans
T and D. The perpendicular projection T − (T · D)D spans the same wall with D.
Extending in this projected direction avoids dividing by a small angle.
Every projected target point is within one joint bounding-box diagonal of P.
Two diagonals put the artificial ends beyond the target. The same bound along
D puts both ends of the finite sweep beyond it. OCCT constructs the ruled
wall and the fork's checked Slice selects the target cells. The result must
have more pieces than the original target.

The operation takes finite geometry. Missing cutters, incompatible dimensions,
an invalid direction for a curve, unknown extension or invalid fuzzy distance
give `invalid_input`. A singular or sweep-parallel tangent cannot define an
extension wall and gives `unsupported_geometry`. A cut that produces no
additional target piece gives `no_solution`. The geometry and face history
belong to the target. Document ownership of cutters remains with the caller.
