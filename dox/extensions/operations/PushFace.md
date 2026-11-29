<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Push Face

`pushFace` moves one face of a solid or sheet by a signed distance in model units along its
oriented normal. `pushFaceTo` obtains the distance from a distinct reference face. Both accept a
positive finite tolerance, face-history selection and optional `PushFaceOptions`. Plain pushes use
the existing `offsetFaces` operation. The Plasticity box exports at +2 and −2 mm move the top
from z = 10 to 12 and 8 mm. The manual describes optional adjacent angling, a second face as
target, and the three wall-contact choices. [Push Face manual](https://doc.plasticity.xyz/solid/offset-face)

A single offset reaches the entire reference support for parallel planes, coaxial cylinders
and concentric spheres. For planes the displacement solves `(p + d n − q) · m = 0`, where
`p, q` are points on the supports and `n, m` are their oriented normals. For the radial
surfaces it is the difference in radii, with the sign reversed for an inward moving normal.
The reference boundary and its orientation do not change the distance. Plane normals and cylinder
axes must be parallel, since even a small tilt gives a varying separation across the support.
For spheres and parallel cylinders, the maximum gap before the move is the centre or axis
separation plus the absolute radius difference. If that sum is within tolerance, no move is
needed. Otherwise the centre or axis separation consumes part of the tolerance and the offset
uses the remainder. A pair without a supported offset raises a typed failure. With
`FaceGrow::Fixed`, contact with a fixed wall can stop the push before the reference.

For an adjacent draft, the moving face must be planar on a solid and must survive as one face.
Push it first with the selected grow rule, then tilt all edge neighbours about their intersections
with a neutral plane parallel to the original moving face. OCCT can propagate the draft from
these neighbours across tangent faces. `neutralOffset` locates the neutral plane
along the original outward normal. `adjacentAngle` is in radians and has magnitude below π/2.
A positive angle narrows the body on the outward side of that plane. At signed height `h` above
it each wall moves inward by `h tan(angle)`. This is the geometry of OCCT's neutral-plane draft.

Every neighbour must be a wall along the push direction: a plane that contains the moving face's
normal or a cylinder whose axis is parallel to it, within OCCT's angular resolution. OCCT's
draft sets a wall at the given angle to the direction whatever its lean was. Only for such walls
is that the same as turning them by the angle, and only for them does a vanishing angle leave the
body unchanged. On a frustum of radii 6 and 4 mm and height 9 mm, drafting about its top by
0.1 rad left the side at 0.1 rad to the axis: 562.203 mm³, where a turn by 0.1 rad would give
871.291 mm³. A leaning or otherwise curved neighbour is therefore refused. A
topology change that loses the moving face or an unbuildable draft raises a typed failure. The
returned history follows the push and the draft.

The fork defaults to no angle, zero neutral offset and `FaceGrow::None`. The defaults reproduce
a plain normal push. The manual leaves the hinge, angle sign and order of the combined edit
unspecified, and does not say whether an already leaning neighbour is turned by the angle or set
to it. The first three are explicit fork conventions pending a same-setting angled export.
