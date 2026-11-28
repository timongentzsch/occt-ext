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
The reference boundary and its orientation do not change the distance. The comparisons use
OCCT's angular resolution and the requested linear tolerance. Coincidence within tolerance
requires no move. A pair without one supported normal separation raises a typed failure.

For an adjacent draft, the moving face must be planar on a solid and must survive as one face.
Push it first with the selected grow rule, then tilt all edge neighbours about their intersections
with a neutral plane parallel to the original moving face. `neutralOffset` locates that plane
along the original outward normal. `adjacentAngle` is in radians and has magnitude below π/2.
A positive angle narrows a vertical prism on the outward side of that plane. At signed height
`h` above it each straight wall moves inward by `h tan(angle)`. This is the geometry of OCCT's
neutral-plane draft. Planar, cylindrical and conical neighbours are supported when the draft
closes a valid solid. A topology change that loses the moving face or an unbuildable draft
raises a typed failure. The returned history follows the push and the draft.

The fork defaults to no angle, zero neutral offset and `FaceGrow::None`. The defaults reproduce
a plain normal push. The manual leaves the hinge, angle sign and order of the combined edit
unspecified. They are explicit fork conventions pending a same-setting angled export.
