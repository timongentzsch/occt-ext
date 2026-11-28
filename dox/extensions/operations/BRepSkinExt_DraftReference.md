<!-- Copyright (c) 2026 Timon Gentzsch. SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0 -->

# Draft Face: the neutral plane from a reference

`BRepExt::draftFaces` takes a pull direction and a neutral plane as coordinates. The two
operations here take them from what is picked, a reference face or a curve, and then call
`draftFaces`: the angle (radians, not zero, below 90°), the tracked faces, the result and the
failures are those of `draftFaces`. A positive angle removes material on the side of the neutral
plane that the pull direction points to and adds it on the other side.
[Public C++ declarations](../../../src/ModelingAlgorithms/TKAlgoExt/BRepToolsExt/BRepToolsExt_Operations.hxx)

Every rule below names its origin: the public
[Draft Face manual page](https://doc.plasticity.xyz/solid/draft-face), the mathematics, or the
export `draft-isocline` that Plasticity made of a 20 × 30 × 10 mm box.

## A reference face

`draftFacesFromReference(kernel, body, faces, angle, neutralFace, hashes, bound, neutralOffset,
pullFace)` takes a planar face. The neutral plane is its plane, and the pull direction is its
normal on the face's outer side.

Origin: the manual's first step is to "select the face to use as a reference plane", and its
Normal method applies the angle "perpendicular to the starting surface of the reference face".
The sign is measured: in `draft-isocline` the top face of the box is the reference and the
front wall is drafted by +5°; the wall keeps its top edge and leans out to y = −0.87489 mm at
the bottom (10 mm · tan 5°), volume 6,087.489 mm³. The fork's result for the same reference
face and angle is at a sampled distance below 0.000004 mm from the export, with the same
volume.

`neutralOffset` moves the neutral plane by a signed length along that normal: its origin
becomes `P + neutralOffset·n`. Origin: the manual's Offset "shifts the pivot point of the taper
away from the reference plane" and "repositions the neutral face". Which way Plasticity counts
the offset as positive is not measured; here it is along the outer normal.

`pullFace`, a second planar face, replaces the pull direction by its own outer normal; the
neutral plane stays that of the reference face. Origin: the manual's Surface method "tilts the
selected faces relative to the orientation of a secondary reference surface". That the secondary
surface gives the pull direction and nothing else is this fork's reading and is not measured.
For a planar wall the result is the plane through the wall's line in the neutral plane that
makes the angle with the pull direction, which is what the tests check.

## A curve

`draftFacesAboutCurve(kernel, body, faces, angle, curve, pull, hashes, bound)` takes an edge or
a wire and a pull direction. The neutral plane is the plane across the pull direction that holds
the curve. A wall that the curve lies on therefore keeps it: a straight edge of a planar wall
becomes its hinge, and the rim of a cylinder stays a circle of the same radius. The curve need
not belong to the body; only its height along the pull direction matters.

The curve must lie in one plane across the pull direction. Its extent along that direction is
the height of its bounding box in a frame whose z axis is the pull direction
(`BRepBndLib::AddOptimal`), and must stay within the largest edge tolerance of the curve plus
`Precision::Confusion()`.

Origin: the manual's Curve method "uses a selected curve as the pivot or anchor point for the
taper". That a wall drafted about a plane keeps its section with that plane is the mathematics
of `draftFaces`. A curve that changes height along the pull direction would need a drafted
surface that follows it, which the manual does not describe; it is refused.

## Refusals

All are typed failures of the operation `draftFaces`.

- `invalid_input`: a reference that is not a face; an anchor that is not an edge or a wire; an
  offset or pull direction that is not finite; a zero pull direction.
- `unsupported_geometry`: a reference face that is not planar; a curve without bounds or one
  that does not lie in one plane across the pull direction.

## Not covered

- On curved walls and curved reference faces the manual does not say how its five methods
  (Isocline, Curve, Surface, Offset, Normal) differ. `draftFaces` builds the isocline surface
  for every wall, which the export confirms for a planar wall only.
- Grow (None, Fixed, Moving), which the manual describes for a drafted wall that reaches an
  outer wall, is not built. `draftFaces` re-intersects a drafted wall with its neighbours and
  fails where it runs out of them.
