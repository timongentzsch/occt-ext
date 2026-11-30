<!-- Copyright (c) 2026 Timon Gentzsch. SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0 -->

# Draft Face: the neutral plane from a reference

`BRepExt::draftFaces` takes a pull direction and a neutral plane as coordinates. The two
operations here take them from what is picked, a reference face or a curve, and then call
`draftFaces`: the angle (radians, not zero, below 90°), the tracked faces, the result and the
failures are those of `draftFaces`. A positive angle removes material on the side of the neutral
plane that the pull direction points to and adds it on the other side.
[Public C++ declarations](../../../src/ModelingAlgorithms/TKAlgoExt/BRepToolsExt/BRepToolsExt_Operations.hxx)

## A reference face

`draftFacesFromReference(kernel, body, faces, angle, neutralFace, hashes, bound, neutralOffset,
pullFace)` takes a planar face. The neutral plane is its plane, and the pull direction is its
normal on the face's outer side.

In the reference export of a 20 × 30 × 10 mm box, the top face of the box is the reference and the
front wall is drafted by +5°; the wall keeps its top edge and leans out to y = −0.87489 mm at
the bottom (10 mm · tan 5°), volume 6,087.489 mm³. The fork's result for the same reference
face and angle is at a sampled distance below 0.000004 mm from the export, with the same
volume.

`neutralOffset` moves the neutral plane by a signed length along that normal: its origin
becomes `P + neutralOffset·n`.

`pullFace`, a second planar face, replaces the pull direction by its own outer normal; the
neutral plane stays that of the reference face.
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

A curve that changes height along the pull direction cannot serve as this planar hinge.

## Refusals

All are typed failures of the operation `draftFaces`.

- `invalid_input`: a reference that is not a face; an anchor that is not an edge or a wire; an
  offset or pull direction that is not finite; a zero pull direction.
- `unsupported_geometry`: a reference face that is not planar; a curve without bounds or one
  that does not lie in one plane across the pull direction.

## Not covered

`draftFaces` builds an isocline surface. The reference measurement covers a planar wall. Drafting re-intersects the wall with its neighbours and fails if those faces cannot meet.
