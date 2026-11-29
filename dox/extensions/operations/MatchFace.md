<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Match Face

`matchFace` takes a body, one of its faces, a distinct reference face, a positive finite
tolerance in model units, the face-history selection and a `FaceGrow` choice that defaults to
`None`. It moves the face toward the reference support and grows or cuts its neighbours to
meet it. The manual describes the command as replacing the selected
face with another and lists Grow and Side. [Match Face manual](https://doc.plasticity.xyz/solid/match-face)

Three classes of reference are accepted. Each follows from what replacing a support means.

- **A constant normal distance**: parallel planes, coaxial cylinders, concentric spheres. The
  reference surface is then the offset of the moving one, so the result is `pushFaceTo` at that
  distance, with the requested grow rule. With `Fixed`, the moving face can stop at an intervening
  wall. For spheres and parallel cylinders the centre or axis separation and the absolute radius
  difference must sum to at most the tolerance to leave the body unchanged.
- **Another plane.** Only the plane counts, not the reference's trim. The plane is handed to
  `replaceFaceSupport` as a patch that holds the moving face's bounding box projected onto it
  and every point where an edge leaving the face crosses it. Those crossings are where the
  corners go. A planar patch is linear, so any further extension stays in the plane.
- **A nonperiodic B-spline or Bezier surface.** The reference's whole support is used, as `faceSpline`
  reports it. Where it ends short of the new boundary, `replaceFaceSupport` extends it along its
  boundary rows. That continuation is the fork's rule. The manual does not say what happens
  beyond the reference. A support periodic in U or V raises `unsupported_geometry`, including
  when the reference face is trimmed away from the seam.

For the last two, `replaceFaceSupport` keeps the topology: each corner slides along the edges
that leave the face and each edge becomes the curve where the new support meets its neighbour.
A change that would need new or lost faces is refused there, as when the reference passes
through the far end of a side edge, so no wall is reached and the three grow rules give the same
result. The face keeps its orientation, so the new support must face
the way the old one did. Its parametric normal is compared with the face's oriented normal at
points inside the face and the support is reversed in `u` when they disagree on balance. The
reference's own orientation therefore does not change the result.

Any other reference, a reference that is the moving face, or a nonpositive or nonfinite
tolerance raises a typed failure. Cylinders, cones, spheres, tori and swept surfaces that are
not at a constant distance are refused: their spline form would be extended off the true
surface where the reference is too small.

The Side setting has no counterpart. The manual says only that Front matches "the front Face of
the selected surface", which does not say what differs geometrically between the two choices.
A same-input export with Side on and off is needed before it can be implemented. No archived
export exists for Match Face. The tests use prisms and a cylinder cut by a tilted plane and
prisms under a polynomial graph, whose volumes are closed forms.
