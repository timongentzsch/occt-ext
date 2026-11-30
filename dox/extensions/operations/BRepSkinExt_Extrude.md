<!-- Copyright (c) 2026 Timon Gentzsch. SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0 -->

# Extrude

`BRepExt::extrudeProfiles(kernel, profiles, direction, distance, controls, neutralPoint)` sweeps
bounded planar faces, holes included, along one direction. `BRepExt::extrudeAlongNormals` sweeps
each face along its own normal. One face gives a solid. Several faces give a compound of their
results in the order given; the results are not united.
[Public C++ declarations](../../../src/ModelingAlgorithms/TKAlgoExt/BRepToolsExt/BRepToolsExt_Operations.hxx)

## Two signed distances

For a profile point `P`, the unit direction `u` and the distances `a = distance` and
`b = controls.secondDistance`, the solid lies between the copies `P + a·u` and `P + b·u` of the
profile. Both are signed along `u`; `b` is zero by default. The profile is moved by `b·u` and
swept by `(a − b)·u`, which gives the same solid for either order and any signs. For a face of
area `A` and unit normal `n` the volume is `A·|(a − b)·(n·u)|`.

On a 20 × 30 mm XY rectangle, the reference export with +5 and +2 mm spans z = 2…5 mm, the one with +5 and 0 spans 0…5 mm, and the locked 5 mm export `extrude-lock` spans −5…5 mm. The fork's results for
(5, 2), (5, 0) and (5, −5) are at a sampled distance of 0 mm from the three exports, with the
same areas (1,500, 1,700 and 2,200 mm²) and volumes (1,800, 3,000 and 6,000 mm³). The lock is
the caller's: it passes `b = −a`.

The translated prism gets a full topology and geometry check. In exact arithmetic its
points are `P + t·u`, and projection along the transverse direction recovers a unique
profile point. Floating-point translation can still make the two cap heights coincide.
`BRepSkinExt.ExtrudeRefusesDegenerateSweepsBeforeStoringAResult` exercises this at z = 10¹².

## Direction

`extrudeProfiles` takes one direction for all faces. `extrudeAlongNormals`
takes for each face the normal of its plane on the face's outer side, which accounts for the
face's orientation and for a left-handed plane. For two picked points, use `extrudeProfiles` with their difference as the direction and its length as the distance.

## Draft

`controls.draftAngle` is in radians; zero leaves the walls straight. The direction must be square
to the profile. With the height `h` of a section above the neutral plane, measured along the
profile's outer normal, the boundary of the section is the profile's boundary moved into the
material by `h·tan(draftAngle)`: a positive angle narrows the solid along the outer normal and
widens its holes, on both sides of the neutral plane and whichever way the direction points.
Neighbouring walls are carried on to where they cross, so a sharp corner stays sharp. The neutral
plane is the profile's own, or the parallel plane through `neutralPoint`; where that point lies
within the plane makes no difference. The walls are the side faces of the prism drafted by
`draftFaces`, which decides whether a wall can be drafted.

For a draft, the prism builder must finish before its walls are passed to `draftShapeFaces`.
Only the drafted body can be returned. Each successful draft path checks that body, including
the isocline and conical-cut constructions. This covers the final topology once and makes a
separate validity pass over the intermediate prism unnecessary.
`BRepSkinExt.ExtrudeDraftWidensAHoleAsTheOutlineNarrows` independently checks a valid
result and rejects a completed draft whose growing hole crosses its outer wall.

The reference export (+5 mm, +5°) narrows towards
z = 5 mm with the outline of the profile kept at z = 0, and the fork's result is within
0.000005 mm of it (volumes 2,891.9149 and 2,891.9157 mm³). The inset is the trigonometry of a
wall inclined by the angle.

## Wall thickness

`controls.wallThickness` other than zero sweeps a band along the boundary of the region instead
of the region: what lies between the region and its offset by the thickness in the profile
plane (`offsetRegion`, with neighbouring sides carried on to where they cross). A positive
thickness puts the band outside the region, so the opening through the solid is the region
itself; a negative one puts it inside. Every boundary of a region with holes has its band, and
bands that do not touch give separate solids.

The reference export (+5 mm, +1 mm) has the
20 × 30 mm rectangle as its opening inside a 22 × 32 mm outline with sharp corners; the fork's
result is at a sampled distance of 0 mm from it (area 1,248 mm², volume 520 mm³). The negative
side follows the sign of `offsetRegion` and is not measured, nor is a profile with rounded
corners or with holes.

## Refusals

All are typed failures of the operation `extrude`, raised before a result is stored.

- `invalid_input`: no profile; a distance, direction, angle, thickness or neutral point that is
  not finite; a zero direction; distances closer than `Precision::Confusion()`; an angle other
  than zero that is below `Precision::Angular()` or not below 90°; a thickness other than zero
  below `Precision::Confusion()`; a face that is invalid or has no bounds.
- `unsupported_geometry`: a profile that is not a planar face; a direction in the profile's
  plane; draft with a direction not square to the profile; draft together with wall thickness,
  for which no rule is established.
- `no_solution`: the prism is not a valid solid, or no wall is left between the region and its
  offset. `offsetRegion` and `draftFaces` report their own failures, such as a region of which
  nothing is left or a taper that runs out of its neighbours.

What is united with or cut from a target body, what is kept, how faces are picked and the
distance lock belong to the caller.
