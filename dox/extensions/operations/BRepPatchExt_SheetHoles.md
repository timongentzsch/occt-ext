<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Planar Patch and the holes of sheets

## Planar continuity

Pass `PatchMethod::Planar` to `BRepExt::patch` for one trimmed plane inside a closed rim.
Patch checks the plane against its constraints, including
position on every side, guide and interior point, and the angle and curvature asked for
at each supported side. A plane has zero normal curvature in every direction, so a
supported side is met exactly where its support is the same plane.

Planar takes the other Patch controls at their defaults and flatness at −1; any other
value reports `invalid_input`. A rim, guide or point that no plane meets within the
tolerance reports `no_solution`, and a support the plane does not meet reports Patch's
continuity refusal.

## Filling the holes of sheets into a solid

`BRepExt::patchSheetHoles` takes one or more face or shell handles and a positive
finite tolerance in model units, used for sewing and for the fills.

The selected sheets are sewn into one connected manifold sheet. Its holes are filled
in two steps.

1. An inner trim of a face whose edges belong to no other face bounds material missing
   from that face's own surface. Removing the trim fills the hole exactly and leaves no
   edge. On a planar box wall this restores the plane across the window. An inner trim with an edge used by another
   face, or twice by its own periodic face, is not free and stays.
2. Every remaining closed chain of free edges is filled by Patch with position only
   (G0), as `patchLoop` builds it, and the fills are sewn in. A free edge belongs to one face.
   It closes a flat rim by a plane.

The result must be one closed shell that bounds positive volume, oriented outwards,
and pass OCCT's validity and self-interference check. Whether a hole is an inner trim
depends on the face's parameters: a window across the seam of a cylindrical face is
bounded by its outer wire and takes the second step.

A missing selection, a shape that is neither face nor shell, a face selected twice,
an invalid tolerance or a selection without a free edge reports `invalid_input`.
Sheets that do not sew into one manifold sheet, free edges that do not close, a fill
Patch refuses, fills that overlap the sheet and a result that encloses no volume
report `no_solution` or the fill's own refusal. A solid that fails the final check
reports `invalid_result`. Nothing is stored unless the whole operation succeeds. The
history relates each selected face, edge and vertex to its successors in the solid.
It records the edges and vertices consumed with a window as removed and each capped
rim edge as a source of the fill it generated.

## Face count

`patch` returns a single face. `PatchQuality` controls the minimum span count of the fitted surface.
