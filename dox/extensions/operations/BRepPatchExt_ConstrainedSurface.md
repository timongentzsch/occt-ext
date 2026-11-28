<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Constrained Surface through picked points

`BRepExt::constrainedSurface` builds one rectangular face through point contacts. Pass
finite XYZ positions in model units, a positive positional tolerance, an angular tolerance
in degrees greater than zero and at most 180, and either Performance or Smoothness.
These three settings are explicit. The optional margin is a nonnegative length on each
side, default 0.05 model units. An optional direction sets the rectangle's first axis
by projection into the reference plane. Its default, the zero vector, selects the
diameter of the picks. The manual describes point contacts, the two tolerances and the
two optimization choices. Picking, undo and confirmation belong to the caller.
[Constrained Surface manual](https://doc.plasticity.xyz/solid/constrained-surface)

## Rectangle and planar solution

The longest chord and the pick farthest from its line span the reference plane.
This selects the triangle of greatest altitude on that chord. Equal maxima use the first
in input order. The chord points from the earlier pick to the later one. Its cross product
with the vector to the third pick orients the plane. Projecting the picks onto two
orthonormal axes in that plane gives the tight coordinate intervals. Adding the margin
to each end places every projection inside the face. When each pick already lies within
tolerance of the plane, it supplies a solution of exactly zero bending in either mode.

Both archived OBJ exports of the (0,0,0), (20,0,0), (0,30,0) mm picks have the same six
vertices and four coplanar triangles. Projecting them onto the 20-by-30 triangle's
hypotenuse and its perpendicular gives 0.05000 mm of extra extent on each of the four
sides at 0.01 mm positional tolerance and 5 degrees. With margin m, the reconstructed
area is (L + 2m)(600/L + 2m) square millimetres, where L is the hypotenuse length.
The exports determine the frame and margin for this input. The diameter convention and
explicit controls define the fork's behaviour on other inputs. Relating margin or frame
to scale, pick order or tolerance in Plasticity requires further exports.

## Spatial contacts

For picks outside the plane's tolerance, orthogonal projection assigns each contact
a parameter pair. The fork fits OCCT's order-three variational plate to the positional
constraints in this frame. It approximates that plate on the requested rectangle as a
B-spline, with C1 inter-span continuity in Performance and C2 in Smoothness.
These are fork choices for the manual's speed and smoothness objectives. The degree and
segment budgets are the stock OCCT filling defaults. At every contact the delivered
position must be within the requested distance of the pick. The angle between the
delivered normal and the plate normal at that parameter must also fit the requested
angle. The stock plate G1 criterion uses these normals when refining the approximation. A bare position supplies no target normal of its own. This angular check measures
the loss in converting the fitted surface to a B-spline. The manual gives no reference
normal or quantitative optimization rule for noncoplanar picks.

`invalid_input` reports nonfinite arguments, invalid controls, absence of three
resolvably noncollinear picks, or a supplied direction perpendicular to the plane.
A spatial fit with conflicting heights at one projection, an unsuccessful solve,
unresolved contact normals, missed tolerances or an invalid face reports `no_solution`.
The operation registers its result only after the checks pass.
