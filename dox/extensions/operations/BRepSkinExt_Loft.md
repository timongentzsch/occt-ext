<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# BRepSkinExt loft controls

## Closed section correspondence

`skinThrough` accepts ordered section wires in model length units. On a
smooth loft through three or more parallel planar rings, the existing
landmark construction can match unlike rational profiles. The first wire
sets the seam and traversal direction. This construction applies to sheets
and to solids with planar caps.

For a topologically closed edge on a periodic curve, measure its trimmed
parameter span against one period. If the difference is within the curve's
parameter resolution for the edge tolerance, use one exact period for
matching. The identity `C(u + period) = C(u)` then preserves both the seam
and its tangent under rounding of the exchanged trim bounds. All other
trims keep their supplied bounds. This introduces no option or change of
units. The existing validity checks and `Failure` results apply.

In the three-ellipse trial the upper bound in STEP is 6.28318530718 radians.
On the last ellipse that rounding moves the endpoint by less than 2e-12 mm,
but changes its tangent by more than the kernel's angular precision.
The ordered profiles and end tensions of 1 come from the trial. The manual
specifies selection order and leaves closed-profile correspondence open.
[Loft manual](https://doc.plasticity.xyz/solid/loft)
