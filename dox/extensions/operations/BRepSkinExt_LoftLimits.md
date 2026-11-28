<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Loft profile limits

`skinSections` lofts two or more ordered, simple connected edge or wire profiles.
Each `LoftRange` names a profile, optional start and end point handles
(vertices in model coordinates), and a traversal direction. Zero omits a
point. The default direction follows the oriented wire. The default bounds
are its ends, which coincide at the seam of a closed wire. With no limits
the operation keeps the complete profile. `solid` and `ruled` have the
same meaning as in `skinThrough`.

The Loft manual permits two picked limit points on each curve and reversing
the direction. The API identifies which bound a single pick supplies. It
exposes the choice of arc on a closed profile through the traversal direction.
Starting from the first point, follow that direction to the second, crossing
the seam if necessary. This is the directed interval on a circle. The
fork uses the stored seam for an omitted bound on a closed profile. The
application's one-pick convention needs a measured export.
[Loft manual](https://doc.plasticity.xyz/solid/loft)

Project each pick onto the finite edges within the positive finite model
tolerance. Retain intervening edges whole and trim the end edges at their
native curve parameters. This preserves circular, spline and composite
profile geometry. A pick off the wire, coincident bounds, reversed bounds on
an open wire, picks on different edges at distinct stations, and open contours for
a solid raise `invalid_input`. A disconnected result raises `no_solution`.
The operation never substitutes a loft apex for a limit point.
