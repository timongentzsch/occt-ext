<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Where a finite guide stops a sweep

Pass the full smooth open path, the profile wire and up to three guide wires
directly to `BRepExt::sweepFramed`. Guided transport takes zero twist
(radians), unit end scale and a positive tolerance in model units. A sheet
uses `solid=false`. The public Sweep manual describes the guide methods
and selection order; it does not say where a sweep stops when a guide is
shorter than the path. [Sweep manual](https://doc.plasticity.xyz/solid/sweep)

## Rule

Starting at the profile's station, the sweep follows the path in each
direction for as long as its normal sections meet every guide. A guide may
run in either orientation. The section through a guide end E is square to the
path P(s) where `(E - P(s)) · P'(s) = 0`, which is the condition for an
extremum of the distance from E to the path. Of the local minima on the side
of the profile that the guide end lies on, the station nearest the profile
limits the sweep on that side. A guide end at the profile stops the sweep
there. A guide that runs past an end of the path leaves the path's end as
the limit. With several guides the sweep covers the interval common to all.
Guides that share no interval, a guide that does not cross the profile's
plane, a guide with a corner and a section that can no longer follow its
guides are refused with a typed `BRepExt::Failure`.

Stations are found in space, so the caller passes the original guide and
path and estimates no station from a ratio of their lengths.

## Origin

The rule on a straight path is the measured export. With a 16 mm X section,
a 20 mm +Z path and a guide from (12,0,0) to (9,3,14) mm, the six vertices of
the recorded `sweep-short-guide-vertices.txt` lie in the sections z = 0, 7
and 14 mm, and the end section spans (−3,3,14) to (13,3,14) mm: the sweep
ends in the path-normal plane through the guide's end, not at the path's
end and not at the fraction 14/√205 of it. The sheet `sweepFramed` builds
from the archived `sweep-short-guide.step` has the area 16·√205 mm² and
passes within 1·10⁻¹¹ mm of each of the six vertices; the full guide to
(9,3,20) mm of `sweep-guides.step` matches its six vertices alike.

On a curved path the rule is the same condition, by the mathematics above.
For a circular path and a concentric guide the normal planes are radial, so
the guide's end angles bound an annular sector; the test checks its area and
corners. No export of a short guide on a curved path was recorded, and none
where a guide end has several normal projections on the path: which of them
Plasticity takes there is not measured.
