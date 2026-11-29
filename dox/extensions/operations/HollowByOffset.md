<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Signed Hollow

`hollowByOffset` takes one solid, its opening faces, a signed normal distance, a positive tolerance,
face-history hashes and their bound. Distances and tolerance use the input model's length unit.
Select the whole solid with an empty list to make a closed wall. Select faces to leave openings.
`local` defaults to false. It requires openings and an inward wall. An outward Local request
with an opening raises a construction failure.
These two selection modes come from the [Hollow manual](https://doc.plasticity.xyz/solid/hollow).

Positive distance puts the wall outside the original solid. Negative distance puts it inside.
The measured 20 × 30 × 10 mm box establishes the sign and sharp intersection joins. With a
1 mm outward wall, the closed and top-open volumes are 2,448 and 1,744 mm³. With a 1 mm inward
wall they are 1,968 and 1,464 mm³. In both open exports the rim stays at z = 10 mm.
The four measurements are from the Plasticity exports `hollow-{closed,face}-{plus,minus}`.

A closed wall is the difference of the enclosing and enclosed solids. The signed distance
selects which one is the uniform offset. The offset and cut carry the input face history.
The shell count must increase. The minimum measured clearance must be at least the absolute
wall distance minus 100 times the tolerance. A wall at or below that allowance raises
`no_solution` because the check would permit zero clearance.
Open walls use the intersection-join shell construction. Invalid selections, zero or nonfinite
distances, and nonpositive or nonfinite tolerances raise a typed input failure. An impossible
wall raises a construction failure. The older `hollow` and `shell` entry points retain their
inward-positive arguments for existing callers.
