<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Trimming a target sheet to a hole

`BRepExt::patchTrimToHole` closes a hole of one sheet with a part of another. It takes
the base sheet (a face or shell), the edges of one whole free rim of it, the target
sheet (another face or shell) and a positive finite tolerance in model units. The
tolerance is the fuzzy value of the split, the bound on how much of the rim may miss
the target, and the sewing tolerance. Nothing else is implicit: no direction, side or
extension.

The manual's Trim Sheet with Patch selects a target sheet, a base sheet with an edge
loop round a hole, and the method Trim to hole: "Trim the target sheet to hole of base
sheet". Its example passes a long quarter-round sheet through the open corner of a box
and ends with the box closed by the part of that sheet between the hole's edges.
[Patch manual, Trim Sheet with Patch](https://doc.plasticity.xyz/solid/patch)

## The part that the rim bounds

The target is split along the rim by OCCT's splitter, which keeps the relation between
each rim edge and the edges it leaves in the target. Three conditions follow from what
closing a hole means.

- Every rim edge must lie on the target: the lengths of its images in the split target
  add up to its own length within the tolerance.
- The inserted part is connected without crossing the rim, and its whole boundary is
  the rim. A part with any other free edge would leave a gap beside the hole.
- Exactly one part qualifies. Where the rim divides a closed target, the parts on
  either side close the hole equally well and the operation does not choose.

That part is sewn to the base. Where no free edge is left, the result is a solid that
must bound positive volume and is oriented outwards. Otherwise it is the base sheet
with the hole closed and its other free boundaries as they were. The result must pass
OCCT's validity and self-interference check. The history relates the faces and edges
of the target to what the split and the sewing made of them, with the parts left out
as removed, and those of the base to what the sewing kept.

## Refusals

The same sheet given twice, a shape that is neither face nor shell, an invalid
tolerance and a selection that is not one whole closed free rim of the base report
`invalid_input`. A rim that leaves the target, a rim that bounds no part or more than
one part of it, and parts that do not sew into one sheet report `no_solution`. A
result that fails the final check reports `invalid_result`. Nothing is stored unless
the operation succeeds.

## Trim to sheet

The manual's second method, "Trim the target sheet to align with the end section of
the base sheet", is not implemented. Its example toggles the method on two overlapping
box sheets and the joint moves, but neither the text nor the example determines which
sheet is cut where. To settle it, export from Plasticity the two overlapping box sheets
of that example, with stated sizes and overlap, once with each method.
