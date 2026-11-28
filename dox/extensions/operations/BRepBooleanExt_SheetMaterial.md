<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Intersect a solid with an oriented sheet

`BRepExt::intersectSheet(kernel, solid, sheet, material, fuzzy, hashes, bound)`
uses the ordinary solid as the target and the oriented sheet as the tool.
The [Boolean manual](https://doc.plasticity.xyz/solid/boolean) gives four
tool material settings. In its **Advanced Boolean Operation Differences**
illustration for a solid target and sheet tool, the Intersect column with
target Default shows the same sheet result for tool Default and Empty, and
complementary solid portions for Inside and Outside.

| Tool material | Selected target geometry |
| --- | --- |
| Default | The portion of the sheet in the solid |
| Empty | The same intersection with the zero-thickness sheet |
| Inside | Solid cells on the negative side of the oriented sheet |
| Outside | Solid cells on the positive side of the oriented sheet |

For a plane through P with oriented unit normal N, the signed side of a point X
is the sign of (X − P) · N. Reversing the sheet exchanges Inside and Outside.
For a curved dividing sheet, the cell boundary orientation supplies the local
side. The signs agree with the archived Outside excerpt for an oversized +Z
sheet at z = 3 mm through a 20 × 30 × 10 mm box. It names a solid with vertices
at z = 3 and 10 mm. The Inside excerpt names a solid and includes points only
on the section. Neither excerpt measures the volume. No Empty export is available.

`fuzzy` is a finite nonnegative distance in model units. Zero requests the
ordinary Boolean tolerance policy. `material` is explicit and Default uses the
sheet in its native dimension. The fork's checked cell operation supplies
validity checks, tolerance policy and face history. A wrong operand dimension,
unknown policy or invalid tolerance gives `invalid_input`. Inside and Outside
need the sheet to divide the target into cells of resolvable orientation.
An unresolved or conflicting side fails through the checked Boolean operation.
