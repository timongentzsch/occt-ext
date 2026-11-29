<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Imprint bodies

`BRepExt::imprintBodies(kernel, target, tool, completeTarget, imprintTool,
completeTool, tolerance, hashes, bound)` takes two different bodies, each a
solid or a sheet, and divides the faces of the target along the edges in which
the faces of the two bodies cross. With `imprintTool` the tool is divided along
the same edges. Each body comes back under its own handle with its own face
history; without `imprintTool` the tool's handle is 0 and `completeTool` is not
read. These are the settings of the [Imprint Body Body
manual](https://doc.plasticity.xyz/solid/imprint-body-body): Imprint tool, and
Complete target and Complete tool with None or Edge each.

| Manual | `ImprintCompletion` |
| --- | --- |
| None | `None` (0) |
| Edge | `Extend` (1) |

The edges are those of stock `BRepAlgoAPI_Section`, taken once and used for
both bodies. Only edges are imprinted, so two solids that overlap get no face
inside either of them. A stock splitter divides each requested body along them.
Each must gain an edge in a face. A loose interior mark qualifies. A section
that only follows or subdivides existing edges raises `no_solution` for that body.

With None the edges stay as the section gives them. An edge that ends inside a
face, because the other body ends there, stays loose in that face. With Extend
each such end is carried on to the first edge of its face by the construction
of `completeEdges`: at the end, the plane through the edge's direction and the
face's normal cuts the face's surface in the line the end follows. On a flat
face that is the tangent line; on a cylinder cut square to its axis it is the
circle. The manual says only that the edges are extended until they intersect
with other edges; that the fork carries them on this way is its own rule, the
one `completeEdges` already had, and no export of a completed imprint is
archived. Only section edges are considered for completion.
An edge that closes or ends on an edge of its face needs nothing.

`tolerance` is a positive length in model units and is `completeEdges`'s: how
near the followed line must pass the end, and the least fuzzy value of the
split along the carried-on edges. With None the operation checks the tolerance but does not use it for the split. There is no sign
and no direction.

Two handles of one body, a body that is neither a solid nor a sheet, a
completion other than None and Extend (Boundary is not a choice of this
command), a tolerance that is not positive, or a nonpositive hash bound give
`invalid_input`. Bodies whose faces do not cross along an edge, a split that
fails, and an end that meets no edge of its face give `no_solution`. An end
that runs round a closed face back into its own edge gives
`unsupported_geometry`. Nothing is registered unless both bodies succeed.

Wanted from Plasticity: the export of Imprint Body Body with Complete target
Edge where a flat sheet is crossed by half a cylinder (the half circle's ends
carried on) and where half a cylinder is crossed by a narrow flat sheet (the arc
carried on round the cylinder), to compare with the two tests of those inputs.
