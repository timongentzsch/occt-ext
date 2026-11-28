<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Unjoin faces

`BRepExt::unjoinFaces(kernel, body, faces, groupAdjacent, hashes, bound)`
accepts a solid, shell or face. An empty selection detaches every face
individually. A nonempty selection detaches just the named faces. This follows
the [Unjoin Shells](https://doc.plasticity.xyz/solid/unjoin-shells) and
[Unjoin Faces](https://doc.plasticity.xyz/solid/unjoin-faces) commands.

The result is a compound of independent sheets. Selected sheets precede the
remaining sheets. Within either set, connectivity means that two faces share a
topological edge, transitively. The remaining faces form one sheet per
connected component. For an explicit selection, `groupAdjacent=false` detaches
each face separately and `true` keeps each connected group of selected faces
together. The manual does not specify grouping for adjacent selected faces.
An isolated face is returned as a face and a connected group as a shell.

This is a topological partition. Each sheet has its own vertices and edges.
Surfaces, curves, trims, face orientations and locations are preserved. No
distance, tolerance or sign enters the operation. The whole-body export for
a 20 × 30 × 10 mm box has six independent four-vertex sheets, with total area
2,200 mm². Its selected-top export contains one 600 mm² rectangle at z = 10 mm.
The selected-top export does not contain the remainder.

The handle and history conventions are those of `BRepToolsExt_Operations.hxx`.
An unsupported body type, an empty body, a foreign or repeated selected face,
or a nonpositive history hash bound gives `invalid_input`. A copy or a sheet
that fails validation gives `no_solution`. The operation registers the final
compound after all sheets are complete.
