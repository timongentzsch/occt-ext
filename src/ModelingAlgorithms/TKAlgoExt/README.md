<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# TKAlgoExt

Modelling operations built on OCCT's topology, geometry and Boolean toolkits. Nine packages, all in namespace
`BRepExt`:

| Package | Operations |
| --- | --- |
| `BRepBlendExt` | Rolling-ball blend solver and its attachment to the body |
| `BRepFilletExt` | Constant, variable, range and station fillets, chamfer, blend validity checks |
| `BRepPatchExt` | Boundary-first fill of a loop of edges with G0 / G1 / G2 to neighbouring faces |
| `BRepSurfaceExt` | Alignment, bridging, deformation, face separation proofs |
| `BRepCurveExt` | Planar and 3D curve offset, outline, tangent circles, projection, rebuild, refinement, regions, spiral |
| `BRepOffsetExt` | Solid offset, hollow, shell, thicken, push-pull, defeaturing |
| `BRepSkinExt` | Gordon and guided skins, framed sweeps, draft |
| `BRepBooleanExt` | Cell-based Booleans with checked fallbacks |
| `BRepToolsExt` | Properties, boxes, dimensions, hidden line, shared checks and history |

The [operation guides](../../../dox/extensions/operations.md) explain the constructions and link to the C++ calls.
The top-level [README](../../../README.md) describes the interface to an embedding program
(`BRepToolsExt_Session.hxx`) and the build options. Operation tests share the fixtures in `GTests/`.
