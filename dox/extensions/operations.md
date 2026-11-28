<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Operations in TKAlgoExt

The eight pages below cover nine packages. Fillets and chamfers share the blend page.
Each page describes its inputs, construction, geometric checks and stock OCCT counterpart.
For callers updating from v0.1.0, see the [v0.2.0 release notes](releases/v0.2.0.md).

| Package | Operations | Page |
| --- | --- | --- |
| `BRepBlendExt`, `BRepFilletExt` | Rolling-ball blend solver, constant, variable, range and station fillets, chamfer, corners, blend validity checks | [BRepBlendExt.md](operations/BRepBlendExt.md) |
| `BRepPatchExt` | Fill with G0 / G1 / G2 to neighbouring faces, interior constraints and optional gap completion | [BRepPatchExt.md](operations/BRepPatchExt.md) |
| `BRepCurveExt` | Planar and 3D curve offset, outline, tangent circles, projection, rebuild, refinement, regions, spiral | [BRepCurveExt.md](operations/BRepCurveExt.md) |
| `BRepSurfaceExt` | Alignment, bridging, constraint jets, deformation, face support and rebuild, face separation proofs | [BRepSurfaceExt.md](operations/BRepSurfaceExt.md) |
| `BRepOffsetExt` | Solid offset, hollow, shell, sheet thickening with arc or intersection joins, push-pull, face offset with construction history, defeaturing | [BRepOffsetExt.md](operations/BRepOffsetExt.md) |
| `BRepSkinExt` | Unguided lofts with optional point ends, Gordon and guided skins through curves, section and framed sweeps, draft | [BRepSkinExt.md](operations/BRepSkinExt.md) |
| `BRepBooleanExt` | Cell-based Booleans, selection on either side of an oriented sheet, checked solids and imprints | [BRepBooleanExt.md](operations/BRepBooleanExt.md) |
| `BRepToolsExt` | Properties, boxes, dimensions, hidden line, shared checks and history; the host interface | [BRepToolsExt.md](operations/BRepToolsExt.md) |

The [limits](limits.md) give unsupported inputs. The [numerical utilities](utilities.md),
[references](references.md) and [benchmark records](benchmarks.md) describe the calculations and their evidence.
