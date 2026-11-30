<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Operations in TKAlgoExt

The [C++ operation reference](cpp-operations.md) lists calls by task, with argument order,
defaults and results. For calls that work directly on OCCT shapes and spline data, see
[native geometry and fitting utilities](native-utilities.md). The package guides explain the constructions. For source changes
when updating a caller, see the [v0.2.0 release notes](releases/v0.2.0.md#c-migration).

| Package | Operations | Page |
| --- | --- | --- |
| `BRepBlendExt` | Rolling-ball blend solver, corners and blend validity checks | [Blend construction](operations/BRepBlendExt.md) |
| `BRepFilletExt` | Constant, variable, range and station fillets, chamfer and fillet removal | [Fillets and chamfers](operations/BRepFilletExt.md) |
| `BRepPatchExt` | Fill with G0 / G1 / G2 to neighbouring faces, interior constraints and optional gap completion | [BRepPatchExt.md](operations/BRepPatchExt.md) |
| `BRepCurveExt` | Planar and 3D curve offset, outline, tangent circles, projection, rebuild, refinement, regions, spiral | [BRepCurveExt.md](operations/BRepCurveExt.md) |
| `BRepSurfaceExt` | Alignment, bridging, constraint jets, deformation, face support and rebuild, face separation proofs | [BRepSurfaceExt.md](operations/BRepSurfaceExt.md) |
| `BRepOffsetExt` | Solid offset, hollow, shell, sheet thickening with arc or intersection joins, push-pull, face offset with construction history, defeaturing | [BRepOffsetExt.md](operations/BRepOffsetExt.md) |
| `BRepSkinExt` | Unguided lofts with optional point ends, Gordon and guided skins through curves, section and framed sweeps, draft | [BRepSkinExt.md](operations/BRepSkinExt.md) |
| `BRepBooleanExt` | Cell-based Booleans, selection on either side of an oriented sheet, checked solids and imprints | [BRepBooleanExt.md](operations/BRepBooleanExt.md) |
| `BRepToolsExt` | Properties, boxes, dimensions, hidden line, shared checks and history; the host interface | [BRepToolsExt.md](operations/BRepToolsExt.md) |

## Guides by operation

| Area | Pages |
| --- | --- |
| Extrude and draft | [Extrude](operations/BRepSkinExt_Extrude.md), [draft about a reference](operations/BRepSkinExt_DraftReference.md) |
| Pipe and sweep | [Pipe](operations/BRepSkinExt_Pipe.md), [Sweep](operations/BRepSkinExt_Sweep.md), [guide extent](operations/BRepSkinExt_GuideExtent.md) |
| Loft | [Loft controls](operations/BRepSkinExt_Loft.md) |
| Hollow, thicken, push and match | [Hollow by offset](operations/HollowByOffset.md), [two-sided thicken](operations/ThickenSides.md), [Push Face](operations/PushFace.md), [Match Face](operations/MatchFace.md) |
| Surface edits | [slide](operations/BRepSurfaceExt_Slide.md), [subdivide and raise degree](operations/BRepSurfaceExt_Refine.md), [isoparam](operations/BRepSurfaceExt_Isoparam.md), [deform](operations/BRepSurfaceExt_Deform.md) |
| Sheets | [extend sheet](operations/extend-sheet.md), [bridge walls](operations/bridge-walls.md) |
| Patch | [constrained surface](operations/BRepPatchExt_ConstrainedSurface.md), [sheet holes](operations/BRepPatchExt_SheetHoles.md), [trim to a sheet](operations/BRepPatchExt_TrimSheet.md) |
| Fillet | [edge selection](operations/BRepBlendExt-EdgeSelection.md) |
| Boolean | [unjoin](operations/BRepBooleanExt_Unjoin.md), [sheet material](operations/BRepBooleanExt_SheetMaterial.md), [imprint completion](operations/BRepBooleanExt_ImprintCompletion.md), [imprint bodies](operations/BRepBooleanExt_ImprintBodies.md), [cut](operations/BRepBooleanExt_Cut.md) |

The [limits](limits.md) give unsupported inputs. The [numerical utilities](utilities.md),
[references](references.md) and [benchmark records](benchmarks.md) describe the calculations and their evidence.
