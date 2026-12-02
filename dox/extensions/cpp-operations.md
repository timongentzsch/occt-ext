<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# C++ modelling operations

Calls use the `BRepExt` namespace. Arguments appear in declaration order, with defaults where the caller can omit them. Lengths use model units. `kernel` provides the shape store. Shape arguments are handles unless the declaration takes native OCCT topology. `hashes` and `bound` select the input faces to track. [Session and history](operations/BRepToolsExt.md) · [Operation declarations](../../src/ModelingAlgorithms/TKAlgoExt/BRepToolsExt/BRepToolsExt_Operations.hxx)

See the [operation guides](operations.md) for constructions, option semantics and geometric limits.

- [Primitives and measurements](#primitives-and-measurements)
- [Blends, fillets and chamfers](#blends-fillets-and-chamfers)
- [Curves](#curves)
- [Surfaces and sheets](#surfaces-and-sheets)
- [Patch and hole filling](#patch-and-hole-filling)
- [Extrusion, draft, loft and sweep](#extrusion-draft-loft-and-sweep)
- [Offset, hollow and face editing](#offset-hollow-and-face-editing)
- [Booleans and imprinting](#booleans-and-imprinting)

## Primitives and measurements

| Call | Result |
| --- | --- |
| `makeBox(kernel, dx, dy, dz)` | Build an axis-aligned box from the origin with the three given side lengths. |
| `primitiveDimensions(kernel, shape, tolerance)` | Read a box, cylinder or sphere's kind, frame and dimensions. Other shapes return an empty vector. |
| `setPrimitiveDimensions(kernel, shape, kind, a, b, c, tolerance, hashes, bound)` | Rebuild a recognized primitive in its original frame with the new dimensions. |
| `scaleAxes(kernel, shape, factors, center, hashes, bound)` | Scale along the world axes about a fixed centre, with face history. |
| `boundingBox(kernel, shape)` | Return the minimum and maximum XYZ coordinates of the geometry. |
| `minimumDistance(kernel, first, second)` | Return the minimum distance followed by the two closest XYZ points. |
| `volume(kernel, shape)` | Integrate signed volume adaptively. |
| `volumeResult(kernel, shape)` | Return signed volume and a flag indicating whether every face integral converged. |
| `volumeEstimate(kernel, shape)` | Estimate volume using stock fixed quadrature. |
| `surfaceArea(kernel, shape)` | Integrate surface area adaptively. |
| `surfaceAreaResult(kernel, shape)` | Return area and a flag indicating whether every face integral converged. |
| `surfaceAreaEstimate(kernel, shape)` | Estimate area using stock fixed quadrature. |
| `surfaceCenter(kernel, shape)` | Return the area centroid of the trimmed geometry. |
| `faceContinuity(kernel, first, second, edge, samples, otherEdge = 0)` | Sample position, gap, normal angle in degrees and absolute and relative curvature difference along the join. |
| `faceFairness(kernel, face, samples)` | Sample area, squared curvature, curvature variation and peak curvature over a face. |
| `faceSeparation(kernel, shape)` | Count face pairs, proven separations, faces and parts left to check. |
| `faceSeparationAudit(kernel, shape)` | Cross-check certified separations against self-interference testing. |
| `boundaryEdgeIndices(kernel, shape)` | Return zero-based indices of free boundary edges. |
| [`hiddenLine(kernel, bodies, normal, x, options)`](../../src/ModelingAlgorithms/TKAlgoExt/BRepToolsExt/BRepToolsExt_HiddenLine.hxx) | Project the bodies into the view plane. The polylines retain their source body and line category. |

## Blends, fillets and chamfers

| Call | Result |
| --- | --- |
| [`blending::blend(request)`](../../src/ModelingAlgorithms/TKAlgoExt/BRepBlendExt/BRepBlendExt_Request.hxx) | Build the requested blend on a copy of the body. Return its topology, history and joins. |
| [`blending::accepted(operation, input, result, size, made = nullptr)`](../../src/ModelingAlgorithms/TKAlgoExt/BRepBlendExt/BRepBlendExt_Request.hxx) | Check the result's validity, closure and claimed curvature continuity. |
| [`blending::blendStored(kernel, operation, shape, edges, first, second, law, rho, reference, counts = {}, sizes = {}, angle = 0, deferredFit = true)`](../../src/ModelingAlgorithms/TKAlgoExt/BRepFilletExt/BRepFilletExt_Blend.hxx) | Blend the stored edges, following tangent continuations. Supply size stations in consecutive groups per edge. |
| `blending::blendSelected(kernel, operation, shape, edges, propagation, first, second, law, rho, reference, counts = {}, sizes = {}, angle = 0, deferredFit = true)` | Select tangent propagation or confine the blend to the chosen edges. |
| `blendRange(kernel, shape, edge, first, second, law, rho, reference, angle, start, end, hashes, bound, sizes = {}, joins = nullptr)` | Limit a blend to the interval between two normal section planes. Optional stations vary the size. |
| `filletRange(kernel, shape, edge, radius, start, end, propagate, hashes, bound, law = {})` | Round a selected interval of an edge or tangent chain. The optional law contains fraction/radius pairs. |
| `filletStations(kernel, shape, edges, radius, stationEdges, stations, limitEdges, limits, hashes, bound)` | Apply spatial radius stations and directed limits along the selected contours. |
| `filletVariable(kernel, shape, edges, lawSizes, laws, hashes, bound)` | Specify the radius as a function of edge parameter using consecutive pairs for each edge. |
| `chamfer(kernel, shape, edges, distance1, distance2, reference, hashes, bound, angle, propagate)` | Bevel selected edges with two positive setbacks or with a reference-face setback and an angle in radians. |
| `blendTopology(kernel, shape, tolerance)` | Identify blend strips and corners and their neighbours on a body. |
| `filletDimension(kernel, shape, face, tolerance)` | Read the dimensions of a recognized fillet. |
| `refillet(kernel, shape, face, radius, tolerance, hashes, bound)` | Replace a recognized fillet with one of the requested radius. |
| `removeFillets(kernel, shape, hashes, bound, convexity = FilletConvexity::Any, maxRadius = 0.)` | Remove recognized rounds matching the convexity and radius ceiling. Zero disables the ceiling. |

## Curves

| Call | Result |
| --- | --- |
| `interpolateClosed(kernel, coordinates)` | Interpolate three or more points with a periodic cubic and chord-length knots. |
| `curveLocations(kernel, wire, fractions, transport)` | Evaluate stations on a wire with the requested frame transport. |
| `curvature(kernel, edge, parameters)` | Return XYZ position, unit tangent and curvature vector at each parameter measured from the oriented edge start. |
| `extendCurve(kernel, wire, atStart, mode, distance, target, tolerance)` | Extend one end of an open wire by a length or to a target. Zero omits the target. |
| `trimPath(kernel, wire, start, end)` | Retain the interval between two increasing fractions of the wire's arc length. |
| `rebuildCurve(kernel, wire, mode, tolerance, keepCorners, degree, count)` | Refit to tolerance or to a prescribed degree and pole count. |
| `rebuildCurveWeighted(kernel, wire, degree, count, weight)` | Fit one smooth spline to an open curve. Weight ranges from above zero to one, with one giving the closest fit. |
| `refineCurve(kernel, wire, mode, amount, tolerance)` | Elevate degree, insert knots or simplify redundant edges. |
| `untrimCurve(kernel, wire)` | Give each trimmed spline edge a spline spanning just the retained interval. |
| `offsetCurve(kernel, wire, distance, gap)` | Offset a planar wire with the chosen corner treatment. |
| `offsetCurveOn(kernel, wire, distance, gap, up)` | Offset a wire using the supplied up direction to orient the offset. |
| `offsetVertex(kernel, wire, vertex, distance, tolerance)` | Insert two vertices on the wire at the given distance along either side of the selected vertex. |
| `offsetRegion(kernel, face, distance, gap, tolerance)` | Offset a planar face and its boundaries with the chosen corner treatment. |
| `tangentCircle(kernel, first, second, third, radius, origin, normal, x, near, tolerance)` | Find a planar circle of specified radius tangent to two edges, or a circle tangent to three. Select the solution nearest the given point. |
| `tangentArcToCurve(kernel, start, tangent, target, normal, near, tolerance)` | Construct an arc leaving a point in the specified tangent direction and meeting the target tangentially. |
| `regions(kernel, curves, origin, normal, tolerance)` | Return the bounded cells formed by coplanar curves, including nested loops. |
| `slot(kernel, wire, width, normal)` | Form a round-ended closed outline around an open planar wire. |
| `spiral(kernel, origin, axis, start, radius, height, turns, pitch, leftHanded, tolerance)` | Wind about an axis with linear rise and radius change per turn. Handedness reverses the winding while preserving the start point. |
| `outline(kernel, shape, origin, normal, x, in3d)` | Compute a body's silhouette in space or projected onto the given plane. |
| `projectPlane(kernel, shape, origin, normal)` | Project every edge onto the plane through the supplied origin. |
| `projectCurve(kernel, wire, body, direction, both)` | Project a wire onto a body in the supplied direction, optionally in both senses. |
| `projectCurveVisible(kernel, wire, body, direction, both)` | Project the visible portions of a wire onto a body. |
| `curveCurtain(kernel, wire, direction, both)` | Sweep a wire along a direction to form a cutting sheet. |
| `deformCurveUVN(kernel, wire, reference, target, scale, offset, swapUV, mirror, flipNormal, tolerance)` | Map a wire between reference and target supports with scale, offsets and orientation controls in local surface coordinates. |

## Surfaces and sheets

| Call | Result |
| --- | --- |
| `surfaceThroughGrid(kernel, coordinates, rows, columns, tolerance)` | Interpolate a row-major rectangular grid of XYZ points and check the fit against tolerance. |
| `surfaceSplineInfo(kernel, face)` | Return the U and V degrees followed by the U and V span counts. |
| `faceSpline(kernel, face)` | Read an exact world-space B-spline representation of a spline or Bézier support, including weights. |
| `splineFace(kernel, spline)` | Construct a whole face from the data layout used by `faceSpline`. |
| `rebuildFace(kernel, face, uDegree, vDegree, spans, tolerance)` | Refit a face support to the specified degrees and spans while retaining trims and holes. |
| `rebuildBodyFace(kernel, body, face, uDegree, vDegree, spans, tolerance, hashes, bound)` | Refit a member face on its UV box, keeping its edges shared with its neighbours. |
| `replaceFaceSupport(kernel, body, face, spline, tolerance, hashes, bound)` | Replace a member face's spline support and re-intersect its neighbours. |
| `unwrapFace(kernel, face, tolerance)` | Develop a plane or a rectangular cylindrical or conical face into XY. |
| `untrimFace(kernel, face, keepEdges, tolerance)` | Return the entire support face, optionally split along its old trims. |
| `isoparam(kernel, face, alongU, parameters, tolerance)` | Clip constant-U or constant-V lines to the selected face at normalized parameters. |
| `isoparamEdges(kernel, shape, face, alongU, parameters, subdivide, tolerance, hashes, bound)` | Insert parameter lines in a member face, optionally subdividing its support. |
| `isoparamFamily(kernel, body, face, alongU, centre, count, output, tolerance, hashes, bound, spacing = 0.)` | Construct or insert a centred family of parameter lines. Zero spacing selects equal intervals of 1/(count+1). |
| [`alignCollinear(kernel, face, edge, reference, support, symmetric, matchRatio, partialStart, partialEnd, skewStart, skewEnd, tolerance)`](../../src/ModelingAlgorithms/TKAlgoExt/BRepSurfaceExt/BRepSurfaceExt_Tools.hxx) | Align neighbouring control rows along their common hull directions, optionally moving both faces. |
| [`alignSurface(kernel, face, edge, reference, support, order, tolerance, extraRows = 0, uDegree = 0, vDegree = 0, uSpans = 0, vSpans = 0, normalFlow = false, partialStart = 0, partialEnd = 1, skewed = false, skewStart = 0, skewEnd = 0, inputShapeInfluence = 0)`](../../src/ModelingAlgorithms/TKAlgoExt/BRepSurfaceExt/BRepSurfaceExt_Tools.hxx) | Fit a boundary to its reference with the requested end conditions, refinement and input-shape influence. |
| [`squareSurface(kernel, edges, supports, orders, uDegree, vDegree, uSpans, vSpans, tolerance, flatness = -1, normalFlow = false)`](../../src/ModelingAlgorithms/TKAlgoExt/BRepSurfaceExt/BRepSurfaceExt_Tools.hxx) | Build a four-sided spline face from two to four selected edges with independent support orders. |
| [`bridgeSurface(kernel, firstEdge, firstFace, secondEdge, secondFace, orderA, orderB, tensionA, tensionB, tolerance, shape = BridgeShape::Smooth)`](../../src/ModelingAlgorithms/TKAlgoExt/BRepSurfaceExt/BRepSurfaceExt_Tools.hxx) | Bridge two supported boundary edges with independent continuity orders and tensions. |
| [`bridgeWalls(kernel, pairs, shape, options, tolerance)`](../../src/ModelingAlgorithms/TKAlgoExt/BRepSurfaceExt/BRepSurfaceExt_Bridge.hxx) | Construct bridges between pairs of rectangular planar walls with a specified width and trim policy. |
| [`surfacePoles(kernel, face)`](../../src/ModelingAlgorithms/TKAlgoExt/BRepSurfaceExt/BRepSurfaceExt_Tools.hxx) | Return U and V counts, weighted poles in U-major order, and normals at their Greville points. |
| [`moveSurfacePoles(kernel, face, indices, offsets, edges, references, supports, orders, tolerance)`](../../src/ModelingAlgorithms/TKAlgoExt/BRepSurfaceExt/BRepSurfaceExt_Tools.hxx) | Move indexed poles by XYZ offsets while maintaining the specified joins to neighbouring supports. |
| `slideSurfacePoles(kernel, face, indices, slide, tolerance)` | Move indexed poles along the control hull or normal with optional falloff and mirror symmetry. |
| `subdivideSurface(kernel, face, rule, tolerance)` | Refine the degrees and knots of a whole rectangular, nonperiodic spline face. |
| [`raiseSurfaceDegree(kernel, face, deltaU, deltaV, tolerance)`](../../src/ModelingAlgorithms/TKAlgoExt/BRepSurfaceExt/BRepSurfaceExt_Tools.hxx) | Elevate the U and V degrees of a single spline face. |
| `raiseFaceDegrees(kernel, body, faces, deltaU, deltaV, tolerance, hashes, bound)` | Elevate the degrees of selected planar or spline faces within their owner and retain their trims. |
| `raiseBodyDegree(kernel, body, deltaU, deltaV, tolerance, hashes, bound)` | Elevate the degrees of every face in a copy of the owner. |
| `extendSheet(kernel, face, side, distance, continuity, tolerance)` | Extend a whole rectangular sheet at one parameter boundary with order 1 or 2 continuity. |
| `extendSheetEdge(kernel, face, edge, extent, tolerance)` | Extend a selected outer edge to a distance or target. The extent also selects the continuation and whether to return the strip alone. |
| `offsetSheetEdge(kernel, face, edges, distance, tolerance)` | Offset planar boundary edges or full circular boundaries of a cylindrical band within the face. |
| `deformSupports(kernel, reference, target, moving, tolerance)` | Construct reference and target strips for a straight reference curve and planar target curve, sized for the moving body. |
| [`deformBody(kernel, body, reference, target, scale, offset, swapUV, mirror, flipNormal, reblend, tolerance, hashes, bound)`](../../src/ModelingAlgorithms/TKAlgoExt/BRepSurfaceExt/BRepSurfaceExt_DeformUvn.hxx) | Carry a body from a planar reference face onto a target face. Return fit residuals with the result. |
| `deformBodyWithSupports(kernel, body, reference, target, settings, tolerance, hashes, bound)` | Deform a body using a face pair or a straight reference curve and planar target curve. |
| [`polySpline(kernel, xyz, quads, tolerance, refinement, merge, rounded, boundaryExactly, requireG1, angularTolerance)`](../../src/ModelingAlgorithms/TKAlgoExt/BRepSurfaceExt/BRepSurfaceExt_Polyspline.hxx) | Build spline patches over a quad cage. Return face provenance and diagnostics for refinement, seam continuity and regularity. |

## Patch and hole filling

| Call | Result |
| --- | --- |
| `fillBoundary(kernel, wire, tolerance)` | Fill a closed wire and verify its distance to the boundary. |
| `patch(kernel, edges, supports, orders, guides, points, tolerance, g1Degrees, g2Share, method, flatness = -1, controls = {})` | Fit a face to the boundary, supports, guides and points. Return residuals, G2 corner releases, available finer-net confirmation and the requested fairness readings. [Fill checks and results](operations/BRepPatchExt.md#delivery-checks-and-readings) |
| `measureFillFairness(face, request, grid = 256, finerFit = {})` | Measure the trimmed face against its original constraints and an optional finer fit. [Fairness readings](fill-fairness.md) |
| `fillStripeIslands(reference, delivered, grid = 256)` | Count stripe islands on the reference with the lights used for the delivered face. [Stripe islands](fill-fairness.md#stripe-islands-f1) |
| `fillSectionChange(face, first, last, translation, stations = 9)` | Compare the clearance to the face at corresponding points on two translated chords. [Arm sections](fill-fairness.md#curvature-joins-finer-fits-and-arm-sections) |
| `constrainedSurface(kernel, points, tolerance, angleDegrees, optimize, margin = 0.05, direction = {})` | Fit a rectangular face through XYZ points. The angular tolerance is in degrees and the margin applies to each side. |
| `patchSheetHoles(kernel, sheets, tolerance)` | Fill free inner trims on their original supports and cap remaining closed rims to make one valid solid. |
| `patchTrimToHole(kernel, base, rimEdges, target, tolerance)` | Close a free rim with the unique piece it bounds on a target sheet. |

## Extrusion, draft, loft and sweep

| Call | Result |
| --- | --- |
| `extrudeProfiles(kernel, profiles, direction, distance, controls = {}, neutralPoint = nullptr)` | Extrude planar regions along one direction between signed distances, with optional draft or wall thickness. |
| `extrudeAlongNormals(kernel, profiles, distance, controls = {}, neutralPoint = nullptr)` | Extrude each planar region along its oriented normal using the same signed-distance controls. |
| [`draftExtrude(profile, vector, angle, history)`](../../src/ModelingAlgorithms/TKAlgoExt/BRepSkinExt/BRepSkinExt_DraftExtrude.hxx) | Draft a single planar profile in a perpendicular pull direction and record cap and wall history. |
| `draftFaces(kernel, shape, faces, angle, pullDirection, planeOrigin, planeNormal, hashes, bound)` | Draft selected walls relative to a pull direction and a neutral plane. |
| `draftFacesFromReference(kernel, body, faces, angle, neutralFace, hashes, bound, neutralOffset = 0., pullFace = 0)` | Derive the neutral plane from a planar face. Optionally shift it or derive pull from another planar face. |
| `draftFacesAboutCurve(kernel, body, faces, angle, curve, pull, hashes, bound)` | Use a curve lying in a plane perpendicular to the pull direction as the anchor for draft. |
| `skinThrough(kernel, sections, startVertex, endVertex, solid, ruled)` | Interpolate ordered sections, optionally ruled or capped. A vertex handle at either end gives a point end. |
| `skinPeriodic(kernel, sections, tolerance)` | Build a periodic face through three or more open single-edge sections. |
| `skinSections(kernel, sections, options, tolerance)` | Loft directed, optionally cropped sections with loop, ruled, solid and simplification controls. |
| `skinBetween(kernel, first, last, tolerance)` | Bridge supported edges to G0, G1 or G2, loft free positional curves or join two planar cap faces. |
| `skinBridgeVertices(kernel, first, last, tolerance)` | Construct an edge between vertices with independent G0 through G3 end conditions. |
| `skinGuides(kernel, edges, firstFace, lastFace, firstOrder, lastOrder, tolerance)` | Fit the four-sided profile and guide boundary, matching the support order at each end. |
| `skinGuided(kernel, profiles, guides, tolerance)` | Interpolate ordered open profiles and crossing guides, matching their arc-length fractions. |
| `skinGordon(kernel, profiles, guides, solid, tolerance)` | Interpolate a network of profiles and guides, optionally capping closed planar end profiles. |
| `skinTrimmed(kernel, profiles, guides, tolerance, trimGuides = true, trimProfiles = true)` | Interpolate an open grid with independent trimming of the profile and guide families. |
| `sweepSection(kernel, profile, path, scale, corner, parallel, solid, tolerance)` | Sweep a planar profile with end scale, corner transition and the option to keep section planes parallel. |
| `sweepFramed(kernel, profile, path, twist, scale, guides, guideMethod, tolerance, solid)` | Sweep along a smooth open path with twist and scale or up to three guides. Guides bound the common extent. |
| `sweep(kernel, profile, path, options, tolerance)` | Choose alignment, twist, scale, guide transport, corner transition, planar simplification and sheet or solid output. |
| `pipe(kernel, paths, options, tolerance)` | Sweep circular, polygonal or custom sections over oriented path intervals with wall, end scale and twist options. |

## Offset, hollow and face editing

| Call | Result |
| --- | --- |
| [`cleanTopology(kernel, shape, selected, hashes, bound)`](operations/BRepOffsetExt.md#removing-redundant-topology) | Merge redundant dividing edges throughout a body or on selected edges and faces. |
| `offsetSolid(kernel, shape, distance, tolerance, join, hashes, bound)` | Offset every face along its outward normal and remove faces that vanish at the requested distance. |
| `offsetShellFaces(kernel, body, distance)` | Construct the separate untrimmed offset supports of a body. |
| `offsetFaces(kernel, body, faces, distance, tolerance, hashes, bound, grow = FaceGrow::None)` | Offset selected faces, update their neighbours and return construction history. |
| `hollow(kernel, shape, thickness, tolerance, hashes, bound)` | Form a closed wall around a cavity with no opening faces. Positive thickness is inward. |
| `shell(kernel, body, openFaces, thickness, tolerance, join, hashes, bound)` | Hollow a solid with selected opening faces, wall thickness and join choice. Positive thickness is inward. |
| `hollowByOffset(kernel, body, openFaces, distance, tolerance, hashes, bound)` | Form a sharp-cornered wall using a signed normal distance, positive outward. An empty list leaves the wall closed. |
| `thicken(kernel, sheet, thickness, tolerance, hashes, bound)` | Thicken a sheet on the side selected by the sign of the thickness, using arc joins. |
| `thickenWithJoin(kernel, sheet, thickness, tolerance, join, hashes, bound)` | Thicken a sheet with arc or intersection joins at creases. |
| `thickenSides(kernel, sheet, front, back, tolerance, hashes, bound, join = OffsetJoin::Arc)` | Form one wall with separate nonnegative extents along and against the oriented normals. |
| `thickenFailure(kernel, sheet, thickness)` | Raise a diagnostic identifying the parts of the sheet involved in a thickening failure. |
| `pushFace(kernel, body, moving, distance, tolerance, hashes, bound, options = {})` | Offset one face, optionally drafting its neighbours about a neutral plane. |
| `pushFaceTo(kernel, body, moving, reference, tolerance, hashes, bound, options = {})` | Compute the push distance from a reference face at constant normal separation. |
| `matchFace(kernel, body, moving, reference, tolerance, hashes, bound, grow = FaceGrow::None)` | Move a face to the reference support and grow or trim its neighbours to meet it. |
| `defeature(kernel, shape, faces, hashes, bound)` | Remove selected faces and close the opening by extending their neighbours. |

## Booleans and imprinting

| Call | Result |
| --- | --- |
| `booleanChecked(kernel, operation, sources, tools, glue, fuzzy, angle, hashes, bound)` | Compute a verified union, difference or intersection, optionally merging faces within an angular tolerance. |
| `booleanCells(kernel, select, sources, tools, fuzzy, hashes, bound)` | Select and verify General Fuse cells, including cells in front of or behind an oriented sheet. |
| `booleanReport(kernel, select, sources, tools, fuzzy)` | Return the outcome of each attempted cell selection. |
| `intersectSheet(kernel, solid, sheet, material, fuzzy, hashes, bound)` | Intersect a solid with the sheet itself or select the material on either oriented side. |
| `unjoinFaces(kernel, body, faces, groupAdjacent, hashes, bound)` | Detach selected faces or all faces. Explicitly selected neighbours can stay together. |
| `cutBodies(kernel, target, cutters, direction, extension, fuzzy, hashes, bound)` | Partition a solid or sheet with body cutters or directional sweeps of curves. |
| `clipPlane(kernel, shape, origin, normal, positive, hashes, bound)` | Clip a shape on the selected side of a plane. |
| `openSections(kernel, first, second, tolerance)` | Extract open portions of the intersection of two bodies for diagnosing an incomplete Boolean section. |
| `imprintCurves(kernel, shape, curves, method, direction, both, hideOccluded, completion, hashes, bound)` | Project by direction or face normal and split along the projection with the requested completion. |
| `imprintBodies(kernel, target, tool, completeTarget, imprintTool, completeTool, tolerance, hashes, bound)` | Imprint the intersection edges on the target and optionally the tool. Each requested body must gain a face edge. |
| `completeEdges(kernel, shape, edges, tolerance, hashes, bound)` | Continue loose edges to the edges of their faces and split the body along them. |
| `splitOnFaces(kernel, shape, curves, tolerance, hashes, bound)` | Split only the faces on which the supplied curves lie. |
| `splitFaceEdges(kernel, shape, face, curves, tolerance, hashes, bound)` | Clip curves to one member face and split that face within its owner. |
