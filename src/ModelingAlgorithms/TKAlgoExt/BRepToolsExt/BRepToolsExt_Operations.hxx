// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once
#include <Standard_Macro.hxx>
#include <BRepAlgoExt_Cells.hxx>
#include <BRepPatchExt_Fairness.hxx>
#include <BRepBlendExt_Request.hxx>
#include <BRepToolsExt_Session.hxx>

// The operations this package adds to the kernel. Each takes and returns shape handles (see
// BRepToolsExt_Session.hxx), reports face history like upstream's *WithHistory methods (see
// BRepToolsExt_History.hxx) and fails through BRepExt::fail (see GeomAlgoExt_Failure.hxx).
// Lengths are in model units. `hashes` and `bound` name the input faces whose history is
// tracked (BRepToolsExt_History.hxx). The numeric values of the enumerations are fixed.

namespace BRepExt
{
struct Failure;

//! How the faces of an offset are joined where they part; the values are GeomAbs_JoinType's.
enum class OffsetJoin
{
  Arc          = 0,
  Tangent      = 1,
  Intersection = 2
};

//! The boundary of a rectangular sheet in its parameters.
enum class SheetBoundary
{
  UFirst = 0,
  ULast  = 1,
  VFirst = 2,
  VLast  = 3
};

//! The shape a curve is extended by at an end.
enum class CurveExtension
{
  Natural    = 0, //!< the curve's own continuation; conics stay conics
  Linear     = 1, //!< a line along the end tangent
  Soft       = 2, //!< G2 at the join, curvature falling to zero at the far end
  Reflective = 3, //!< the end segment mirrored in the plane square to the curve at its end
  Arc        = 4  //!< the circle of the end curvature
};

//! What `rebuildCurve` holds to.
enum class CurveRebuild
{
  Tolerance = 0, //!< approximated within the tolerance
  Count     = 1  //!< a fixed degree and count of poles
};

//! A shape-preserving curve edit.
enum class CurveRefinement
{
  RaiseDegree = 0, //!< each spline's degree raised by the amount
  Subdivide   = 1, //!< each spline's poles doubled by knot insertion
  Simplify    = 2  //!< redundant edges merged within the tolerance
};

//! How the gap at a corner of a curve offset is closed.
enum class OffsetGap
{
  Round   = 0, //!< by an arc about the corner
  Linear  = 1, //!< by the chord of that arc
  Natural = 2  //!< by carrying the two neighbours on to where they cross
};

//! A recognised primitive.
enum class PrimitiveKind
{
  None     = 0,
  Box      = 1,
  Cylinder = 2,
  Sphere   = 3
};

//! For one flat face pulled out to a wall that faces the same way: what the face does there.
enum class FaceGrow
{
  None   = 0, //!< goes on past the wall
  Fixed  = 1, //!< stops flush with the wall
  Moving = 2  //!< goes on with the wall
};

//! How two guides place a swept profile.
enum class GuideMethod
{
  Point = 0, //!< turned and scaled so its point on the second guide stays on it
  Chord = 1, //!< only turned
  Curve = 2  //!< turned so that it passes through the second guide
};

//! How curves are imprinted on a body.
enum class ImprintMethod
{
  Direction = 0, //!< along a direction
  Normal    = 1  //!< along the normals of the faces
};

//! What becomes of the loose ends of imprinted edges.
enum class ImprintCompletion
{
  None     = 0, //!< left as they are
  Extend   = 1, //!< carried on straight in the face's parameters until they leave it
  Boundary = 2  //!< carried on across the divisions of one support to a free edge of the body
};

//! The corners of a swept section; the values are BRepBuilderAPI_TransitionMode's.
enum class SweepCorner
{
  Transformed = 0,
  Right       = 1,
  Round       = 2
};

//! An axis-aligned box from the origin with sides `dx`, `dy`, `dz`. Fails where a side is at
//! most the kernel resolution.
Standard_EXPORT EvolutionData makeBox(OcctKernel& kernel, double dx, double dy, double dz);

//! Detach every face (empty selection) or the given faces. The result compound holds independent
//! sheets, selected first, then the edge-connected remainder. groupAdjacent keeps connected
//! explicitly selected faces together. See BRepBooleanExt_Unjoin.md.
Standard_EXPORT EvolutionData unjoinFaces(OcctKernel&                  kernel,
                                          uint32_t                     body,
                                          const std::vector<uint32_t>& faces,
                                          bool                         groupAdjacent,
                                          const std::vector<int>&      hashes,
                                          int                          bound);

//! The union, difference or intersection (`operation`) of `sources` with `tools`, verified as
//! booleanCells; faces within `angle` (radians, 0: none) are merged. Fails on another selection.
Standard_EXPORT EvolutionData booleanChecked(OcctKernel&                  kernel,
                                             Select                       operation,
                                             const std::vector<uint32_t>& sources,
                                             const std::vector<uint32_t>& tools,
                                             BooleanGlue                  glue,
                                             double                       fuzzy,
                                             double                       angle,
                                             const std::vector<int>&      hashes,
                                             int                          bound);

//! Keep verified General Fuse cells (Union through Front). Behind and Front select the
//! source cells on the negative or positive normal side of an oriented sheet tool.
Standard_EXPORT EvolutionData booleanCells(OcctKernel&                  kernel,
                                           Select                       select,
                                           const std::vector<uint32_t>& sources,
                                           const std::vector<uint32_t>& tools,
                                           double                       fuzzy,
                                           const std::vector<int>&      hashes,
                                           int                          bound);

//! Material of an oriented sheet tool in an intersection with an ordinary solid.
enum class SheetMaterial
{
  Default = 0,
  Empty   = 1,
  Inside  = 2,
  Outside = 3
};

//! Default and Empty intersect the sheet itself. Inside keeps the negative normal side and
//! Outside the positive side of a dividing sheet. See BRepBooleanExt_SheetMaterial.md.
Standard_EXPORT EvolutionData intersectSheet(OcctKernel&             kernel,
                                             uint32_t                solid,
                                             uint32_t                sheet,
                                             SheetMaterial           material,
                                             double                  fuzzy,
                                             const std::vector<int>& hashes,
                                             int                     bound);

//! What each attempt of booleanCells did for that selection, whether or not one was accepted.
//! Fails only where the request is refused before any attempt.
Standard_EXPORT std::vector<BooleanAttempt> booleanReport(OcctKernel&                  kernel,
                                                          Select                       select,
                                                          const std::vector<uint32_t>& sources,
                                                          const std::vector<uint32_t>& tools,
                                                          double                       fuzzy);

//! A solid hollowed to a wall of `thickness` with `openFaces` removed. Fails where the wall is
//! within the clearance allowance of `tolerance`.
Standard_EXPORT EvolutionData shell(OcctKernel&                  kernel,
                                    uint32_t                     body,
                                    const std::vector<uint32_t>& openFaces,
                                    double                       thickness,
                                    double                       tolerance,
                                    OffsetJoin                   join,
                                    const std::vector<int>&      hashes,
                                    int                          bound);

//! Hollow a solid by a signed normal offset in model units: positive outside, negative inside.
//! With no openings the wall is closed. Intersection joins keep the corners sharp. The wall
//! magnitude must exceed 100 times the tolerance for a positive clearance bound. Invalid inputs
//! or an unbuildable wall raise a typed failure.
Standard_EXPORT EvolutionData hollowByOffset(OcctKernel&                  kernel,
                                             uint32_t                     body,
                                             const std::vector<uint32_t>& openFaces,
                                             double                       distance,
                                             double                       tolerance,
                                             const std::vector<int>&      hashes,
                                             int                          bound);

//! A B-spline face's degrees and span counts: U degree, V degree, U spans, V spans. Fails on
//! another surface.
Standard_EXPORT std::vector<int> surfaceSplineInfo(OcctKernel& kernel, uint32_t face);
struct Vec3;
//! A closed periodic cubic spline edge through `coordinates` (x, y, z in turn), with chord-length
//! knots. Fails for fewer than three points or repeated successive points.
Standard_EXPORT EvolutionData interpolateClosed(OcctKernel&                kernel,
                                                const std::vector<double>& coordinates);
//! A face closing round through three or more open single-edge `sections`. Fails where the
//! periodic interpolation misses `tolerance`.
Standard_EXPORT EvolutionData skinPeriodic(OcctKernel&                  kernel,
                                           const std::vector<uint32_t>& sections,
                                           double                       tolerance);
//! A lone face whose support is refitted as a B-spline of the degrees and `spans`, its trims and
//! holes kept. Fails where the trim boundary misses `tolerance`.
Standard_EXPORT EvolutionData rebuildFace(OcctKernel& kernel,
                                          uint32_t    face,
                                          int         uDegree,
                                          int         vDegree,
                                          int         spans,
                                          double      tolerance);
//! Rebuild one face of a body in place: its support is refitted on the face's UV box and its
//! edges stay shared with the neighbours, within the fit tolerance.
Standard_EXPORT EvolutionData rebuildBodyFace(OcctKernel&             kernel,
                                              uint32_t                body,
                                              uint32_t                face,
                                              int                     uDegree,
                                              int                     vDegree,
                                              int                     spans,
                                              double                  tolerance,
                                              const std::vector<int>& hashes,
                                              int                     bound);
//! A B-spline or Bezier face support as exact world-space B-spline data: degrees,
//! knot and pole counts, knots with
//! multiplicities in U then V, then each pole as x, y, z, weight, U-major.
Standard_EXPORT std::vector<double> faceSpline(OcctKernel& kernel, uint32_t face);
struct SurfacePoleSlide;
//! Slide distinct zero-based U,V pairs on a rectangular spline face along its hull or normal.
//! Refuses trims that cannot be certified as the four natural sides.
//! BRepSurfaceExt_Slide.hxx defines direction, proportional influence and construction-plane
//! mirror.
Standard_EXPORT EvolutionData slideSurfacePoles(OcctKernel&             kernel,
                                                uint32_t                face,
                                                const std::vector<int>& indices,
                                                const SurfacePoleSlide& slide,
                                                double                  tolerance);
//! Both refine the degree and active knot spans in U and V without changing the surface.
enum class SurfaceSubdivision
{
  Increment, //!< add one degree and bisect the widest span
  Double     //!< double the degree and bisect every span
};
//! Exact subdivision of a whole, nonperiodic rectangular spline face.
//! Refuses trims that cannot be certified as the four natural sides.
Standard_EXPORT EvolutionData subdivideSurface(OcctKernel&        kernel,
                                               uint32_t           face,
                                               SurfaceSubdivision rule,
                                               double             tolerance);
//! Raise the degrees of selected planar or B-spline faces in their owner, preserving their trims.
Standard_EXPORT EvolutionData raiseFaceDegrees(OcctKernel&                  kernel,
                                               uint32_t                     body,
                                               const std::vector<uint32_t>& faces,
                                               int                          deltaU,
                                               int                          deltaV,
                                               double                       tolerance,
                                               const std::vector<int>&      hashes,
                                               int                          bound);
//! Raise every face of a face, shell or solid in a copy of its owner.
Standard_EXPORT EvolutionData raiseBodyDegree(OcctKernel&             kernel,
                                              uint32_t                body,
                                              int                     deltaU,
                                              int                     deltaV,
                                              double                  tolerance,
                                              const std::vector<int>& hashes,
                                              int                     bound);
//! A face on the whole of the spline that `faceSpline` describes.
Standard_EXPORT EvolutionData splineFace(OcctKernel& kernel, const std::vector<double>& spline);
//! Give one face of a body the support that `faceSpline` data describes, and grow or cut its
//! neighbours to meet it; see BRepSurfaceExt_FaceSupport.cxx.
Standard_EXPORT EvolutionData replaceFaceSupport(OcctKernel&                kernel,
                                                 uint32_t                   body,
                                                 uint32_t                   face,
                                                 const std::vector<double>& spline,
                                                 double                     tolerance,
                                                 const std::vector<int>&    hashes,
                                                 int                        bound);
//! The flat development of a plane, or of a rectangular cylindrical or conical face, in XY.
//! Fails on another surface or a cone that crosses its apex.
Standard_EXPORT EvolutionData unwrapFace(OcctKernel& kernel, uint32_t face, double tolerance);
//! The part of `wire` between the arc-length fractions `start` < `end` in [0, 1]. Fails where
//! the path has no length.
Standard_EXPORT EvolutionData trimPath(OcctKernel& kernel, uint32_t wire, double start, double end);
//! A face in the closed four-sided boundary of profile and guide `edges`, smooth to `firstFace`
//! and `lastFace` to the orders 0 to 2 (G0 to G2). Fails where the edges do not close.
Standard_EXPORT EvolutionData skinGuides(OcctKernel&                  kernel,
                                         const std::vector<uint32_t>& edges,
                                         uint32_t                     firstFace,
                                         uint32_t                     lastFace,
                                         int                          firstOrder,
                                         int                          lastOrder,
                                         double                       tolerance);
//! The parts of the section of bodies `first` and `second` that do not close: why a Boolean
//! found no region. Empty where every wire closes.
Standard_EXPORT EvolutionData openSections(OcctKernel& kernel,
                                           uint32_t    first,
                                           uint32_t    second,
                                           double      tolerance);
//! Each face of `body` moved by `distance` along its normal on its own, untrimmed: the shell an
//! offset would have to join.
Standard_EXPORT EvolutionData offsetShellFaces(OcctKernel& kernel, uint32_t body, double distance);
//! A solid made of `sheet` thickened by `thickness` (the sign picks the side). Fails where the
//! thickness passes a principal radius of curvature.
Standard_EXPORT EvolutionData thicken(OcctKernel&             kernel,
                                      uint32_t                sheet,
                                      double                  thickness,
                                      double                  tolerance,
                                      const std::vector<int>& hashes,
                                      int                     bound);
//! Thicken a face or connected sheet along and against its oriented normals by two
//! nonnegative lengths, at least one positive. Returns the wall as a separate solid.
//! A zero side uses the one-sided construction. Refuses folds or a union that is not one wall.
Standard_EXPORT EvolutionData thickenSides(OcctKernel&             kernel,
                                           uint32_t                sheet,
                                           double                  front,
                                           double                  back,
                                           double                  tolerance,
                                           const std::vector<int>& hashes,
                                           int                     bound,
                                           OffsetJoin              join = OffsetJoin::Arc);
//! Thicken a sheet, rounding its creases (Arc) or intersecting the offset faces (Intersection).
Standard_EXPORT EvolutionData thickenWithJoin(OcctKernel&             kernel,
                                              uint32_t                sheet,
                                              double                  thickness,
                                              double                  tolerance,
                                              OffsetJoin              join,
                                              const std::vector<int>& hashes,
                                              int                     bound);
//! Why thickening `sheet` by `thickness` fails: always fails, naming the edges that shrink to
//! nothing or turn over (first order on curved faces).
Standard_EXPORT EvolutionData thickenFailure(OcctKernel& kernel, uint32_t sheet, double thickness);
//! The flat strip along a straight `reference` curve and its copy laid along the planar `target`
//! by arc length, wide enough for `moving`. Fails where the reference is not straight.
Standard_EXPORT EvolutionData deformSupports(OcctKernel& kernel,
                                             uint32_t    reference,
                                             uint32_t    target,
                                             uint32_t    moving,
                                             double      tolerance);
//! A fillet of `radius` on `edge` between its fractions `start` and `end`, along its tangent
//! chain with `propagate`; `law` optionally holds (fraction, radius) pairs from 0 to 1, flat.
Standard_EXPORT EvolutionData filletRange(OcctKernel&                kernel,
                                          uint32_t                   shape,
                                          uint32_t                   edge,
                                          double                     radius,
                                          double                     start,
                                          double                     end,
                                          bool                       propagate,
                                          const std::vector<int>&    hashes,
                                          int                        bound,
                                          const std::vector<double>& law = {});
//! A blend of `edge` between the planes square to it at the fractions `start` and `end` of it, the
//! rest of `shape` as it was: the blend of the edge alone (blending::Request: distances `first` and
//! `second` off `reference` or a chamfer's `angle` off it, a conic, G2 or chamfer section `law` of
//! `rho`, and where `sizes` holds (place, size) pairs, flat, a size that changes along it), limited
//! as filletRange's.
Standard_EXPORT EvolutionData blendRange(OcctKernel&                  kernel,
                                         uint32_t                     shape,
                                         uint32_t                     edge,
                                         double                       first,
                                         double                       second,
                                         blending::Law                law,
                                         double                       rho,
                                         uint32_t                     reference,
                                         double                       angle,
                                         double                       start,
                                         double                       end,
                                         const std::vector<int>&      hashes,
                                         int                          bound,
                                         const std::vector<double>&   sizes = {},
                                         std::vector<blending::Join>* joins = nullptr);

namespace blending
{
//! Whether a blend may run onto an unselected tangent edge with matching support normals.
enum class EdgePropagation
{
  SelectedOnly,
  Tangent
};

//! Blend stored edges with an explicit tangent-chain selection. The other arguments are
//! blendStored's. SelectedOnly refuses a result that rounds an unselected tangent edge.
Standard_EXPORT Blended blendSelected(const OcctKernel&            kernel,
                                      const char*                  operation,
                                      uint32_t                     shape,
                                      const std::vector<uint32_t>& edges,
                                      EdgePropagation              propagation,
                                      double                       first,
                                      double                       second,
                                      Law                          law,
                                      double                       rho,
                                      uint32_t                     reference,
                                      const std::vector<int>&      counts      = {},
                                      const std::vector<double>&   sizes       = {},
                                      double                       angle       = 0,
                                      bool                         deferredFit = true);
} // namespace blending

//! The indices, in the shape's map of edges from 0, of its free boundary edges.
Standard_EXPORT std::vector<int> boundaryEdgeIndices(OcctKernel& kernel, uint32_t shape);
//! Boundary `edges` of a planar face, or full circles of a cylindrical band, offset by `distance`
//! within the face. Fails on another surface or where the band collapses.
Standard_EXPORT EvolutionData offsetSheetEdge(OcctKernel&                  kernel,
                                              uint32_t                     face,
                                              const std::vector<uint32_t>& edges,
                                              double                       distance,
                                              double                       tolerance);
//! The face on the whole of its support; with `keepEdges`, divided along its old trim edges.
Standard_EXPORT EvolutionData untrimFace(OcctKernel& kernel,
                                         uint32_t    face,
                                         bool        keepEdges,
                                         double      tolerance);
//! Edges of constant u (`alongU`) or v at the `parameters`, fractions of the face's UV box,
//! clipped to the face. Fails where none meets it.
Standard_EXPORT EvolutionData isoparam(OcctKernel&                kernel,
                                       uint32_t                   face,
                                       bool                       alongU,
                                       const std::vector<double>& parameters,
                                       double                     tolerance);
//! Curves alone, edges dividing the owner, or separate spline supports along those edges.
enum class IsoparamOutput
{
  Curves    = 0,
  Edges     = 1,
  Subdivide = 2
};
//! A family of constant U or V lines centred at a normalized face parameter.
//! Positive spacing is in UV-box fractions. Zero spacing uses 1/(count+1).
Standard_EXPORT EvolutionData isoparamFamily(OcctKernel&             kernel,
                                             uint32_t                body,
                                             uint32_t                face,
                                             bool                    alongU,
                                             double                  centre,
                                             int                     count,
                                             IsoparamOutput          output,
                                             double                  tolerance,
                                             const std::vector<int>& hashes,
                                             int                     bound,
                                             double                  spacing = 0.);
//! An untrimmed rectangular sheet extended by `distance` at `side` with `continuity` 1 or 2.
//! Fails on a trimmed sheet or one with holes.
Standard_EXPORT EvolutionData extendSheet(OcctKernel&   kernel,
                                          uint32_t      face,
                                          SheetBoundary side,
                                          double        distance,
                                          int           continuity,
                                          double        tolerance);

//! Which crossing of a target a planar sheet is extended to; see extend-sheet.md.
enum class SheetTargetHit
{
  First       = 0, //!< the nearest one ahead of the whole edge
  Last        = 1, //!< the farthest one ahead of the whole edge
  OutsideOnly = 2  //!< the nearest, growing only the part of the edge that lies before it
};

//! How far and how a sheet edge is extended. A target takes precedence over the distance.
struct SheetExtension
{
  double         distance = 0;                      //!< outward length in model units
  uint32_t       target   = 0;                      //!< a planar face or planar-walled solid
  CurveExtension shape    = CurveExtension::Linear; //!< Natural to Reflective; Arc is refused
  bool           modify   = true;                   //!< false: the new strip alone
  SheetTargetHit hit      = SheetTargetHit::First;  //!< for a solid target
};

//! Extend a straight outer edge of a trimmed plane to a distance or full-span target, or a
//! complete side of a rectangular cylinder or normal linear extrusion by a section arc length.
Standard_EXPORT EvolutionData extendSheetEdge(OcctKernel&           kernel,
                                              uint32_t              face,
                                              uint32_t              edge,
                                              const SheetExtension& extent,
                                              double                tolerance);

//! An open wire extended at one end by `distance`, or up to `target` where one is given (0:
//! none). Fails on a closed wire.
Standard_EXPORT EvolutionData extendCurve(OcctKernel&    kernel,
                                          uint32_t       wire,
                                          bool           atStart,
                                          CurveExtension mode,
                                          double         distance,
                                          uint32_t       target,
                                          double         tolerance);

struct Vec3
{
  double x, y, z;
};

//! The sheet that `wire` sweeps along `direction`, and against it too with `both`.
Standard_EXPORT EvolutionData curveCurtain(OcctKernel& kernel,
                                           uint32_t    wire,
                                           Vec3        direction,
                                           bool        both);

//! Whether open curve cutters use their finite trims or continue along both end tangents.
enum class CutExtension
{
  Trimmed = 0,
  Tangent = 1
};

//! Split a solid or sheet by bodies and by curves swept in both senses of direction.
//! See BRepBooleanExt_Cut.md for tangent extension and refusal of an incomplete cut.
Standard_EXPORT EvolutionData cutBodies(OcctKernel&                  kernel,
                                        uint32_t                     target,
                                        const std::vector<uint32_t>& cutters,
                                        Vec3                         direction,
                                        CutExtension                 extension,
                                        double                       fuzzy,
                                        const std::vector<int>&      hashes,
                                        int                          bound);

//! `wire` projected onto the faces of `body` along `direction`, and against it too with `both`.
//! Fails where the projection does not cover the curve.
Standard_EXPORT EvolutionData
  projectCurve(OcctKernel& kernel, uint32_t wire, uint32_t body, Vec3 direction, bool both);

//! Every edge of `shape` projected along `normal` onto the plane through `origin`.
Standard_EXPORT EvolutionData projectPlane(OcctKernel& kernel,
                                           uint32_t    shape,
                                           Vec3        origin,
                                           Vec3        normal);

//! The silhouette of `shape` seen along `normal`, with `x` across the view: in space with `in3d`,
//! else laid on the plane through `origin`. Fails on a shape without faces.
Standard_EXPORT EvolutionData
  outline(OcctKernel& kernel, uint32_t shape, Vec3 origin, Vec3 normal, Vec3 x, bool in3d);

//! The closed outline at half `width` round an open planar `wire`, with round ends. Fails on a
//! closed or non-planar wire.
Standard_EXPORT EvolutionData slot(OcctKernel& kernel, uint32_t wire, double width, Vec3 normal);

//! A wire winding `turns` times about the axis from `start`'s side: `radius` away at first and
//! `pitch` further each turn, rising `height` in all (BRepCurveExt_Spiral.cxx). Approximated to
//! `tolerance`.
Standard_EXPORT EvolutionData spiral(OcctKernel& kernel,
                                     Vec3        origin,
                                     Vec3        axis,
                                     Vec3        start,
                                     double      radius,
                                     double      height,
                                     double      turns,
                                     double      pitch,
                                     bool        leftHanded,
                                     double      tolerance);

//! The least distance between two shapes and the nearest point on each: d, then x, y, z twice.
Standard_EXPORT std::vector<double> minimumDistance(OcctKernel& kernel,
                                                    uint32_t    first,
                                                    uint32_t    second);
//! At `samples` places along `edge`, shared by two faces: x, y, z, gap, normal angle (degrees),
//! curvature difference, relative difference. Fails where the edge is not on both faces.
Standard_EXPORT std::vector<double> faceContinuity(OcctKernel& kernel,
                                                   uint32_t    first,
                                                   uint32_t    second,
                                                   uint32_t    edge,
                                                   int         samples,
                                                   uint32_t    otherEdge = 0);

//! An unmodified primitive's PrimitiveKind, origin, x, y and z axes, and dimensions a, b, c
//! (box sides; or diameter and height; or diameter). Empty for another shape.
Standard_EXPORT std::vector<double> primitiveDimensions(OcctKernel& kernel,
                                                        uint32_t    shape,
                                                        double      tolerance);
//! The primitive of `kind` rebuilt with dimensions `a`, `b`, `c` in its own frame. Fails where
//! `shape` is not that unmodified primitive or a dimension is not positive.
Standard_EXPORT EvolutionData setPrimitiveDimensions(OcctKernel&             kernel,
                                                     uint32_t                shape,
                                                     PrimitiveKind           kind,
                                                     double                  a,
                                                     double                  b,
                                                     double                  c,
                                                     double                  tolerance,
                                                     const std::vector<int>& hashes,
                                                     int                     bound);

//! A circle in the plane tangent to `first` and `second` with `radius`, or to three edges, the
//! candidate nearest `near`. Fails where none is found.
Standard_EXPORT EvolutionData tangentCircle(OcctKernel& kernel,
                                            uint32_t    first,
                                            uint32_t    second,
                                            uint32_t    third,
                                            double      radius,
                                            Vec3        origin,
                                            Vec3        normal,
                                            Vec3        x,
                                            Vec3        near,
                                            double      tolerance);

//! `wire` refitted as splines of `degree` 1 to 9, within `tolerance` (by edge with `keepCorners`)
//! or with `count` poles. Fails where the refit misses the tolerance.
Standard_EXPORT EvolutionData rebuildCurve(OcctKernel&  kernel,
                                           uint32_t     wire,
                                           CurveRebuild mode,
                                           double       tolerance,
                                           bool         keepCorners,
                                           int          degree,
                                           int          count);

//! Chamfer the selected edges. A positive `angle` sets the bevel angle in radians from
//! the reference face at its `distance1` contact. For an isolated straight edge between
//! planes, the end sections are normal to the edge. An isolated cut requires the selected
//! edge inside the face half-spaces of the removed polyhedron, otherwise it raises no_solution.
//! Both setbacks must be positive.
Standard_EXPORT EvolutionData chamfer(OcctKernel&                  kernel,
                                      uint32_t                     shape,
                                      const std::vector<uint32_t>& edges,
                                      double                       distance1,
                                      double                       distance2,
                                      uint32_t                     reference,
                                      const std::vector<int>&      hashes,
                                      int                          bound,
                                      double                       angle,
                                      bool                         propagate);

//! For each blend face of `shape`: its face index, kind, neighbour count and the indices of its
//! blend neighbours across edges.
Standard_EXPORT std::vector<double> blendTopology(OcctKernel& kernel,
                                                  uint32_t    shape,
                                                  double      tolerance);
//! The side towards which a fillet's section bends, relative to the oriented shell.
enum class FilletConvexity
{
  Any     = 0,
  Convex  = 1,
  Concave = 2
};

//! Remove the recognised fillet strips and corners of a solid or sheet in one operation.
//! A positive maximum radius is inclusive, zero disables it. Filtering requires analytic
//! circular sections. The default selection keeps toroidal bends without a minor-circle
//! rolling section. Fails with nothing_removed when no face qualifies.
Standard_EXPORT EvolutionData removeFillets(OcctKernel&             kernel,
                                            uint32_t                shape,
                                            const std::vector<int>& hashes,
                                            int                     bound,
                                            FilletConvexity convexity = FilletConvexity::Any,
                                            double          maxRadius = 0.);

//! A cylindrical or toroidal fillet face's radius, centre and the face's middle point (x, y, z
//! each). Empty for another face.
Standard_EXPORT std::vector<double> filletDimension(OcctKernel& kernel,
                                                    uint32_t    shape,
                                                    uint32_t    face,
                                                    double      tolerance);
//! The fillet `face` replaced by one of `radius`. Fails where the face is not a fillet or its
//! removal does not leave one edge.
Standard_EXPORT EvolutionData refillet(OcctKernel&             kernel,
                                       uint32_t                shape,
                                       uint32_t                face,
                                       double                  radius,
                                       double                  tolerance,
                                       const std::vector<int>& hashes,
                                       int                     bound);

//! At each arc-length fraction of `wire`: point, tangent, normal and binormal; the frame
//! rotation-minimising with `transport`. Fails at a cusp.
Standard_EXPORT std::vector<double> curveLocations(OcctKernel&                kernel,
                                                   uint32_t                   wire,
                                                   const std::vector<double>& fractions,
                                                   bool                       transport);

//! What of `shape` lies on the side of the plane that `normal` points to (`positive`), or on the
//! other. Fails on a zero normal.
Standard_EXPORT EvolutionData clipPlane(OcctKernel&             kernel,
                                        uint32_t                shape,
                                        Vec3                    origin,
                                        Vec3                    normal,
                                        bool                    positive,
                                        const std::vector<int>& hashes,
                                        int                     bound);

//! A planar region `face` grown (positive `distance`) or shrunk. Fails where nothing of it is
//! left.
Standard_EXPORT EvolutionData
  offsetRegion(OcctKernel& kernel, uint32_t face, double distance, OffsetGap gap, double tolerance);
//! A planar `wire` offset by `distance`, outwards or to the right where positive.
Standard_EXPORT EvolutionData offsetCurve(OcctKernel& kernel,
                                          uint32_t    wire,
                                          double      distance,
                                          OffsetGap   gap);
//! offsetCurve, with the right of an open wire taken against `up`.
Standard_EXPORT EvolutionData
  offsetCurveOn(OcctKernel& kernel, uint32_t wire, double distance, OffsetGap gap, Vec3 up);

//! `wire` with new vertices `distance` along it on either side of `vertex`. Fails where the
//! distance runs past an end.
Standard_EXPORT EvolutionData offsetVertex(OcctKernel& kernel,
                                           uint32_t    wire,
                                           uint32_t    vertex,
                                           double      distance,
                                           double      tolerance);

//! An arc in the plane of `normal` leaving `start` along `tangent` and ending tangent to `target`,
//! the one nearest `near`. Fails where none exists.
Standard_EXPORT EvolutionData tangentArcToCurve(OcctKernel& kernel,
                                                Vec3        start,
                                                Vec3        tangent,
                                                uint32_t    target,
                                                Vec3        normal,
                                                Vec3        near,
                                                double      tolerance);

//! Push-pull: move `faces` of a solid or a sheet along their outward normals by
//! `distance` (negative moves into the material). Neighbouring faces are
//! extended or trimmed to meet them; a blend tangent to a flat face moves with it, and a
//! move may remove faces or open the body.
Standard_EXPORT EvolutionData offsetFaces(OcctKernel&                  kernel,
                                          uint32_t                     body,
                                          const std::vector<uint32_t>& faces,
                                          double                       distance,
                                          double                       tolerance,
                                          const std::vector<int>&      hashes,
                                          int                          bound,
                                          FaceGrow                     grow = FaceGrow::None);

//! Settings of an extrusion: lengths in model units, the angle in radians.
struct ExtrudeControls
{
  double secondDistance = 0.; //!< where the solid begins, signed along the direction
  double draftAngle     = 0.; //!< positive narrows the section along the profile's outer normal
  double wallThickness  = 0.; //!< other than zero: a band at the boundary, outside where positive
};

//! Solids of the planar faces `profiles` between the signed distances `controls.secondDistance`
//! and `distance` from each profile along `direction`: one solid, or a compound in the given
//! order. Drafted walls keep the outline in the plane through `neutralPoint` parallel to the
//! profile, by default the profile's own; the direction is then square to the profile.
Standard_EXPORT EvolutionData extrudeProfiles(OcctKernel&                  kernel,
                                              const std::vector<uint32_t>& profiles,
                                              Vec3                         direction,
                                              double                       distance,
                                              const ExtrudeControls&       controls     = {},
                                              const Vec3*                  neutralPoint = nullptr);

//! `extrudeProfiles` with each profile along its own outer normal.
Standard_EXPORT EvolutionData extrudeAlongNormals(OcctKernel&                  kernel,
                                                  const std::vector<uint32_t>& profiles,
                                                  double                       distance,
                                                  const ExtrudeControls&       controls = {},
                                                  const Vec3* neutralPoint              = nullptr);

//! Adjacent draft about a plane parallel to the original moving face. Lengths use model units.
//! Positive angle (radians) removes material on the outward side of the neutral plane.
struct PushFaceOptions
{
  FaceGrow grow          = FaceGrow::None;
  double   adjacentAngle = 0.;
  double   neutralOffset = 0.; //!< signed distance from the original face to the neutral plane
};

//! Push one face by a signed normal distance. A nonzero adjacent angle drafts the neighbours of a
//! planar face on a solid, which must be planes or cylinders along its normal. Zero distance
//! permits draft alone. Draft can propagate across tangent faces.
Standard_EXPORT EvolutionData pushFace(OcctKernel&             kernel,
                                       uint32_t                body,
                                       uint32_t                moving,
                                       double                  distance,
                                       double                  tolerance,
                                       const std::vector<int>& hashes,
                                       int                     bound,
                                       PushFaceOptions         options = {});

//! Push to a reference support at a constant normal distance: parallel planes, coaxial cylinders
//! or concentric spheres. Radial coincidence uses the sum of eccentricity and absolute radius
//! difference. The reference trim does not limit the move. Fixed grow may stop at a wall first.
Standard_EXPORT EvolutionData pushFaceTo(OcctKernel&             kernel,
                                         uint32_t                body,
                                         uint32_t                moving,
                                         uint32_t                reference,
                                         double                  tolerance,
                                         const std::vector<int>& hashes,
                                         int                     bound,
                                         PushFaceOptions         options = {});

//! Give `moving` the support of `reference`. At a constant normal distance this is pushFaceTo
//! with `grow`, so Fixed can stop at an intervening wall. Otherwise a plane or nonperiodic
//! spline replaces the support as replaceFaceSupport does, without a change of topology.
//! A U- or V-periodic spline reference raises unsupported_geometry even if trimmed off the seam.
Standard_EXPORT EvolutionData matchFace(OcctKernel&             kernel,
                                        uint32_t                body,
                                        uint32_t                moving,
                                        uint32_t                reference,
                                        double                  tolerance,
                                        const std::vector<int>& hashes,
                                        int                     bound,
                                        FaceGrow                grow = FaceGrow::None);

//! Taper `faces` by `angle` (radians) about their intersection with the
//! neutral plane
//! (`planeOrigin`, `planeNormal`). Material is removed on the `pullDirection`
//! side of the plane for a positive angle and added for a negative one.
Standard_EXPORT EvolutionData draftFaces(OcctKernel&                  kernel,
                                         uint32_t                     shape,
                                         const std::vector<uint32_t>& faces,
                                         double                       angle,
                                         Vec3                         pullDirection,
                                         Vec3                         planeOrigin,
                                         Vec3                         planeNormal,
                                         const std::vector<int>&      hashes,
                                         int                          bound);

//! `draftFaces` about the plane of the planar face `neutralFace`, moved by `neutralOffset` along
//! its outer normal. The pull direction is that normal, or the outer normal of the planar face
//! `pullFace` where one is given.
Standard_EXPORT EvolutionData draftFacesFromReference(OcctKernel&                  kernel,
                                                      uint32_t                     body,
                                                      const std::vector<uint32_t>& faces,
                                                      double                       angle,
                                                      uint32_t                     neutralFace,
                                                      const std::vector<int>&      hashes,
                                                      int                          bound,
                                                      double   neutralOffset = 0.,
                                                      uint32_t pullFace      = 0);

//! `draftFaces` about the plane across `pull` that holds the edge or wire `curve`, which stays
//! where it is on a wall it lies on. Fails where the curve does not lie in one such plane.
Standard_EXPORT EvolutionData draftFacesAboutCurve(OcctKernel&                  kernel,
                                                   uint32_t                     body,
                                                   const std::vector<uint32_t>& faces,
                                                   double                       angle,
                                                   uint32_t                     curve,
                                                   Vec3                         pull,
                                                   const std::vector<int>&      hashes,
                                                   int                          bound);

//! Remove `faces` from a solid and close the gap by extending their
//! neighbours.
Standard_EXPORT EvolutionData defeature(OcctKernel&                  kernel,
                                        uint32_t                     shape,
                                        const std::vector<uint32_t>& faces,
                                        const std::vector<int>&      hashes,
                                        int                          bound);

//! Fillet with a radius that varies along each edge. Edge i takes `lawSizes[i]`
//! consecutive (parameter, radius) pairs from `laws`; the parameter runs from 0
//! at the start of the edge's curve to 1 at its end.
Standard_EXPORT EvolutionData filletVariable(OcctKernel&                  kernel,
                                             uint32_t                     shape,
                                             const std::vector<uint32_t>& edges,
                                             const std::vector<int>&      lawSizes,
                                             const std::vector<double>&   laws,
                                             const std::vector<int>&      hashes,
                                             int                          bound);

//! Scale each world axis about a fixed center, reporting the actual OCCT face
//! history.
Standard_EXPORT EvolutionData scaleAxes(OcctKernel&             kernel,
                                        uint32_t                shape,
                                        Vec3                    factors,
                                        Vec3                    center,
                                        const std::vector<int>& hashes,
                                        int                     bound);

//! All bounded cells of coplanar curves, including intersections and nested
//! loops.
Standard_EXPORT EvolutionData regions(OcctKernel&                  kernel,
                                      const std::vector<uint32_t>& curves,
                                      Vec3                         origin,
                                      Vec3                         normal,
                                      double                       tolerance);

//! Signed volume using adaptive integration of curved faces.
Standard_EXPORT double volume(OcctKernel& kernel, uint32_t shape);
//! Volume by OpenCascade's fixed quadrature, without an error bound.
Standard_EXPORT double volumeEstimate(OcctKernel& kernel, uint32_t shape);
//! Area by OpenCascade's fixed quadrature, without an error bound.
Standard_EXPORT double surfaceAreaEstimate(OcctKernel& kernel, uint32_t shape);
//! A box of the exact geometry: xmin, ymin, zmin, xmax, ymax, zmax. Fails on a shape without
//! geometry.
Standard_EXPORT std::vector<double> boundingBox(OcctKernel& kernel, uint32_t shape);
//! What the face separation pre-pass proves of a shape (BRepSurfaceExt_FaceSeparation.hxx): its
//! face pairs (each face with itself included), those proven, its faces, those a check still needs,
//! and the parts it checks them in.
Standard_EXPORT std::vector<double> faceSeparation(OcctKernel& kernel, uint32_t shape);
//! The face separation pre-pass checked: its proven pairs, those that do meet, aborted checks,
//! and whether the shape crosses itself with the pre-pass and without (1 or 0 each).
Standard_EXPORT std::vector<double> faceSeparationAudit(OcctKernel& kernel, uint32_t shape);
//! The signed volume by adaptive integration, then 1 where every face converged, else 0.
Standard_EXPORT std::vector<double> volumeResult(OcctKernel& kernel, uint32_t shape);
//! The area by adaptive integration, then 1 where every face converged, else 0.
Standard_EXPORT std::vector<double> surfaceAreaResult(OcctKernel& kernel, uint32_t shape);
//! The area centroid: the facade's, except of faces of a support other than a plane, cylinder,
//! cone, sphere or torus trimmed to less than their parameter rectangle, which are integrated
//! over their trim only.
Standard_EXPORT std::vector<double> surfaceCenter(OcctKernel& kernel, uint32_t shape);
//! The area by adaptive integration.
Standard_EXPORT double surfaceArea(OcctKernel& kernel, uint32_t shape);

//! Position, unit tangent and curvature vector, in groups of nine, from
//! topological edge start.
Standard_EXPORT std::vector<double> curvature(OcctKernel&                kernel,
                                              uint32_t                   edge,
                                              const std::vector<double>& parameters);

//! Hollow the entire solid without opening its outer skin.
Standard_EXPORT EvolutionData hollow(OcctKernel&             kernel,
                                     uint32_t                shape,
                                     double                  thickness,
                                     double                  tolerance,
                                     const std::vector<int>& hashes,
                                     int                     bound);

//! A shape-preserving edit of each edge of `wire`: its degree raised by `amount` (at most 24),
//! its poles doubled, or redundant edges merged within `tolerance`.
Standard_EXPORT EvolutionData refineCurve(OcctKernel&     kernel,
                                          uint32_t        wire,
                                          CurveRefinement mode,
                                          int             amount,
                                          double          tolerance);

//! A B-spline face through a `rows` by `columns` grid of `coordinates` (x, y, z in turn, by row).
//! Fails where it misses `tolerance`.
Standard_EXPORT EvolutionData surfaceThroughGrid(OcctKernel&                kernel,
                                                 const std::vector<double>& coordinates,
                                                 int                        rows,
                                                 int                        columns,
                                                 double                     tolerance);
//! A face filling the closed `wire`. Fails where it misses the boundary by more than `tolerance`.
Standard_EXPORT EvolutionData fillBoundary(OcctKernel& kernel, uint32_t wire, double tolerance);

//! Inter-span continuity of a spatial constrained surface. Both choices preserve a plane.
enum class ConstrainedOptimize
{
  Performance = 0,
  Smoothness  = 1
};

//! One rectangular face through the picked positions. Lengths are in model units.
//! An angle in (0, 180] degrees bounds spline-to-plate normal error at spatial contacts.
//! The margin extends each side. Zero direction selects the longest chord of the picks.
Standard_EXPORT EvolutionData constrainedSurface(OcctKernel&              kernel,
                                                 const std::vector<Vec3>& points,
                                                 double                   tolerance,
                                                 double                   angleDegrees,
                                                 ConstrainedOptimize      optimize,
                                                 double                   margin    = 0.05,
                                                 Vec3                     direction = {});

//! A boundary edge asked for G2 that gives up its face's bend towards a corner where the face
//! next to it bends differently (see "G2 at a corner" in BRepPatchExt.md). Index 0 is the end at
//! the edge's lower curve parameter, 1 the other. Within `length` of the corner the bend asked is
//! released: it runs from the one bend a surface can have at the corner to the face's own.
//! `disagreement` is the curvature by which the two differ at the corner, and `missed` the
//! largest share of the curvature by which the patch misses the face's own bend in that stretch.
//! `held` is that share on the rest of the edge, where the face's bend is asked and met. An end
//! whose corner asks for no release has zeros.
struct PatchRelease
{
  int    edge            = 0; //!< Index of the boundary edge in the input.
  double length[2]       = {0, 0};
  double disagreement[2] = {0, 0};
  double missed[2]       = {0, 0};
  double held            = 0;
};

//! What `patch` built and how it measures: the construction (0 a plane, 1 the Coons patch of
//! four sides, 2 four sides fitted, 3 a trimmed fitted surface, 4 OpenCascade's plate), the
//! degrees and the pole counts in u and v; then per boundary edge the largest gap, angle in
//! degrees, share and difference of curvature; then the largest gap per guide and per point.
struct PatchResult
{
  EvolutionData       evolution;
  std::vector<double> values;
  //! The edges whose curvature is released near a corner, in input order; none where every
  //! corner's faces bend alike.
  std::vector<PatchRelease> releases;
  //! How far the next finer net lay from the one delivered, as a share of the loop's size,
  //! where the two agreed (within a thousandth of the size). Empty for a surface that is
  //! constructed and not fitted, and for a fitted one that no finer net confirmed: that one
  //! meets the limits and is not shown to be near the fairest surface that does.
  std::optional<double> finerFit;
  //! The readings of BRepPatchExt_Fairness.hxx on the face, where `PatchControls::fairnessGrid`
  //! asks for them: diagnostics, which no fill is refused on.
  std::optional<FillFairness> fairness;
  //! Free ends whose outward tangent projects onto a planar rim, in input order.
  //! Each reading names the end and edge and gives the arrival height and angle.
  std::vector<std::string> guideEnds;
};

//! How `patch` constructs the face.
enum class PatchMethod
{
  Auto   = 0, //!< its own choice
  Fitted = 1, //!< never the plane's shortcut
  Plate  = 2, //!< OpenCascade's plate
  Planar = 3  //!< a plane; refused where none meets what is asked
};

//! Whether the face is made of four sides untrimmed.
enum class PatchQuad
{
  Auto = -1,
  Off  = 0,
  On   = 1
};

//! The flow of the face's parameters at its sides.
enum class PatchFlow
{
  Natural  = 0,
  Normal   = 1,
  Next     = 2,
  Adjacent = 3
};

//! The least number of fitted spans: Auto none, High 10, Max 16.
enum class PatchQuality
{
  Auto = 0,
  High = 1,
  Max  = 2
};

//! Controls on this fill; the defaults keep Patch's established automatic construction.
struct PatchControls
{
  PatchQuad    quad    = PatchQuad::Auto;
  PatchFlow    flow    = PatchFlow::Natural;
  PatchQuality quality = PatchQuality::Auto;
  bool         trim    = true;
  bool         open    = false; //!< Auto/Fitted may bridge free ends, with affine UV gap trims.
  int fairnessGrid     = 0; //!< Cells each way (16 to 2048) for PatchResult::fairness; 0 for none.
};

//! One face inside the closed loop of `edges`. `supports[i]` is the face that edge i is to be
//! smooth with to `orders[i]` (0, 1 or 2 for G0 to G2), or 0 for none; `guides` are edges and
//! `points` coordinates in threes that the face is to pass through. Fails where what it built
//! is measured to miss `tolerance`, `g1Degrees` or `g2Share`. On a planar rim a supported
//! positional edge whose face stands across the rim's plane bounds the leaving angle by that
//! face's tangent plane and the nearby fill by that face continued, within the angular and
//! positional tolerances: a fill that leaves such an edge outward is refused, whatever
//! constructed it. Between
//! a free guide end and the rim corner it points toward, the sampled interior curvature may
//! reach four times the larger of the usual reference and the input-derived guide section curvature.
Standard_EXPORT PatchResult patch(OcctKernel&                  kernel,
                                  const std::vector<uint32_t>& edges,
                                  const std::vector<uint32_t>& supports,
                                  const std::vector<int>&      orders,
                                  const std::vector<uint32_t>& guides,
                                  const std::vector<double>&   points,
                                  double                       tolerance,
                                  double                       g1Degrees,
                                  double                       g2Share,
                                  PatchMethod                  method,
                                  double                       flatness = -1,
                                  const PatchControls&         controls = {});

//! One solid from a connected group of faces or shells with holes: a free inner trim of a face
//! is filled on that face's own surface, every other closed free rim by a G0 `patch`. Fails as a
//! whole where a rim is open, a hole cannot be filled or the result is not one valid solid.
Standard_EXPORT EvolutionData patchSheetHoles(OcctKernel&                  kernel,
                                              const std::vector<uint32_t>& sheets,
                                              double                       tolerance);

//! The sheet `base` with its free rim `rimEdges` closed by the part of the sheet `target` that
//! the rim bounds (Patch's Trim to hole); a solid where that closes it. Fails where the rim does
//! not lie on the target within `tolerance` or bounds no single part of it.
Standard_EXPORT EvolutionData patchTrimToHole(OcctKernel&                  kernel,
                                              uint32_t                     base,
                                              const std::vector<uint32_t>& rimEdges,
                                              uint32_t                     target,
                                              double                       tolerance);

//! How fair a face is, sampled `samples` times each way over its parameters: its area; the
//! integral of the squared principal curvatures; the integral of the squared change of the
//! principal curvatures per length, times the area; and the largest curvature. The second and
//! third are plain numbers, the same at every scale.
Standard_EXPORT std::vector<double> faceFairness(OcctKernel& kernel, uint32_t face, int samples);

//! Scale U,V,N and offset U,V in normalized coordinates, N in model units.
struct BodyDeformSettings
{
  Vec3 scale{1., 1., 1.}, offset{0., 0., 0.};
  bool swapUV = false, mirror = false, flipNormal = false, reblend = false;
};
struct DeformResult;
//! Carry a body between two faces or from a straight reference curve to a planar target curve.
//! Reblend raises unsupported_geometry. Spline targets can also exceed a per-direction pole
//! limit based on control-net length, turning and fit tolerance (at least 21 poles allowed).
//! BRepSurfaceExt_DeformUvn.hxx defines the result and its fit diagnostics.
Standard_EXPORT DeformResult deformBodyWithSupports(OcctKernel&               kernel,
                                                    uint32_t                  body,
                                                    uint32_t                  reference,
                                                    uint32_t                  target,
                                                    const BodyDeformSettings& settings,
                                                    double                    tolerance,
                                                    const std::vector<int>&   hashes,
                                                    int                       bound);
//! Deform Curve in UVN: see BRepCurveExt_EditMore.cxx.
Standard_EXPORT EvolutionData deformCurveUVN(OcctKernel& kernel,
                                             uint32_t    wire,
                                             uint32_t    reference,
                                             uint32_t    target,
                                             Vec3        scale,
                                             Vec3        offset,
                                             bool        swapUV,
                                             bool        mirror,
                                             bool        flipNormal,
                                             double      tolerance);

//! Rebuild an open curve as one spline that is near it and smooth, by `weight` (above 0, at
//! most 1: 1 is nearest): see BRepCurveExt_EditMore.cxx.
Standard_EXPORT EvolutionData
  rebuildCurveWeighted(OcctKernel& kernel, uint32_t wire, int degree, int count, double weight);

//! Give each spline edge that uses a part of its curve a spline of exactly that part.
Standard_EXPORT EvolutionData untrimCurve(OcctKernel& kernel, uint32_t wire);

//! `projectCurve` with what is hidden from the curve left out.
Standard_EXPORT EvolutionData
  projectCurveVisible(OcctKernel& kernel, uint32_t wire, uint32_t body, Vec3 direction, bool both);

//! Sweep along a smooth open path using twist (radians) and end scale, or neutral settings
//! with guides. One guide translates the profile, two use guideMethod, and three
//! noncollinear contacts define an affine map. Guides limit the sweep to their shared extent.
Standard_EXPORT EvolutionData sweepFramed(OcctKernel&                  kernel,
                                          uint32_t                     profile,
                                          uint32_t                     path,
                                          double                       twist,
                                          double                       scale,
                                          const std::vector<uint32_t>& guides,
                                          GuideMethod                  guideMethod,
                                          double                       tolerance,
                                          bool                         solid);

//! Interpolate bounded section wires, optionally starting or ending at a vertex (0 omits it).
//! Smooth compatible sections use natural cubics. Repeat the first wire for a C2 loop.
Standard_EXPORT EvolutionData skinThrough(OcctKernel&                  kernel,
                                          const std::vector<uint32_t>& sections,
                                          uint32_t                     startVertex,
                                          uint32_t                     endVertex,
                                          bool                         solid,
                                          bool                         ruled);

//! A directed interval of an edge or wire. Zero point handles retain the oriented ends.
struct LoftRange
{
  uint32_t profile;
  uint32_t startPoint = 0;
  uint32_t endPoint   = 0;
  bool     reverse    = false;
};

struct LoftOptions
{
  bool solid    = false;
  bool ruled    = false;
  bool loop     = false; //!< C2 loop sheet through three or more distinct sections
  bool simplify = false; //!< coplanar spline control hulls allow plane replacement and merging
};

//! Crop each ordered section to its picked points, then loft the retained edges.
Standard_EXPORT EvolutionData skinSections(OcctKernel&                   kernel,
                                           const std::vector<LoftRange>& sections,
                                           const LoftOptions&            options,
                                           double                        tolerance);

struct LoftEnd
{
  uint32_t profile;
  uint32_t support = 0;
  int      order   = 0;
  double   tension = 1.;
};

//! A sheet between two supported boundary edges (independent G0/G1/G2 and tension),
//! two free positional curves, or a solid between two single-wire planar cap faces.
//! On parallel, separated straight rails with planar supports, G2 at both ends fails with
//! no_solution if the tension cannot be certified to give forward travel across the strip.
Standard_EXPORT EvolutionData skinBetween(OcctKernel& kernel,
                                          LoftEnd     first,
                                          LoftEnd     last,
                                          double      tolerance);

//! Continuity and arc-length derivatives, scaled by chord length, at a bridge vertex.
struct LoftVertex
{
  uint32_t vertex;
  uint32_t edge         = 0;
  int      order        = 0;
  double   speed        = 1.;
  double   acceleration = 0.;
  double   jerk         = 0.;
};

//! An edge joining two vertices, continuing their incident edges to G0, G1, G2 or G3.
Standard_EXPORT EvolutionData skinBridgeVertices(OcctKernel& kernel,
                                                 LoftVertex  first,
                                                 LoftVertex  last,
                                                 double      tolerance);

//! A skin through two or more profiles along two or more guides, each an edge or a wire, as a
//! Gordon surface; with `solid`, closed flat end profiles are capped. See BRepSkinExt_Gordon.cxx.
//! A vertex profile is unsupported for guided lofts.
Standard_EXPORT EvolutionData skinGordon(OcctKernel&                  kernel,
                                         const std::vector<uint32_t>& profiles,
                                         const std::vector<uint32_t>& guides,
                                         bool                         solid,
                                         double                       tolerance);

//! A sheet through ordered open profiles and guides. Trim each flagged family at
//! the outer crossings. Kept guide tails preserve the side set by the first profile and
//! profile order. Refuses a grid when both retained families overhang.
Standard_EXPORT EvolutionData skinTrimmed(OcctKernel&                  kernel,
                                          const std::vector<uint32_t>& profiles,
                                          const std::vector<uint32_t>& guides,
                                          double                       tolerance,
                                          bool                         trimGuides   = true,
                                          bool                         trimProfiles = true);

//! Interpolate open profiles and guides crossing them in the same order.
//! Each guide uses its mean profile arc fraction. Between guides, interpolate offsets
//! with zero slope at each end.
Standard_EXPORT EvolutionData skinGuided(OcctKernel&                  kernel,
                                         const std::vector<uint32_t>& profiles,
                                         const std::vector<uint32_t>& guides,
                                         double                       tolerance);

//! Edges on a face of a body along lines of constant u or v: see BRepBooleanExt_ImprintMore.cxx.
Standard_EXPORT EvolutionData isoparamEdges(OcctKernel&                kernel,
                                            uint32_t                   shape,
                                            uint32_t                   face,
                                            bool                       alongU,
                                            const std::vector<double>& parameters,
                                            bool                       subdivide,
                                            double                     tolerance,
                                            const std::vector<int>&    hashes,
                                            int                        bound);

//! Imprint curves on a body by a direction or along the faces' normals, optionally without
//! what is hidden, and with loose ends carried on to the faces' edges or the body's free edges:
//! see BRepBooleanExt_ImprintMore.cxx and BRepBooleanExt_ImprintCompletion.md.
Standard_EXPORT EvolutionData imprintCurves(OcctKernel&                  kernel,
                                            uint32_t                     shape,
                                            const std::vector<uint32_t>& curves,
                                            ImprintMethod                method,
                                            Vec3                         direction,
                                            bool                         both,
                                            bool                         hideOccluded,
                                            ImprintCompletion            completion,
                                            const std::vector<int>&      hashes,
                                            int                          bound);

//! What imprintBodies made of each body, with its own face history. `tool.resultId` is 0 where
//! the tool was not imprinted.
struct BodyImprintResult
{
  EvolutionData target;
  EvolutionData tool;
};

//! Divide the faces of `target`, and with `imprintTool` of `tool`, along the edges in which the
//! faces of the two bodies cross. A completion of Extend carries the loose ends of those edges
//! on as completeEdges does, within `tolerance`. Each requested body must gain a face edge
//! or the operation raises no_solution. See BRepBooleanExt_ImprintBodies.md.
Standard_EXPORT BodyImprintResult imprintBodies(OcctKernel&             kernel,
                                                uint32_t                target,
                                                uint32_t                tool,
                                                ImprintCompletion       completeTarget,
                                                bool                    imprintTool,
                                                ImprintCompletion       completeTool,
                                                double                  tolerance,
                                                const std::vector<int>& hashes,
                                                int                     bound);

//! Complete Edge: the loose ends of edges inside faces run on across their faces until they
//! meet an edge, and the body is split along them: see BRepBooleanExt_ImprintMore.cxx.
Standard_EXPORT EvolutionData completeEdges(OcctKernel&                  kernel,
                                            uint32_t                     shape,
                                            const std::vector<uint32_t>& edges,
                                            double                       tolerance,
                                            const std::vector<int>&      hashes,
                                            int                          bound);

//! Merge same-domain faces and edges of a body. An empty selection permits all merges.
//! Selected edges and edges incident to selected faces may be dissolved, with face history.
Standard_EXPORT EvolutionData cleanTopology(OcctKernel&                  kernel,
                                            uint32_t                     shape,
                                            const std::vector<uint32_t>& selected,
                                            const std::vector<int>&      hashes,
                                            int                          bound);

//! Every face of a solid moved by `distance` along its outward normal (negative: inwards).
//! Faces that the distance shrinks to nothing are removed first; a face that is too tight in
//! part only is refused, naming it.
Standard_EXPORT EvolutionData offsetSolid(OcctKernel&             kernel,
                                          uint32_t                shape,
                                          double                  distance,
                                          double                  tolerance,
                                          OffsetJoin              join,
                                          const std::vector<int>& hashes,
                                          int                     bound);

//! The faces of a body split along curves that lie on them, and only those faces (the Knife):
//! see BRepBooleanExt_ImprintMore.cxx.
Standard_EXPORT EvolutionData splitOnFaces(OcctKernel&                  kernel,
                                           uint32_t                     shape,
                                           const std::vector<uint32_t>& curves,
                                           double                       tolerance,
                                           const std::vector<int>&      hashes,
                                           int                          bound);

//! Spatial radius stations and directed limits along selected tangent contours.
Standard_EXPORT EvolutionData filletStations(OcctKernel&                  kernel,
                                             uint32_t                     shape,
                                             const std::vector<uint32_t>& edges,
                                             double                       radius,
                                             const std::vector<uint32_t>& stationEdges,
                                             const std::vector<double>&   stations,
                                             const std::vector<uint32_t>& limitEdges,
                                             const std::vector<double>&   limits,
                                             const std::vector<int>&      hashes,
                                             int                          bound);

//! Section and transport settings for pipe. Lengths use model units, angles radians.
struct PipeOptions
{
  double      diameter    = 1;
  int         vertexCount = 0; //!< Zero for a circle, otherwise at least three.
  double      thickness   = 0; //!< Positive grows a wall outward from the nominal section.
  double      angle = 0, twist = 0;
  double      start = 0, end = 1, scale = 1;
  Vec3        referenceDirection{}; //!< Projected start X direction, or zero for OCCT's frame.
  uint32_t    customProfile = 0;    //!< Edge, wire or region in the first trimmed start plane.
  SweepCorner corner        = SweepCorner::Right;
};

//! Sweep each oriented path between its start and end arc-length fractions. Each path needs
//! a nondegenerate edge. Multiple material regions are separate compound children in path order.
//! Open custom sections make sheets. End scale and twist require an open path when nondefault.
//! For a twisted custom section each boundary's linear centroid must have its unique closest
//! path point at the trimmed start, and any boundary plane used for placement must contain it.
Standard_EXPORT EvolutionData pipe(OcctKernel&                  kernel,
                                   const std::vector<uint32_t>& paths,
                                   const PipeOptions&           options,
                                   double                       tolerance);

//! Settings of a sweep. The twist is in radians; the scale is the size at the path's end.
struct SweepOptions
{
  double                twist = 0, scale = 1;
  SweepCorner           corner   = SweepCorner::Right;
  bool                  parallel = false, solid = false;
  bool                  simplify = false; //!< Spline faces that are flat become trimmed planes.
  std::vector<uint32_t> guides;
  GuideMethod           guideMethod = GuideMethod::Point;
};

//! A `profile` wire swept along a `path` wire: by sweepFramed with a twist or guides, else by
//! sweepSection. A framed solid request fails if capping or the self-interference check fails.
//! See dox/extensions/operations/BRepSkinExt_Sweep.md.
Standard_EXPORT EvolutionData sweep(OcctKernel&         kernel,
                                    uint32_t            profile,
                                    uint32_t            path,
                                    const SweepOptions& options,
                                    double              tolerance);

//! A planar `profile` swept along `path`, scaled evenly to `scale` at its end; with `parallel`,
//! the sections stay parallel to the profile. Fails on a profile that is not planar.
Standard_EXPORT EvolutionData sweepSection(OcctKernel& kernel,
                                           uint32_t    profile,
                                           uint32_t    path,
                                           double      scale,
                                           SweepCorner corner,
                                           bool        parallel,
                                           bool        solid,
                                           double      tolerance);
//! One `face` of a body divided by `curves` clipped to it. Fails where they lie outside the face
//! or do not divide it.
Standard_EXPORT EvolutionData splitFaceEdges(OcctKernel&                  kernel,
                                             uint32_t                     shape,
                                             uint32_t                     face,
                                             const std::vector<uint32_t>& curves,
                                             double                       tolerance,
                                             const std::vector<int>&      hashes,
                                             int                          bound);

} // namespace BRepExt
