// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepPatchExt_Fill.hxx>
#include <GeomAlgoExt_ModelTolerance.hxx>

#include <BRepAlgoExt_PatchLoop.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <GeomAlgoExt_PatchRim.hxx>
#include <GeomAlgoExt_Phase.hxx>

#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFill_Filling.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <ShapeAnalysis_Surface.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>

// Sewing can change a supported edge's p-curve. The sewn contact check measures
// the joint delivered by that operation.

namespace BRepExt
{
namespace
{

//! The plate's tolerances: of distance in its parameters and in space, as a share of the
//! loop's size, of angle in radians and of curvature. As tight as asked anywhere in this
//! kernel, whatever the limits: the plate is measured like the others afterwards. Chosen.
constexpr double plateLength = 1e-7, plateAngle = 1e-5, plateCurvature = 1e-4;

using namespace patch_fill;

Side sideOf(const TopoDS_Shape& shape, const TopoDS_Shape& face, int order, int input)
{
  if (shape.ShapeType() != TopAbs_EDGE || BRep_Tool::Degenerated(TopoDS::Edge(shape)))
    fail(op, invalid_input, "the boundary and the guides must be edges");
  if (order < 0 || order > 2)
    fail(op, invalid_input, "continuity is 0 (G0), 1 (G1) or 2 (G2)");
  Side side;
  side.input = input;
  side.edge  = TopoDS::Edge(shape);
  side.order = order;
  if (order > 0 && face.IsNull())
    fail(op, invalid_input, "G1 and G2 need the face that the edge is to be smooth with");
  if (!face.IsNull())
  {
    if (face.ShapeType() != TopAbs_FACE)
      fail(op, invalid_input, "a support must be a face");
    // The edge as its face holds it: a seam has two parameter curves, told apart by that.
    bool found = false;
    for (TopExp_Explorer it(face, TopAbs_EDGE); it.More() && !found; it.Next())
      if (it.Current().IsSame(shape))
      {
        side.edge = TopoDS::Edge(it.Current());
        found     = true;
      }
    // An edge laid on the face's surface is held to it too (a patch for another operation,
    // whose new edges are not yet the face's).
    if (!found && side.order > 0)
    {
      double first, last;
      found = !BRep_Tool::CurveOnSurface(side.edge, TopoDS::Face(face), first, last).IsNull();
    }
    if (!found && side.order > 0)
      fail(op, invalid_input, "an edge must belong to the face it is to be smooth with");
    if (found)
    {
      side.support = TopoDS::Face(face);
      double first, last;
      side.onHeld = BRep_Tool::CurveOnSurface(side.edge, TopoDS::Face(face), first, last);
      if (!side.onHeld.IsNull())
        side.held = BRep_Tool::Surface(TopoDS::Face(face));
    }
  }
  side.curve = BRep_Tool::Curve(side.edge, side.from, side.to);
  if (side.curve.IsNull())
    fail(op, invalid_input, "an edge has no curve in space");
  side.length = GCPnts_AbscissaPoint::Length(GeomAdaptor_Curve(side.curve), side.from, side.to);
  for (TopExp_Explorer it(side.edge, TopAbs_VERTEX); it.More(); it.Next())
    side.slack = std::max(side.slack, BRep_Tool::Tolerance(TopoDS::Vertex(it.Current())));
  return side;
}

Side sideOf(const OcctKernel& kernel, uint32_t id, uint32_t supportId, int order, int input)
{
  return sideOf(get(kernel, id), supportId ? get(kernel, supportId) : TopoDS_Shape(), order, input);
}

Built plate(const Asked& asked)
{
  int order = 0;
  for (const Side& side : asked.sides)
    order = std::max(order, side.order);
  // As tight as it is asked anywhere in this kernel, whatever the limits here: it is measured
  // like the others afterwards.
  BRepFill_Filling fill(order + 2 > 3 ? order + 2 : 3,
                        30,
                        3,
                        false,
                        plateLength * asked.size,
                        plateLength * asked.size,
                        plateAngle,
                        plateCurvature,
                        8,
                        64);
  for (const Side& side : asked.sides)
    // The plate takes the order as a number, 0 to 2, not as the enumeration's G2.
    if (side.order > 0)
      fill.Add(side.edge, side.support, static_cast<GeomAbs_Shape>(side.order));
    else
      fill.Add(side.edge, GeomAbs_C0);
  for (const Side& guide : asked.guides)
    fill.Add(guide.edge, GeomAbs_C0, false);
  for (const gp_Pnt& point : asked.points)
    fill.Add(point);
  fill.Build();
  if (!fill.IsDone())
    fail(op, no_solution, "the plate found no surface");
  return {4, fill.Face(), measureAll(BRep_Tool::Surface(fill.Face()), asked)};
}

//! Periodic spline sides and guides that close, on a private copy quantised to a lattice: their
//! poles to a millionth of the positional tolerance at most, their knots and ends to a binary
//! step of the parameter; `canonical` is set where any is.
void quantizePeriodic(Asked& asked, bool& canonical)
{
  for (auto* sides : {&asked.sides, &asked.guides})
    for (Side& side : *sides)
    {
      if (!side.held.IsNull())
        continue;
      auto curve = occ::down_cast<Geom_BSplineCurve>(side.curve);
      if (curve.IsNull() || !curve->IsPeriodic()
          || side.at(0).Distance(side.at(1)) > asked.limits.g0)
        continue;
      const double parameterStep =
        std::ldexp(1.0, std::ilogb(std::max(1.0, std::abs(curve->LastParameter()))) - 38);
      bool separated = true;
      for (int i = 2; i <= curve->NbKnots(); ++i)
        separated = separated && curve->Knot(i) - curve->Knot(i - 1) > 16 * parameterStep;
      if (!separated)
        continue; // Never merge a narrow knot interval by rounding.
      curve        = occ::down_cast<Geom_BSplineCurve>(curve->Copy());
      double scale = 1;
      for (int i = 1; i <= curve->NbPoles(); ++i)
        for (int axis = 1; axis <= 3; ++axis)
          scale = std::max(scale, std::abs(curve->Pole(i).Coord(axis)));
      const double step =
        std::min(std::ldexp(1.0, std::ilogb(scale) - 38), asked.limits.g0 * privateCopyShare);
      for (int i = 1; i <= curve->NbPoles(); ++i)
      {
        gp_Pnt point = curve->Pole(i);
        for (int axis = 1; axis <= 3; ++axis)
          point.SetCoord(axis, std::round(point.Coord(axis) / step) * step);
        curve->SetPole(i, point);
      }
      for (int i = 1; i <= curve->NbKnots(); ++i)
        curve->SetKnot(i, std::round(curve->Knot(i) / parameterStep) * parameterStep);
      side.from   = std::round(side.from / parameterStep) * parameterStep;
      side.to     = std::round(side.to / parameterStep) * parameterStep;
      side.curve  = curve;
      side.length = GCPnts_AbscissaPoint::Length(GeomAdaptor_Curve(curve),
                                                 std::min(side.from, side.to),
                                                 std::max(side.from, side.to));
      canonical   = true;
    }
}

Built fitsInTurn(const Asked& asked, const Frame& frame)
{
  auto built = splineContinuation(asked);
  if (!built)
    built = toroidal(asked, frame);
  if (!built)
    built = spherical(asked, frame);
  if (!built)
    built = ruledRound(asked, frame);
  std::optional<Built> rotatingQuad;
  if (!built && asked.guides.empty() && asked.points.empty() && asked.sides.size() == 4)
  {
    built = foursided(asked, frame);
    // Retain the established graph preference where a quad turns rapidly.
    // This is candidate ordering, not a fold proof. A regular rotating quad
    // remains available when the preferred trimmed construction cannot deliver.
    if (built && built->measured.within && insideFault(built->face, 0, {}, false))
    {
      if (!insideFault(built->face, 0))
        rotatingQuad = built;
      built.reset();
    }
  }
  if (built && built->measured.within)
    return std::move(*built);
  try
  {
    Built fitted = overPlane(asked, frame);
    if (fitted.measured.within || !rotatingQuad)
      return fitted;
  }
  catch (const Failure& failure)
  {
    if (failure.reason == "cancelled" || !rotatingQuad)
      throw;
  }
  return std::move(*rotatingQuad);
}

Built constructFill(const Asked& asked, const Frame& frame, PatchMethod method)
{
  const PatchControls& controls = asked.controls;
  // A plane in the mean-plane coordinates has orthogonal UV everywhere, so all
  // nonquad flow choices described as Normal can be satisfied exactly there.
  if (method == PatchMethod::Planar)
  {
    // Construct the plane from the rim. Measure the original contacts at their requested orders.
    Asked rim = asked;
    for (Side& side : rim.sides)
      side.order = 0;
    const auto face = planar(rim, frame);
    if (!face)
      fail(op, no_solution, "the boundary cannot be filled by a plane");
    return {0, *face, measureAll(BRep_Tool::Surface(*face), asked)};
  }
  const auto plane = method == PatchMethod::Auto && controls.quad != PatchQuad::On
                       ? planar(asked, frame)
                       : std::nullopt;
  // With Quad off, Next and Adjacent refit the natural surface in its conformal chart.
  const bool conformal = controls.flow >= (controls.open ? PatchFlow::Normal : PatchFlow::Next)
                         && controls.quad == PatchQuad::Off && !plane;
  if (controls.flow >= PatchFlow::Next && controls.quad != PatchQuad::On && !plane && !conformal)
    fail(op,
         unsupported_geometry,
         "Next and Adjacent UV flow are not implemented for this boundary; use Natural flow");
  Built built;
  if (plane)
    built = {0, *plane, measureAll(BRep_Tool::Surface(*plane), asked)};
  else if (method == PatchMethod::Plate)
  {
    built = plate(asked);
  }
  else if (controls.quad == PatchQuad::On)
  {
    auto quad = foursided(asked, frame);
    if (!quad || !quad->measured.within)
      fail(op,
           no_solution,
           quad ? quad->measured.worst : "the four sides cannot form an untrimmed quad");
    built = std::move(*quad);
  }
  else if (controls.flow > PatchFlow::Natural && !conformal)
  {
    fail(op,
         unsupported_geometry,
         "UV flow controls currently require four regular sides and Quad sided");
  }
  else if (asked.flatness >= 0 || controls.quad == PatchQuad::Off
           || controls.quality > PatchQuality::Auto)
  {
    built = overPlane(asked, frame);
  }
  else
  {
    built = fitsInTurn(asked, frame);
  }
  if (!built.measured.within && method != PatchMethod::Plate && !controls.open)
    if (auto quad = chainedQuad(asked, frame))
      built = std::move(*quad);
  if (conformal && built.measured.within && !built.measured.unkept)
    built = adjacent(asked, frame, built);
  return built;
}

//! The face measured again against the sides as they were given, before their quantised copies;
//! where the generic projector reads them coarser than the tolerance, from a refined seed.
void remeasureDelivered(Built& built, const Asked& input, const Asked& asked)
{
  Asked delivered    = input;
  delivered.size     = asked.size;
  const auto surface = BRep_Tool::Surface(built.face);
  built.measured     = measureAll(surface, delivered);
  if (!built.measured.within && !built.measured.unkept)
  {
    // The generic projector's absolute resolution can exceed the requested
    // physical tolerance. Refine its UV seed without moving the already-fitted
    // surface. Successful original measurements and all construction stay intact.
    try
    {
      ShapeAnalysis_Surface project(surface);
      bool                  finite = true;
      const Measured        refined =
        measureAll(surface,
                   delivered,
                   [&](const Side&, double, const gp_Pnt& point) -> std::optional<Place> {
                     const gp_XY seed =
                       project.ValueOfUV(point, BRepExt::tolerance::exactLength).XY();
                     const gp_XY uv = nearest(surface, seed, point);
                     if (!std::isfinite(uv.X()) || !std::isfinite(uv.Y())
                         || !std::isfinite(surface->Value(uv.X(), uv.Y()).Distance(point)))
                     {
                       finite = false;
                       return std::nullopt;
                     }
                     return Place{uv, false};
                   });
      if (finite && refined.within && !refined.unkept && refined.excess < built.measured.excess
          && std::all_of(refined.values.begin(), refined.values.end(), [](double value) {
               return std::isfinite(value);
             }))
        built.measured = refined;
    }
    catch (const Standard_Failure&)
    {
      // Retain the original typed refusal when projection is not regular.
    }
  }
}

Built checkedFill(Built              built,
                  const Asked&       asked,
                  const Asked&       input,
                  const std::string& eased,
                  PatchMethod        method)
{
  measureSpatialBoundary(built, input, true);
  // Where a corner was eased and nothing met, the corner is the reason.
  if (!eased.empty() && (built.measured.unkept || !built.measured.within))
    fail(op, unsupported_geometry, eased);
  if (built.measured.unkept)
    fail(op,
         no_solution,
         "the surface that meets the edges is not one to keep: " + built.measured.worst);
  if (!built.measured.within)
  {
    std::string reason = "no Patch candidate meets what was asked: " + built.measured.worst;
    if (const auto hint = guideEndHint(input, asked.size))
      reason += "; " + *hint;
    fail(op, no_solution, reason);
  }
  if (!BRepCheck_Analyzer(built.face).IsValid())
    fail(op, no_solution, "the patch is not a valid face");
  // Planes and unmodified Coons surfaces need only the fold check. Interior points
  // can also prescribe a bend tighter than the rim.
  const bool fitted = built.construction >= 2;
  if (const auto fault = insideFault(built.face,
                                     fitted && asked.points.empty() ? rimBend(asked) : 0,
                                     built.crossing))
  {
    if (!eased.empty())
      fail(op, unsupported_geometry, eased);
    fail(op, no_solution, "the surface that meets the edges is not one to keep: " + *fault);
  }

  // Whatever made the face: it leaves no supported positional edge of a planar rim outward of
  // the face next to it, read on the delivered trim as the fit reads it (see Skin).
  for (const SkinReading& bank : measureSkin(built.face, input.sides, input.limits))
  {
    const bool   angle = bank.degrees / input.limits.g1 > bank.distance / input.limits.g0;
    const double value = angle ? bank.degrees : bank.distance,
                 limit = angle ? input.limits.g1 : input.limits.g0;
    if (value > limit)
      fail(op,
           no_solution,
           "the surface that meets the edges is not one to keep: the fill leaves supported "
           "positional edge "
             + std::to_string(bank.side + 1) + " outward by " + number(value)
             + (angle ? " degrees" : " model units") + " (limit " + number(limit) + ")");
  }
  if (method != PatchMethod::Plate)
    verifySewn(built, asked);
  if (!asked.controls.trim)
  {
    const auto surface = BRep_Tool::Surface(built.face);
    if (occ::down_cast<Geom_BSplineSurface>(surface).IsNull())
      fail(op, unsupported_geometry, "Untrimmed output requires a bounded spline surface");
    built.face = BRepBuilderAPI_MakeFace(surface, Precision::Confusion()).Face();
    if (const auto fault = insideFault(built.face,
                                       fitted && asked.points.empty() ? rimBend(asked) : 0,
                                       built.crossing))
      fail(op, no_solution, "the untrimmed rectangle is not one to keep: " + *fault);
  }
  if (!BRepCheck_Analyzer(built.face).IsValid())
    fail(op, no_solution, "the untrimmed result is not a valid face");
  measureTrimmedInterior(built, input);
  return built;
}

Built fillFace(Asked asked, PatchMethod method)
{
  Asked input          = asked;
  bool  copyBudgetMiss = false;
  auto  placement =
    method != PatchMethod::Plate ? localSplineRim(asked, &copyBudgetMiss) : std::nullopt;
  gp_Trsf anchor;
  bool    anchored = false;
  if (!placement && copyBudgetMiss)
  {
    placement = rebasedSplineRim(asked, anchor);
    anchored  = placement.has_value();
  }
  bool canonical = placement.has_value();
  // Quantize before refinement decisions can amplify interpolation noise. Delivery
  // still measures the caller's curves.
  quantizePeriodic(asked, canonical);
  double perimeter = 0;
  for (const Side& side : asked.sides)
    perimeter += side.length;
  const std::vector<gp_Pnt> outline = polygon(asked.sides);
  const Frame               frame   = meanPlane(outline, perimeter);
  for (const gp_Pnt& point : outline)
    asked.size = std::max(asked.size, frame.origin.Distance(point) * 2);
  const int         smoothCorner = (method == PatchMethod::Auto || method == PatchMethod::Fitted)
                                     ? pointedSmoothCorner(asked, frame, outline)
                                     : -1;
  const std::string eased =
    agreeAtCorners(asked.sides, asked.limits, asked.size, asked.size / ladder[0], smoothCorner);
  // The delivered face is held to what the sides ask near their corners as well.
  for (size_t i = 0; i < input.sides.size(); ++i)
    std::copy_n(asked.sides[i].eases, 2, input.sides[i].eases);
  Built built;
  if (smoothCorner >= 0)
  {
    auto chart = overChart(asked, frame, smoothCorner);
    if (!chart)
      fail(op,
           no_solution,
           "the distinct limiting planes at the pointed corner require a collapsed end");
    built = std::move(*chart);
  }
  else
    built = constructFill(asked, frame, method);
  if (placement && built.measured.within && !built.measured.unkept)
  {
    built.face = TopoDS::Face(BRepBuilderAPI_Transform(built.face, *placement, true).Shape());
    if (anchored)
      built.face.Move(TopLoc_Location(anchor));
    const double size = asked.size;
    asked             = input;
    asked.size        = size;
  }
  if (canonical && built.measured.within && !built.measured.unkept)
    remeasureDelivered(built, input, asked);
  return checkedFill(std::move(built), asked, input, eased, method);
}

Built patchFace(Asked asked, PatchMethod method, std::vector<std::string>* ends = nullptr)
{
  PatchControls& controls = asked.controls;
  orderBoundary(asked.sides, asked.limits.g0, controls.open && method != PatchMethod::Plate);
  controls.open =
    std::any_of(asked.sides.begin(), asked.sides.end(), [](const Side& side) { return side.free; });
  std::string forcedTurn;
  const auto  arrivals =
    method == PatchMethod::Plate ? std::vector<std::string>{} : freeGuideEnds(asked, forcedTurn);
  if (ends)
    *ends = arrivals;
  if (!forcedTurn.empty())
    fail(op, no_solution, forcedTurn);
  // A gapped quad leaves its gap-side poles free. If it fails, the open chart can
  // still satisfy the same boundary.
  if (controls.open && controls.quad == PatchQuad::On && quadRuns(asked.sides, asked.limits.g1))
    try
    {
      return fillFace(asked, method);
    }
    catch (const Failure& failure)
    {
      if (failure.reason == "cancelled")
        throw;
    }
  if (controls.open)
    controls.quad = PatchQuad::Off;
  try
  {
    return fillFace(std::move(asked), method);
  }
  catch (const Failure& failure)
  {
    if (arrivals.empty()
        || (failure.reason != no_solution && failure.reason != unsupported_geometry))
      throw;
    std::string why = failure.message;
    for (const auto& arrival : arrivals)
      why += ". " + arrival;
    fail(op, failure.reason.c_str(), why, failure.shapes, failure.code.c_str(), failure.kind);
  }
}

PatchResult patchAsAsked(OcctKernel&                  kernel,
                         const std::vector<uint32_t>& edges,
                         const std::vector<uint32_t>& supports,
                         const std::vector<int>&      orders,
                         const std::vector<int>&      requested,
                         const std::vector<uint32_t>& guides,
                         const std::vector<double>&   points,
                         double                       tolerance,
                         double                       g1Degrees,
                         double                       g2Share,
                         PatchMethod                  method,
                         double                       flatness,
                         const PatchControls&         controls,
                         bool*                        deferredContacts)
{
  PatchPhase phase("total");
  if (edges.empty() || edges.size() > 64 || supports.size() != edges.size()
      || orders.size() != edges.size() || points.size() % 3 != 0 || method < PatchMethod::Auto
      || method > PatchMethod::Planar)
    fail(op,
         invalid_input,
         "one to 64 boundary edges, each with a support (or 0) and an order, are required");
  if (!(tolerance > 0) || !(g1Degrees > 0) || !(g2Share > 0)
      || !std::isfinite(tolerance + g1Degrees + g2Share))
    fail(op, invalid_input, "the tolerances must be positive and finite");
  if (!std::isfinite(flatness) || (flatness != -1 && (flatness < 0 || flatness > 1))
      || (flatness >= 0 && method == PatchMethod::Plate))
    fail(op, invalid_input, "Flatness must be in 0..1 and uses the variational solver");
  if (controls.quad < PatchQuad::Auto || controls.quad > PatchQuad::On
      || controls.flow < PatchFlow::Natural || controls.flow > PatchFlow::Adjacent
      || controls.quality < PatchQuality::Auto || controls.quality > PatchQuality::Max)
    fail(op, invalid_input, "invalid parameterization, flow or quality control");
  if (controls.fairnessGrid != 0 && (controls.fairnessGrid < 16 || controls.fairnessGrid > 2048))
    fail(op, invalid_input, "the fairness grid is 0 for none, or 16 to 2048 cells each way");
  if (method == PatchMethod::Planar
      && (flatness != -1 || controls.quad != PatchQuad::Auto || controls.flow != PatchFlow::Natural
          || controls.quality != PatchQuality::Auto || !controls.trim || controls.open))
    fail(op, invalid_input, "a planar patch takes the other controls at their defaults");
  if (method == PatchMethod::Plate
      && (controls.quad != PatchQuad::Auto || controls.flow != PatchFlow::Natural
          || controls.quality != PatchQuality::Auto || !controls.trim))
    fail(op, invalid_input, "parameterization, flow, quality and untrim controls use this solver");
  Asked asked{{}, {}, {}, {tolerance, g1Degrees, g2Share}, 0, flatness, controls};
  for (size_t i = 0; i < edges.size(); ++i)
  {
    asked.sides.push_back(sideOf(kernel, edges[i], supports[i], orders[i], static_cast<int>(i)));
    asked.sides.back().positionalBank = requested[i] == 0 && supports[i];
    if (asked.sides.back().positionalBank)
      asked.deferredContacts = deferredContacts;
  }
  for (size_t i = 0; i < guides.size(); ++i)
    asked.guides.push_back(sideOf(kernel, guides[i], 0, 0, static_cast<int>(i)));
  for (size_t i = 0; i < points.size(); i += 3)
  {
    if (!std::isfinite(points[i] + points[i + 1] + points[i + 2]))
      fail(op, invalid_input, "points must be finite");
    asked.points.emplace_back(points[i], points[i + 1], points[i + 2]);
  }
  FairnessRequest survey;
  if (controls.fairnessGrid != 0)
  {
    survey.tolerance = tolerance;
    survey.g1Degrees = g1Degrees;
    survey.g2Share   = g2Share;
    for (size_t i = 0; i < asked.sides.size(); ++i)
      survey.sides.push_back({asked.sides[i].edge, asked.sides[i].support, requested[i]});
    for (const Side& guide : asked.guides)
      survey.guides.push_back(guide.edge);
    survey.points = asked.points;
  }
  PatchResult result;
  Built       built         = patchFace(std::move(asked), method, &result.guideEnds);
  result.evolution.resultId = store(kernel, built.face);
  result.releases           = built.measured.releases;
  result.finerFit           = built.finerFit;
  if (controls.fairnessGrid != 0)
    result.fairness = measureFillFairness(built.face, survey, controls.fairnessGrid);
  int degreeU = 0, degreeV = 0, polesU = 0, polesV = 0;
  if (const auto spline = occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(built.face));
      !spline.IsNull())
  {
    degreeU = spline->UDegree();
    degreeV = spline->VDegree();
    polesU  = spline->NbUPoles();
    polesV  = spline->NbVPoles();
  }
  result.values = {static_cast<double>(built.construction),
                   static_cast<double>(degreeU),
                   static_cast<double>(degreeV),
                   static_cast<double>(polesU),
                   static_cast<double>(polesV)};
  result.values.insert(result.values.end(),
                       built.measured.values.begin(),
                       built.measured.values.end());
  // The caller's numbers are its own edges': gaps stand between those and the guides.
  const size_t gaps =
    built.measured.values.size() - edges.size() * 4 - guides.size() - points.size() / 3;
  result.values.erase(result.values.begin() + 5 + edges.size() * 4,
                      result.values.begin() + 5 + edges.size() * 4 + gaps);
  result.values.insert(result.values.end(), built.squareness.begin(), built.squareness.end());
  result.values.insert(result.values.end(), built.shapeTarget.begin(), built.shapeTarget.end());
  return result;
}
} // namespace

PatchResult patch(OcctKernel&                  kernel,
                  const std::vector<uint32_t>& edges,
                  const std::vector<uint32_t>& supports,
                  const std::vector<int>&      orders,
                  const std::vector<uint32_t>& guides,
                  const std::vector<double>&   points,
                  double                       tolerance,
                  double                       g1Degrees,
                  double                       g2Share,
                  PatchMethod                  method,
                  double                       flatness,
                  const PatchControls&         controls)
{
  const auto attempt = [&](const std::vector<int>& contact, bool* deferredContacts = nullptr) {
    return patchAsAsked(kernel,
                        edges,
                        supports,
                        contact,
                        orders,
                        guides,
                        points,
                        tolerance,
                        g1Degrees,
                        g2Share,
                        method,
                        flatness,
                        controls,
                        deferredContacts);
  };
  bool deferred = false;
  try
  {
    return attempt(orders, &deferred);
  }
  catch (const Failure& failure)
  {
    if (failure.reason == invalid_input || failure.reason == "cancelled")
      throw;
    // Tangency also satisfies a positional request on the same support.
    std::vector<int> smoother = orders;
    for (size_t i = 0; i < orders.size() && i < supports.size(); ++i)
      if (orders[i] == 0 && supports[i])
        smoother[i] = 1;
    if (smoother == orders)
      throw;
    try
    {
      return attempt(smoother);
    }
    catch (const Failure& retry)
    {
      if (retry.reason == "cancelled")
        throw;
    }
    // A finer positional fit can still pass on its own even if its correction rows
    // could not be placed. Exhaust that search when tangency did not deliver.
    if (deferred)
      return attempt(orders);
    throw;
  }
}

TopoDS_Face patchLoop(const std::vector<PatchSide>& sides, double tolerance, double g1Degrees)
{
  Asked asked{{}, {}, {}, {tolerance, g1Degrees, 0.05}, 0, -1, PatchControls{}};
  for (size_t i = 0; i < sides.size(); ++i)
    asked.sides.push_back(
      sideOf(sides[i].edge, sides[i].support, sides[i].order, static_cast<int>(i)));
  return patchFace(std::move(asked), PatchMethod::Auto).face;
}

} // namespace BRepExt
