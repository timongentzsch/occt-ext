// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

// The rim on the surface: the loop's sides laid into the surface's parameters, the trimmed face
// they bound, and a rim of one spline worked on in a frame of its own.

#include <BRepPatchExt_Fill.hxx>
#include <GeomAlgoExt_ModelTolerance.hxx>

#include <BRepToolsExt_GeomUtil.hxx>
#include <GeomAlgoExt_Cancel.hxx>
#include <GeomAlgoExt_PatchRim.hxx>

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepLib.hxx>
#include <GCE2d_MakeSegment.hxx>
#include <BRep_Builder.hxx>
#include <BSplCLib.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomConvert.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Line.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <TopoDS_Wire.hxx>

#include <limits>

namespace BRepExt::patch_fill
{
namespace
{

//! A knot inserted into a laid curve is merged with one already there within this share of
//! its parameter range (of at least one). Chosen.
constexpr double knotMerge = 1e-10;

// Shared pole access keeps private Bezier and nonperiodic B-spline copies on the same
// frame/budget path. Positive unchanged weights retain the convex-hull displacement bound.
struct RimPoles
{
  occ::handle<Geom_BezierCurve>  bezier;
  occ::handle<Geom_BSplineCurve> spline;

  explicit RimPoles(const occ::handle<Geom_Curve>& curve)
      : bezier(occ::down_cast<Geom_BezierCurve>(curve)),
        spline(occ::down_cast<Geom_BSplineCurve>(curve))
  {
  }

  bool supported() const
  {
    if (bezier.IsNull() && (spline.IsNull() || spline->IsPeriodic()))
      return false;
    for (int i = 1; i <= count(); ++i)
    {
      if ((i & 63) == 0)
        checkCancelled(op);
      const double weight = !bezier.IsNull() ? bezier->Weight(i) : spline->Weight(i);
      if (!(weight > 0) || !std::isfinite(weight))
        return false;
    }
    return true;
  }

  int count() const { return !bezier.IsNull() ? bezier->NbPoles() : spline->NbPoles(); }

  gp_Pnt pole(int i) const { return !bezier.IsNull() ? bezier->Pole(i) : spline->Pole(i); }

  void set(int i, const gp_Pnt& point) const
  {
    if (!bezier.IsNull())
      bezier->SetPole(i, point);
    else
      spline->SetPole(i, point);
  }
};

//! What share of the tolerance the curve of an edge in the surface's parameters may add to
//! the distance of the surface from the edge, which no such curve can do anything about.
constexpr double preimageShare = 0.05;

//! The most poles such a curve is given before it is taken as it is.
constexpr int preimagePoles = 1000;

//! The most passes in which its poles are moved onto their places: each takes a third or more
//! off what is left, so that these leave a millionth of it.
constexpr int preimagePasses = 40;

//! How much more than the deviation that was measured an edge is given as its tolerance: the
//! deviation is read at places, and between them it may be a little more.
constexpr double edgeHeadroom = 1.1;

} // namespace

namespace
{

//! Whether the loop is one a private spline rim is made for: sides only, each a curve of
//! positive weights with no face, and a B-spline only on its own domain.
bool splineRimAsked(const Asked& asked)
{
  if (asked.sides.empty() || !asked.guides.empty() || !asked.points.empty()
      || std::any_of(asked.sides.begin(), asked.sides.end(), [](const Side& side) {
           const RimPoles poles(side.curve);
           if (!side.support.IsNull() || !poles.supported())
             return true;
           // Positive spline bases bound pole displacement on their natural domain,
           // not on an extrapolated edge interval.
           return !poles.spline.IsNull()
                  && (!std::isfinite(side.from) || !std::isfinite(side.to)
                      || !std::isfinite(side.curve->FirstParameter())
                      || !std::isfinite(side.curve->LastParameter())
                      || std::min(side.from, side.to) < side.curve->FirstParameter()
                      || std::max(side.from, side.to) > side.curve->LastParameter());
         }))
    return false;
  return true;
}

//! Private copies of the sides' curves: a Bezier curve cut to its stretch and run its way.
std::vector<Side> privateSides(const Asked& asked)
{
  auto sides = asked.sides;
  for (Side& side : sides)
  {
    auto curve = occ::down_cast<Geom_Curve>(side.curve->Copy());
    if (const auto bezier = occ::down_cast<Geom_BezierCurve>(curve); !bezier.IsNull())
    {
      const double from = std::min(side.from, side.to), to = std::max(side.from, side.to);
      if (from != bezier->FirstParameter() || to != bezier->LastParameter())
        bezier->Segment(from, to);
      if (side.to < side.from)
        bezier->Reverse();
      side.from = bezier->FirstParameter();
      side.to   = bezier->LastParameter();
    }
    // A B-spline keeps its complete basis, weights and active interval. Direction
    // lives in from/to; do not reflect knots or subtract parameter origins.
    side.curve  = curve;
    side.length = GCPnts_AbscissaPoint::Length(GeomAdaptor_Curve(curve),
                                               std::min(side.from, side.to),
                                               std::max(side.from, side.to));
  }
  return sides;
}

//! The sides in an order and a direction of their own: from the longest side, run away from
//! the loop's centre at its ends; false where there is no unique such order. `perimeter` gets
//! the length round the loop.
bool intrinsicOrder(std::vector<Side>& sides, double& perimeter)
{
  gp_XYZ centre(0, 0, 0);
  perimeter    = 0;
  size_t first = 0;
  for (size_t i = 0; i < sides.size(); ++i)
  {
    const Side& side = sides[i];
    if (!(side.length > 0) || !std::isfinite(side.length))
      return false;
    centre += side.at(.5).XYZ() * side.length;
    perimeter += side.length;
    if (side.length > sides[first].length * (1 + sameShare))
      first = i;
  }
  if (!(perimeter > 0) || !std::isfinite(perimeter))
    return false;
  // A tied anchor has no unique intrinsic ordering; retain the original path.
  for (size_t i = 0; i < sides.size(); ++i)
    if (i != first && std::abs(sides[i].length - sides[first].length) <= sameShare * perimeter)
      return false;
  centre /= perimeter;
  if (!finite(centre))
    return false;
  const gp_Pnt middle(centre);
  const int    selected = sides[first].input;
  bool         reverse = false, directed = false;
  for (double f : {0.0, .25})
  {
    const double a = sides[first].at(f).SquareDistance(middle);
    const double b = sides[first].at(1 - f).SquareDistance(middle);
    if (std::abs(a - b) > sameShare * perimeter * perimeter)
    {
      reverse  = b > a;
      directed = true;
      break;
    }
  }
  if (!directed)
    return false;
  if (reverse)
  {
    std::reverse(sides.begin(), sides.end());
    for (Side& side : sides)
    {
      if (!occ::down_cast<Geom_BezierCurve>(side.curve).IsNull())
      {
        const double from = side.curve->ReversedParameter(side.to);
        const double to   = side.curve->ReversedParameter(side.from);
        side.curve->Reverse();
        side.from = from;
        side.to   = to;
      }
      else
      {
        std::swap(side.from, side.to);
      }
      side.originalReversed = !side.originalReversed;
    }
  }
  const auto start = std::find_if(sides.begin(), sides.end(), [&](const Side& side) {
    return side.input == selected;
  });
  std::rotate(sides.begin(), start, sides.end());
  return true;
}

} // namespace

std::optional<gp_Trsf> localSplineRim(Asked& asked, bool* copyBudgetMiss)
{
  if (copyBudgetMiss)
    *copyBudgetMiss = false;
  if (!splineRimAsked(asked))
    return std::nullopt;
  auto   sides     = privateSides(asked);
  double perimeter = 0;
  if (!intrinsicOrder(sides, perimeter))
    return std::nullopt;
  const Frame frame = meanPlane(polygon(sides), perimeter);
  gp_Trsf     world;
  world.SetValues(frame.x.X(),
                  frame.y.X(),
                  frame.z.X(),
                  frame.origin.X(),
                  frame.x.Y(),
                  frame.y.Y(),
                  frame.z.Y(),
                  frame.origin.Y(),
                  frame.x.Z(),
                  frame.y.Z(),
                  frame.z.Z(),
                  frame.origin.Z());
  const double allowance = asked.limits.g0 * privateCopyShare;
  if (!(allowance > 0) || !std::isfinite(allowance))
    return std::nullopt;
  const double step = std::min(std::ldexp(1.0, std::ilogb(perimeter) - 40), allowance);
  if (!(step > 0) || !std::isfinite(step))
    return std::nullopt;
  double error = 0;
  double magnitude =
    std::max({std::abs(frame.origin.X()), std::abs(frame.origin.Y()), std::abs(frame.origin.Z())});
  for (Side& side : sides)
  {
    const RimPoles curve(side.curve);
    for (int i = 1; i <= curve.count(); ++i)
    {
      if ((i & 63) == 0)
        checkCancelled(op);
      const gp_Vec at(frame.origin, curve.pole(i));
      gp_Pnt       point(at.Dot(frame.x), at.Dot(frame.y), at.Dot(frame.z));
      for (int axis = 1; axis <= 3; ++axis)
        magnitude =
          std::max({magnitude, std::abs(curve.pole(i).Coord(axis)), std::abs(point.Coord(axis))});
      for (int axis = 1; axis <= 3; ++axis)
        point.SetCoord(axis, std::round(point.Coord(axis) / step) * step);
      const double displacement = curve.pole(i).Distance(point.Transformed(world));
      if (!std::isfinite(displacement))
        return std::nullopt;
      error = std::max(error, displacement);
      curve.set(i, point);
    }
    side.edge = BRepBuilderAPI_MakeEdge(side.curve,
                                        std::min(side.from, side.to),
                                        std::max(side.from, side.to))
                  .Edge();
    if (side.to < side.from)
      side.edge.Reverse();
    side.length = GCPnts_AbscissaPoint::Length(GeomAdaptor_Curve(side.curve),
                                               std::min(side.from, side.to),
                                               std::max(side.from, side.to));
  }
  // Positive unchanged spline weights make the maximum pole displacement a bound on the
  // entire curve. If world-coordinate resolution cannot hold this private-copy
  // budget, leave the original construction alone rather than perturbing its rim.
  // Round-tripping at large coordinates can hide displacement below one world ulp.
  // Reserve the dot products/transform rounding before accepting the private copy.
  const double roundoff = 32 * std::numeric_limits<double>::epsilon() * magnitude;
  if (error + roundoff > allowance)
  {
    if (copyBudgetMiss)
      *copyBudgetMiss = true;
    return std::nullopt;
  }
  asked.sides = std::move(sides);
  return world;
}

std::optional<gp_Trsf> rebasedSplineRim(Asked& asked, gp_Trsf& anchor)
{
  Asked          local = asked;
  const RimPoles first(local.sides.front().curve);
  if (!first.supported())
    return std::nullopt;
  const gp_Pnt origin = first.pole(1);
  for (Side& side : local.sides)
  {
    if (!RimPoles(side.curve).supported())
      return std::nullopt;
    const auto     copy = occ::down_cast<Geom_Curve>(side.curve->Copy());
    const RimPoles curve(copy);
    for (int i = 1; i <= curve.count(); ++i)
    {
      if ((i & 63) == 0)
        checkCancelled(op);
      gp_Pnt point = curve.pole(i);
      for (int axis = 1; axis <= 3; ++axis)
      {
        const double a = point.Coord(axis), b = origin.Coord(axis), difference = a - b;
        const double virtualB = a - difference, virtualA = difference + virtualB;
        const double residual = (a - virtualA) + (virtualB - b);
        if (!std::isfinite(difference) || !std::isfinite(residual) || residual != 0)
          return std::nullopt;
        point.SetCoord(axis, difference);
      }
      curve.set(i, point);
    }
    side.curve = copy;
  }
  const auto placement = localSplineRim(local);
  if (!placement)
    return std::nullopt;
  anchor.SetTranslation(gp_Vec(origin.XYZ()));
  asked = std::move(local);
  return placement;
}

namespace
{

//! A curve of a side laid into the surface's parameters to begin with: a line, a Bezier curve or a
//! B-spline its own poles laid into the plane (or `layout`), anything else a quintic near it.
occ::handle<Geom2d_BSplineCurve> laidCurve(const Side&                                side,
                                           const Frame&                               frame,
                                           double                                     size,
                                           const std::function<gp_XY(const gp_Pnt&)>& layout,
                                           const std::function<gp_XY(double)>& parameterLayout)
{
  const auto   project = [&](const gp_Pnt& p) { return layout ? layout(p) : frame.project(p); };
  const double first = std::min(side.from, side.to), last = std::max(side.from, side.to);
  occ::handle<Geom2d_BSplineCurve> flat;
  // A line, a Bezier curve and a B-spline keep their parameters as B-splines, and laid into
  // a plane they are their own poles laid into it.
  occ::handle<Geom_Curve> basis = side.curve;
  while (const auto cut = occ::down_cast<Geom_TrimmedCurve>(basis))
    basis = cut->BasisCurve();
  if (basis->IsKind(STANDARD_TYPE(Geom_Line)) || basis->IsKind(STANDARD_TYPE(Geom_BSplineCurve))
      || basis->IsKind(STANDARD_TYPE(Geom_BezierCurve)))
  {
    const auto curve =
      GeomConvert::CurveToBSplineCurve(new Geom_TrimmedCurve(side.curve, first, last));
    if (curve->IsPeriodic())
      curve->SetNotPeriodic();
    bool same = std::abs(curve->FirstParameter() - first) + std::abs(curve->LastParameter() - last)
                < BRepExt::tolerance::parameter * std::max(1.0, std::abs(first) + std::abs(last));
    for (int k = 0; same && k <= 4; ++k)
    {
      const double t = first + (last - first) * k / 4;
      same =
        curve->Value(t).Distance(side.curve->Value(t)) < BRepExt::tolerance::exactLength * size;
    }
    // One with weights goes the way of an arc: its poles are not found as a plain
    // curve's are.
    if (same && !curve->IsRational() && !parameterLayout)
    {
      NCollection_Array1<gp_Pnt2d> poles(1, curve->NbPoles());
      for (int k = 1; k <= curve->NbPoles(); ++k)
        poles.SetValue(k, gp_Pnt2d(project(curve->Pole(k))));
      flat =
        new Geom2d_BSplineCurve(poles, curve->Knots(), curve->Multiplicities(), curve->Degree());
    }
  }
  if (flat.IsNull())
  {
    // An arc and the like run by an angle, which no B-spline does: a curve of degree 5
    // near it, to begin with, its poles at the places of the curve that they stand for.
    // Of degree 5, since twice the knots then bring it 64 times nearer: a cubic of the
    // thousand poles allowed is 2e-9 of an arc's size off, which is more than a
    // millionth on a model a thousand across.
    const int                    count = 16, degree = 5;
    const std::vector<double>    knots = clampedKnots(first, last, count, degree);
    NCollection_Array1<gp_Pnt2d> poles(1, count + degree);
    for (int k = 0; k < count + degree; ++k)
    {
      double sum = 0;
      for (int i = 1; i <= degree; ++i)
        sum += knots[k + i];
      poles.SetValue(k + 1,
                     gp_Pnt2d(parameterLayout ? parameterLayout(sum / degree)
                                              : project(side.curve->Value(sum / degree))));
    }
    NCollection_Array1<double> distinct(1, count + 1);
    NCollection_Array1<int>    times(1, count + 1);
    for (int k = 0; k <= count; ++k)
    {
      distinct.SetValue(k + 1, first + (last - first) * k / count);
      times.SetValue(k + 1, k == 0 || k == count ? degree + 1 : 1);
    }
    flat = new Geom2d_BSplineCurve(poles, distinct, times, degree);
  }
  return flat;
}

// A same-parameter support curve can be only C1 at its own knots. An everywhere-C4
// preimage cannot follow those small changes of parameter at an absolute tolerance.
void heldKnots(const occ::handle<Geom2d_BSplineCurve>& flat,
               const Side&                             side,
               double                                  first,
               double                                  last)
{
  occ::handle<Geom2d_Curve> onHeld = side.onHeld;
  while (const auto cut = occ::down_cast<Geom2d_TrimmedCurve>(onHeld))
    onHeld = cut->BasisCurve();
  if (const auto spline = occ::down_cast<Geom2d_BSplineCurve>(onHeld); !spline.IsNull())
  {
    flat->IncreaseDegree(std::max(flat->Degree(), spline->Degree()));
    for (int k = 1; k <= spline->NbKnots(); ++k)
    {
      const double t = spline->Knot(k);
      if (t <= first || t >= last)
        continue;
      NCollection_Array1<double> knots(1, 1);
      knots.SetValue(1, t);
      NCollection_Array1<int> times(1, 1);
      times.SetValue(1, flat->Degree() - spline->Degree() + spline->Multiplicity(k));
      flat->InsertKnots(knots, times, knotMerge * std::max(1.0, last - first), false);
    }
  }
}

//! The poles of `flat` moved so that it passes through `wanted` at `at`: by the banded system
//! where that brings it nearer, else pole by pole, each by what its own place is off.
void fitPlaces(const occ::handle<Geom2d_BSplineCurve>& flat,
               const occ::handle<Geom_BSplineSurface>& surface,
               const NCollection_Array1<double>&       sequence,
               const std::vector<double>&              at,
               const std::vector<gp_XY>&               wanted,
               double                                  tolerance)
{
  const int          count = flat->NbPoles(), degree = flat->Degree();
  std::vector<gp_XY> miss(count);
  // The curve through those places, which are as many as it has poles and lie one under
  // each: its poles solve a banded system. Where that has no solution (knots as often
  // as the order, which no curve here has) each pole is moved by what its own place is
  // off instead, over and over.
  NCollection_Array1<gp_Pnt2d> through(1, count);
  NCollection_Array1<double>   parameters(1, count);
  NCollection_Array1<int>      contacts(1, count);
  for (int i = 0; i < count; ++i)
  {
    through.SetValue(i + 1, gp_Pnt2d(wanted[i]));
    parameters.SetValue(i + 1, at[i]);
    contacts.SetValue(i + 1, 0);
  }
  // Not where the curve is at its places as it stands (over a net that is a height
  // above the mean plane the side laid into that plane is there already), and not kept
  // where the curve it gives is further from them than the one before.
  const auto furthest = [&] {
    double worst = 0;
    for (int i = 0; i < count; ++i)
      worst = std::max(worst,
                       surface->Value(wanted[i].X(), wanted[i].Y())
                         .Distance(surface->Value(flat->Value(at[i]).X(), flat->Value(at[i]).Y())));
    return worst;
  };
  const double asGiven  = furthest();
  int          unsolved = asGiven < preimageShare * tolerance / 10;
  if (!unsolved)
  {
    const NCollection_Array1<gp_Pnt2d> given = flat->Poles();
    BSplCLib::Interpolate(degree, sequence, parameters, contacts, through, unsolved);
    for (int i = 0; !unsolved && i < count; ++i)
      flat->SetPole(i + 1, through(i + 1));
    if (!unsolved && furthest() > asGiven)
    {
      unsolved = 1;
      for (int i = 0; i < count; ++i)
        flat->SetPole(i + 1, given(i + 1));
    }
  }
  for (int pass = 0; unsolved && pass < preimagePasses; ++pass)
  {
    double worst = 0;
    for (int i = 0; i < count; ++i)
    {
      miss[i] = wanted[i] - flat->Value(at[i]).XY();
      worst   = std::max(worst,
                       surface->Value(wanted[i].X(), wanted[i].Y())
                         .Distance(surface->Value(flat->Value(at[i]).X(), flat->Value(at[i]).Y())));
    }
    if (worst < preimageShare * tolerance / 10)
      break;
    for (int i = 0; i < count; ++i)
      flat->SetPole(i + 1, gp_Pnt2d(flat->Pole(i + 1).XY() + miss[i]));
  }
}

struct TraceSpan
{
  double middle;
  double error;
};

//! Measure the spatial error of the trim in each knot span, independently of the gap
//! between the input curve and the surface itself.
std::pair<double, double> readBeside(const occ::handle<Geom2d_BSplineCurve>& flat,
                                     const occ::handle<Geom_BSplineSurface>& surface,
                                     const Side&                             side,
                                     const NCollection_Array1<double>&       sequence,
                                     double                                  first,
                                     double                                  last,
                                     const std::function<gp_XY(double)>&     parameterLayout,
                                     Rim&                                    rim,
                                     std::vector<TraceSpan>&                 spans)
{
  const int  degree = flat->Degree();
  const auto off    = [&](double t, const gp_Pnt2d& uv) {
    return surface->Value(uv.X(), uv.Y()).Distance(side.curve->Value(t));
  };
  double beside = 0, projectedGap = 0;
  rim.deviation = std::max(off(first, flat->Value(first)), off(last, flat->Value(last)));
  for (int k = sequence.Lower() + degree; k < sequence.Upper() - degree; ++k)
  {
    const double from = sequence(k), to = sequence(k + 1);
    if (to <= from)
      continue;
    double error = 0;
    for (int part = 1; part <= 31; ++part)
    {
      const double   t         = from + (to - from) * part / 32;
      const gp_Pnt2d uv        = flat->Value(t);
      const gp_Pnt   input     = side.curve->Value(t);
      const gp_XY    best      = nearest(surface,
                                 parameterLayout ? parameterLayout(t) : uv.XY(),
                                 side.held.IsNull() ? input : side.meetAt(t));
      const gp_Pnt trim = surface->Value(uv.X(), uv.Y());
      const gp_Pnt   projected = surface->Value(best.X(), best.Y());
      error                    = std::max(error, trim.Distance(projected));
      projectedGap             = std::max(projectedGap, input.Distance(projected));
      rim.deviation            = std::max(rim.deviation, input.Distance(trim));
    }
    spans.push_back({(from + to) / 2, error});
    beside = std::max(beside, error);
  }
  return {beside, projectedGap};
}

} // namespace

Rim preimage(const occ::handle<Geom_BSplineSurface>&    surface,
             const Side&                                side,
             const Frame&                               frame,
             double                                     tolerance,
             double                                     size,
             const std::function<gp_XY(const gp_Pnt&)>& layout,
             const std::function<gp_XY(double)>&        parameterLayout)
{
  const double first = std::min(side.from, side.to), last = std::max(side.from, side.to);
  const occ::handle<Geom2d_BSplineCurve> flat =
    laidCurve(side, frame, size, layout, parameterLayout);
  heldKnots(flat, side, first, last);
  Rim    rim{flat, 0};
  double before          = HUGE_VAL;
  bool   localRefinement = false;
  for (;;)
  {
    const int                        count = flat->NbPoles(), degree = flat->Degree();
    const NCollection_Array1<double> sequence = flat->KnotSequence();
    // Each pole's own place on the curve: the mean of its knots.
    std::vector<double> at(count);
    std::vector<gp_XY>  wanted(count);
    for (int i = 0; i < count; ++i)
    {
      double sum = 0;
      for (int k = 1; k <= degree; ++k)
        sum += sequence(sequence.Lower() + i + k);
      at[i]     = std::clamp(sum / degree, first, last);
      wanted[i] = nearest(surface,
                          parameterLayout ? parameterLayout(at[i]) : flat->Value(at[i]).XY(),
                          side.meetAt(at[i]));
    }
    fitPlaces(flat, surface, sequence, at, wanted, tolerance);
    std::vector<TraceSpan> spans;
    const auto [beside, projectedGap] =
      readBeside(flat, surface, side, sequence, first, last, parameterLayout, rim, spans);
    const double budget = preimageShare * tolerance;
    if (beside <= budget)
      break;
    // If uniform refinement stalls and the rim still misses its tolerance, spend the
    // remaining poles only in spans where the trim adds a measurable spatial error.
    const int remaining = preimagePoles - count;
    if (localRefinement || beside > before / 2 || static_cast<int>(spans.size()) > remaining)
    {
      // A prescribed chart identifies the branch independently of this trim. Its
      // projection must already reach the input before more trim knots can help.
      if (!parameterLayout || rim.deviation <= tolerance || projectedGap > tolerance
          || (localRefinement && beside >= before))
        break;
      localRefinement = true;
      spans.erase(std::remove_if(spans.begin(),
                                 spans.end(),
                                 [&](const TraceSpan& span) { return span.error <= budget; }),
                  spans.end());
      if (spans.empty() || static_cast<int>(spans.size()) > remaining)
        break;
    }
    before = beside;
    for (const auto& span : spans)
      flat->InsertKnot(span.middle);
  }
  return rim;
}

TopoDS_Face trimmed(const occ::handle<Geom_BSplineSurface>& surface,
                    const Asked&                            asked,
                    const std::vector<Rim>&                 rims,
                    bool                                    clockwise,
                    const Measured*                         measured,
                    int                                     apexSide)
{
  TopoDS_Edge              degenerate;
  BRep_Builder             builder;
  const size_t             count = asked.sides.size();
  std::vector<TopoDS_Edge> edges(count);
  std::vector<double>      gaps(count);
  for (size_t i = 0; i < count; ++i)
  {
    const Side& side = asked.sides[i];
    // What the edge's curve is off the surface where the face holds it, with room for the
    // places between those it was read at: an edge that is off its own face by more than
    // the tolerance is that far off the patch too, which meets the face. OpenCascade reads
    // no edge more tightly than its own least distance.
    const double deviation =
      measured ? std::max(rims[i].deviation, measured->values[side.input * 4]) : rims[i].deviation;
    gaps[i] = std::max(Precision::Confusion(), deviation * edgeHeadroom);
    if (side.free)
    {
      // A gap is what the surface makes of its line in the parameters.
      builder.MakeEdge(edges[i]);
      builder.UpdateEdge(edges[i], rims[i].onSurface, surface, TopLoc_Location(), gaps[i]);
      builder.Range(edges[i], side.from, side.to);
      if (!BRepLib::BuildCurve3d(edges[i], asked.limits.g0))
        fail(op, no_solution, "a gap of the boundary has no curve on the surface");
      continue;
    }
    builder.MakeEdge(edges[i], side.curve, gaps[i]);
    builder.Range(edges[i], std::min(side.from, side.to), std::max(side.from, side.to));
    builder.UpdateEdge(edges[i], rims[i].onSurface, surface, TopLoc_Location(), gaps[i]);
  }
  for (size_t i = 0; i < count; ++i)
  {
    const size_t  before = (i + count - 1) % count;
    const Side &  side = asked.sides[i], &last = asked.sides[before];
    TopoDS_Vertex vertex;
    builder.MakeVertex(vertex,
                       side.at(0),
                       side.at(0).Distance(last.at(1)) + std::max(gaps[i], gaps[before]));
    if (int(i) == apexSide)
    {
      const gp_Pnt2d from = rims[before].onSurface->Value(last.to);
      const gp_Pnt2d to   = rims[i].onSurface->Value(side.from);
      builder.MakeEdge(degenerate);
      GCE2d_MakeSegment segment(from, to);
      if (!segment.IsDone())
        fail(op, no_solution, "the apex has no distinct limiting rim parameters");
      const auto line = segment.Value();
      builder.UpdateEdge(degenerate,
                         line,
                         surface,
                         TopLoc_Location(),
                         std::max(gaps[i], gaps[before]));
      builder.Range(degenerate, line->FirstParameter(), line->LastParameter());
      builder.Degenerated(degenerate, true);
      builder.Add(degenerate, vertex.Oriented(TopAbs_FORWARD));
      builder.Add(degenerate, vertex.Oriented(TopAbs_REVERSED));
    }
    // A side that runs against its curve starts at the curve's end.
    builder.Add(edges[i], vertex.Oriented(side.from < side.to ? TopAbs_FORWARD : TopAbs_REVERSED));
    builder.Add(edges[before],
                vertex.Oriented(last.from < last.to ? TopAbs_REVERSED : TopAbs_FORWARD));
  }
  TopoDS_Wire wire;
  builder.MakeWire(wire);
  for (size_t i = 0; i < count; ++i)
    builder.Add(wire,
                edges[i].Oriented((asked.sides[i].from < asked.sides[i].to) != clockwise
                                    ? TopAbs_FORWARD
                                    : TopAbs_REVERSED));
  if (!degenerate.IsNull())
    builder.Add(wire, degenerate.Oriented(clockwise ? TopAbs_REVERSED : TopAbs_FORWARD));
  wire.Closed(true);
  TopoDS_Face face;
  builder.MakeFace(face, surface, Precision::Confusion());
  builder.Add(face, wire);
  return face;
}

} // namespace BRepExt::patch_fill
