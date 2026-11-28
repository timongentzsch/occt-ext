// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include <BRepSkinExt_RingSections.hxx>

#include <AdvApprox_ApproxAFunction.hxx>
#include <AdvApprox_EvaluatorFunction.hxx>
#include <AdvApprox_PrefAndRec.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAlgoExt_Cancel.hxx>
#include <GeomConvert.hxx>
#include <GeomConvert_CurveToAnaCurve.hxx>
#include <Precision.hxx>
#include <Standard_Failure.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>

namespace BRepExt
{
namespace
{
using Stations = std::array<double, 4>;

//! The parameter measured from the seam, continued for one turn in the chosen direction.
double wrap(double t)
{
  return t - std::floor(t);
}

struct Ring
{
  occ::handle<Geom_Curve> curve;
  gp_Dir                  normal;
  Stations                at{};
  double                  first, span, length;

  double parameter(double t) const { return first + span * wrap(t); }

  double lengthTo(double t) const
  {
    // A lifted parameter can be on either side of the stored seam.
    return std::floor(t)
           + GCPnts_AbscissaPoint::Length(GeomAdaptor_Curve(curve), first, parameter(t)) / length;
  }

  double nearest(const gp_Pnt& target, double tolerance) const
  {
    GeomAPI_ProjectPointOnCurve feet(target, curve, first, first + span);
    double                      best = target.Distance(curve->Value(first)), atBest = 0;
    for (int n = 1; n <= feet.NbPoints(); ++n)
    {
      const double gap = feet.Distance(n), t = (feet.Parameter(n) - first) / span;
      // Equal minima on a symmetric profile take the first point along the source.
      if (gap < best - tolerance || (std::abs(gap - best) <= tolerance && t < atBest))
      {
        best   = gap;
        atBest = t;
      }
    }
    return atBest;
  }
};

//! A planar G1 ring with a regular seam, including clamped splines that close geometrically.
//! A spline of the ring judges its shape. The ring keeps the curve given, whose parameter the
//! correspondence runs in: a conic's angle is not the parameter of its spline.
std::optional<Ring> planarRing(const Handle(Geom_Curve)& given, double tolerance)
{
  auto curve = occ::down_cast<Geom_BSplineCurve>(given);
  if (curve.IsNull())
    curve = GeomConvert::CurveToBSplineCurve(given);
  const double first = curve->FirstParameter(), last = curve->LastParameter(), span = last - first;
  if (!curve->IsClosed() || !(span > 0) || !curve->IsG1(first, last, Precision::Angular())
      || std::abs(given->FirstParameter() - first) > Precision::PConfusion()
      || std::abs(given->LastParameter() - last) > Precision::PConfusion())
    return {};
  const gp_Vec left = curve->DN(last, 1), right = curve->DN(first, 1);
  if (left.SquareMagnitude() <= gp::Resolution() || right.SquareMagnitude() <= gp::Resolution()
      || left.Angle(right) > Precision::Angular())
    return {};
  const double length = GCPnts_AbscissaPoint::Length(GeomAdaptor_Curve(curve), first, last);
  const gp_Pnt origin = curve->Value(first);
  gp_Vec       normal = gp_Vec(origin, curve->Value(first + span / 3))
                          .Crossed(gp_Vec(origin, curve->Value(first + 2 * span / 3)));
  if (!(length > tolerance) || normal.Magnitude() <= tolerance * length)
    return {};
  normal.Normalize();
  for (int j = 1; j <= curve->NbPoles(); ++j)
    if (std::abs(gp_Vec(origin, curve->Pole(j)).Dot(normal)) > tolerance)
      return {};
  return Ring{given, gp_Dir(normal), {}, first, span, length};
}

//! Lift the projected parameters into order around the seam. Each section contributes equally
//! to the common parameters of the two interior landmarks, in fractions of its own perimeter.
bool accumulateStations(Ring& ring, Stations& totals)
{
  const double seam    = ring.at[0];
  const bool   forward = wrap(ring.at[1] - seam) < wrap(ring.at[2] - seam);
  for (int k = 1; k < 3; ++k)
    ring.at[k] = seam + (forward ? wrap(ring.at[k] - seam) : -wrap(seam - ring.at[k]));
  ring.at[3]         = seam + (forward ? 1 : -1);
  const double start = ring.lengthTo(seam);
  for (int k = 1; k <= 3; ++k)
  {
    if (std::abs(ring.at[k] - ring.at[k - 1]) <= Precision::PConfusion())
      return false;
    if (k < 3)
      totals[k] += std::abs(ring.lengthTo(ring.at[k]) - start);
  }
  return true;
}

//! The cyclic cubic mapping and its derivative. At each landmark the two adjacent
//! parameter intervals share the geometric mean of their secant slopes.
struct RingLaw
{
  const Ring&     ring;
  const Stations& nodes;
  Stations        slopes;

  RingLaw(const Ring& r, const Stations& n)
      : ring(r),
        nodes(n)
  {
    std::array<double, 3> secants;
    for (int k = 0; k < 3; ++k)
      secants[k] = (r.at[k + 1] - r.at[k]) / (n[k + 1] - n[k]);
    // The measured slope cap keeps the cubic monotone. Its middle derivative control is at
    // least (3 - 2*1.35) times the secant in magnitude, with the same sign as both ends.
    constexpr double maxEndSlope = 1.35;
    for (int k = 0; k < 3; ++k)
    {
      const double left = std::abs(secants[(k + 2) % 3]), right = std::abs(secants[k]);
      const double mean = std::sqrt(left) * std::sqrt(right);
      slopes[k] = std::copysign(std::min(mean, maxEndSlope * std::min(left, right)), secants[k]);
    }
    slopes[3] = slopes[0];
  }

  std::pair<double, double> map(double u) const
  {
    const int    k = u < nodes[1] ? 0 : u < nodes[2] ? 1 : 2;
    const double h = nodes[k + 1] - nodes[k], t = (u - nodes[k]) / h, a = ring.at[k];
    const double step = ring.at[k + 1] - a, left = h * slopes[k], right = h * slopes[k + 1];
    const double b = 3 * step - 2 * left - right, c = left + right - 2 * step;
    return {a + t * (left + t * (b + t * c)), (left + t * (2 * b + 3 * t * c)) / h};
  }

  gp_XYZ evaluate(double u, int order) const
  {
    const auto [t, slope] = map(u);
    const double raw      = ring.parameter(t);
    return order == 0 ? ring.curve->Value(raw).XYZ()
                      : ring.curve->DN(raw, 1).XYZ() * (slope * ring.span);
  }

  // Split also at the inverse images of a source spline's knots. Each map is monotone.
  void appendKnots(std::vector<double>& cuts) const
  {
    const auto spline = occ::down_cast<Geom_BSplineCurve>(ring.curve);
    if (spline.IsNull())
      return;
    const bool forward = ring.at[3] > ring.at[0];
    for (int k = spline->FirstUKnotIndex(); k < spline->LastUKnotIndex(); ++k)
    {
      const double raw = (spline->Knot(k) - ring.first) / ring.span;
      const double t   = ring.at[0] + (forward ? wrap(raw - ring.at[0]) : -wrap(ring.at[0] - raw));
      double       lo = 0, hi = 1;
      for (int j = 0; j < 52; ++j)
      {
        const double mid = (lo + hi) / 2;
        if ((map(mid).first < t) == forward)
          lo = mid;
        else
          hi = mid;
      }
      cuts.push_back((lo + hi) / 2);
    }
  }
};

// Fitting all profiles in one call keeps them on the same polynomial basis without
// inserting the union of independently fitted knots into every ring.
struct Profiles final : AdvApprox_EvaluatorFunction
{
  std::vector<RingLaw> laws;

  void Evaluate(int* dimension, double[2], double* u, int* order, double* out, int* error) override
  {
    *error = 0;
    if (*dimension != 3 * int(laws.size()) || (*order != 0 && *order != 1))
    {
      *error = 1;
      return;
    }
    for (const auto& law : laws)
    {
      const auto value = law.evaluate(*u, *order);
      value.Coord(out[0], out[1], out[2]);
      out += 3;
    }
  }

  bool fit(const std::vector<Ring>&                     rings,
           const Stations&                              nodes,
           double                                       tolerance,
           std::vector<occ::handle<Geom_BSplineCurve>>& curves)
  {
    const int                                      count = int(rings.size());
    const occ::handle<NCollection_HArray1<double>> none,
      tolerances = new NCollection_HArray1<double>(1, count);
    std::vector<double> cuts(nodes.begin(), nodes.end());
    for (int i = 0; i < count; ++i)
    {
      const auto& law = laws.emplace_back(rings[i], nodes);
      law.appendKnots(cuts);
      tolerances->SetValue(i + 1, std::min(0.05 * tolerance, 1e-8 * rings[i].length));
    }
    std::sort(cuts.begin(), cuts.end());
    size_t distinct = 0;
    for (const double cut : cuts)
      if (distinct == 0 || cut - cuts[distinct - 1] > Precision::PConfusion())
        cuts[distinct++] = cut;
    cuts.resize(distinct);
    cuts.back() = 1;
    NCollection_Array1<double> breaks(1, int(cuts.size()));
    for (int i = 1; i <= breaks.Length(); ++i)
      breaks(i) = cuts[size_t(i - 1)];
    AdvApprox_PrefAndRec      cut(breaks, breaks);
    AdvApprox_ApproxAFunction fit(0,
                                  0,
                                  count,
                                  none,
                                  none,
                                  tolerances,
                                  0,
                                  1,
                                  GeomAbs_C1,
                                  7,
                                  16 * breaks.Length(),
                                  *this,
                                  cut);
    if (!fit.IsDone() || !fit.HasResult())
      return false;
    NCollection_Array1<gp_Pnt> poles(1, fit.NbPoles());
    for (int i = 1; i <= count; ++i)
    {
      checkCancelled("skin");
      if (!(fit.MaxError(3, i) <= tolerances->Value(i)))
        return false;
      fit.Poles(i, poles);
      const gp_Pnt seam(laws[i - 1].evaluate(0, 0));
      poles.SetValue(1, seam);
      poles.SetValue(poles.Upper(), seam);
      curves.push_back(new Geom_BSplineCurve(poles,
                                             fit.Knots()->Array1(),
                                             fit.Multiplicities()->Array1(),
                                             fit.Degree()));
    }
    return true;
  }
};
} // namespace

std::optional<RingSections> matchRingSections(const std::vector<occ::handle<Geom_Curve>>& curves,
                                              const std::vector<gp_XYZ>&                  centres,
                                              double                                      tolerance)
{
  if (curves.size() < 3 || curves.size() != centres.size())
    return {};
  try
  {
    std::vector<Ring>     rings;
    Stations              nodes{};
    std::array<gp_Pnt, 3> previous;
    RingSections          result;
    result.places.push_back(0);
    bool allCircular = true;
    for (size_t i = 0; i < curves.size(); ++i)
    {
      checkCancelled("skin");
      const auto& curve = curves[i];
      auto        ring  = planarRing(curve, tolerance);
      if (!ring || (i && !rings.front().normal.IsParallel(ring->normal, Precision::Angular())))
        return {};
      if (allCircular)
      {
        double a, b, gap;
        allCircular = !GeomConvert_CurveToAnaCurve::ComputeCircle(curve,
                                                                  tolerance,
                                                                  ring->first,
                                                                  ring->first + ring->span,
                                                                  a,
                                                                  b,
                                                                  gap)
                         .IsNull();
      }
      // Start one third of the source parameter apart. Transport each point with the
      // bounding-box centre and project it independently onto the following ring.
      double shortest = std::numeric_limits<double>::infinity();
      for (int k = 0; k < 3; ++k)
      {
        const double t =
          i ? ring->nearest(gp_Pnt(previous[k].XYZ() + (centres[i] - centres[i - 1])),
                            tolerance * 0.01)
            : double(k) / 3;
        const gp_Pnt point = curve->Value(ring->parameter(t));
        if (i)
          shortest = std::min(shortest, point.Distance(previous[k]));
        ring->at[k] = t;
        previous[k] = point;
      }
      if (!accumulateStations(*ring, nodes) || (i && shortest <= tolerance))
        return {};
      // The shortest landmark chord estimates longitudinal spacing without counting twist
      // as separation. The remaining error is measured independently on complete surfaces.
      if (i)
        result.places.push_back(result.places.back() + shortest);
      rings.push_back(std::move(*ring));
    }
    // The existing correspondence already joins these marks in source order.
    const bool inLine = std::all_of(rings.begin(), rings.end(), [](const Ring& r) {
      for (int k = 0; k < 4; ++k)
        if (std::abs(r.at[k] - double(k) / 3) > Precision::PConfusion())
          return false;
      return true;
    });
    if (allCircular || inLine)
      return {};
    nodes[1] /= rings.size();
    nodes[2] /= rings.size();
    nodes[3] = 1;
    if (!(0 < nodes[1] && nodes[1] < nodes[2] && nodes[2] < 1))
      return {};
    const double total = result.places.back();
    for (auto& t : result.places)
      t /= total;
    Profiles profiles;
    if (!profiles.fit(rings, nodes, tolerance, result.profiles))
      return {};
    return result;
  }
  catch (const Standard_Failure&)
  {
    return {};
  }
}
} // namespace BRepExt
