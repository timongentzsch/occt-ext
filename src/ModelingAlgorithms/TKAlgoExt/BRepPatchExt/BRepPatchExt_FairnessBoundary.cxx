// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepPatchExt_FairnessData.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepTools.hxx>
#include <TopoDS_Wire.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <TopoDS.hxx>

namespace BRepExt::fairness
{
namespace
{
double mismatch(const SurfaceJet& a, const SurfaceJet& b, gp_Vec tangent, double size)
{
  const auto [absolute, relative] =
    bendDifference(a, b, tangent.Normalized(), a.n.Dot(b.n) < 0 ? -1 : 1);
  return std::min(relative, absolute * size / patch_fill::flatShare);
}

patch_side::Side sideData(const FairnessSide& s)
{
  patch_side::Side side;
  side.edge    = s.edge;
  side.support = s.support;
  side.order   = s.order;
  side.curve   = BRep_Tool::Curve(s.edge, side.from, side.to);
  side.length  = GCPnts_AbscissaPoint::Length(BRepAdaptor_Curve(s.edge));
  return side;
}

void seams(const Grid& g, const FairnessRequest& request, FillFairness& out)
{
  for (size_t i = 0; i < request.sides.size(); ++i)
  {
    const auto& side = request.sides[i];
    if (side.order != 2)
      continue;
    const auto        samples = sample(side.edge, 2 * g.n);
    BoundaryJet       boundary("fairness", side.edge, side.support);
    BRepAdaptor_Curve curve(side.edge);
    auto              eased          = sideData(side);
    double            cornerReach[2] = {};
    for (int end : {0, 1})
    {
      const int    j   = end ? 2 * g.n : 0;
      const double t   = samples.parameters[j];
      const auto   jet = boundary.at(t);
      gp_Pnt       p;
      gp_Vec       d;
      curve.D1(t, p, d);
      for (const auto& other : request.sides)
      {
        if (other.order != 2 || &other == &side || other.support.IsSame(side.support))
          continue;
        BRepAdaptor_Curve adjacent(other.edge);
        for (double s : {adjacent.FirstParameter(), adjacent.LastParameter()})
        {
          if (adjacent.Value(s).Distance(p) > request.tolerance)
            continue;
          const auto second = surfaceJet("fairness", other.edge, other.support, s);
          if (mismatch(jet, second, d, out.size) <= request.g2Share)
            continue;
          if (std::abs(jet.n.Dot(second.n)) >= std::cos(request.g1Degrees * M_PI / 180))
          {
            // Run the same corner construction on just this adjacent pair. The
            // free sentinel keeps their other ends from forming a second corner.
            auto left = eased, right = sideData(other);
            left.eases[0] = left.eases[1] = {};
            if (!end)
              std::swap(left.from, left.to);
            if (s != adjacent.FirstParameter())
              std::swap(right.from, right.to);
            std::vector<patch_side::Side> pair{left, right, {}};
            pair[2].free = true;
            patch_fill::agreeAtCorners(pair,
                                       {request.tolerance, request.g1Degrees, request.g2Share},
                                       out.size,
                                       out.size / patch_fill::ladder[0]);
            eased.eases[end] = pair.front().eases[1];
          }
          const auto delta =
            bendDifference(jet, second, d.Normalized(), jet.n.Dot(second.n) < 0 ? -1 : 1).first;
          // A curvature discrepancy D separates the two osculating sections
          // by D*l^2/2. This is a positional resolution length, not a theorem
          // that every C2 fit must miss over this much of the edge.
          cornerReach[end] = std::max(cornerReach[end], std::sqrt(2 * request.tolerance / delta));
        }
      }
    }
    std::vector<double> readings;
    FairnessSeam        seam{i, 0, 0, 0, 0};
    for (int j = 1; j < 2 * g.n; j += 2)
    {
      const double t = samples.parameters[j];
      gp_Pnt       p;
      gp_Vec       tangent;
      curve.D1(t, p, tangent);
      const auto trueJet = boundary.at(t);
      const auto uv      = g.foot(trueJet.p);
      double     value =
        mismatch(trueJet, surfaceJet("fairness", g.surface, uv.X(), uv.Y()), tangent, out.size);
      readings.push_back(value);
      const double along  = eased.length * j / (2.0 * g.n);
      const bool   corner = along < cornerReach[0] || eased.length - along < cornerReach[1];
      const auto   target = eased.easedJet(trueJet, (t - eased.from) / (eased.to - eased.from));
      const bool   inEase = mismatch(trueJet, target, tangent, out.size) > request.g2Share;
      if (inEase)
        seam.easedLengthShare += 1.0 / g.n;
      if (corner)
        seam.cornerLengthShare += 1.0 / g.n;
      if (value > request.g2Share)
      {
        seam.missedLengthShare += 1.0 / g.n;
        if (inEase)
          seam.missedInEaseShare += 1.0 / g.n;
        if (corner)
          seam.missedInCornerShare += 1.0 / g.n;
      }
    }
    std::sort(readings.begin(), readings.end());
    seam.p95 = readings[static_cast<size_t>(std::ceil(0.95 * g.n)) - 1];
    out.seams.push_back(seam);
  }
}

struct Segment
{
  gp_XY a, b;
  bool  measured;
};

void overhang(const Grid&            grid,
              const Frame&           frame,
              const FairnessRequest& request,
              FillFairness&          out)
{
  if (std::none_of(request.sides.begin(), request.sides.end(), [](const auto& side) {
        return side.order == 0 && !side.support.IsNull();
      }))
    return;
  bool                  planar = true;
  std::vector<Segment>  outline;
  std::vector<gp_Pnt2d> midpoints;
  for (BRepTools_WireExplorer it(BRepTools::OuterWire(grid.face), grid.face); it.More(); it.Next())
  {
    const auto& edge = it.Current();
    if (BRep_Tool::Degenerated(edge))
      continue;
    auto  samples = sample(edge, grid.n);
    auto& pts     = samples.points;
    for (const auto& p : pts)
      planar &= std::abs(frame.height(p)) <= request.tolerance;
    if (edge.Orientation() == TopAbs_REVERSED)
      std::reverse(pts.begin(), pts.end());
    bool measured = false;
    for (const auto& side : request.sides)
    {
      if (side.order != 0 || side.support.IsNull())
        continue;
      double     a, b;
      const auto curve   = BRep_Tool::Curve(side.edge, a, b);
      auto       onInput = [&](const gp_Pnt& p) {
        if (std::min(p.Distance(curve->Value(a)), p.Distance(curve->Value(b))) <= request.tolerance)
          return true;
        GeomAPI_ProjectPointOnCurve fit(p, curve, a, b);
        return fit.NbPoints() && fit.LowerDistance() <= request.tolerance;
      };
      if (onInput(pts.front()) && onInput(pts[grid.n / 2]) && onInput(pts.back()))
      {
        measured = true;
        break;
      }
    }
    if (measured)
    {
      const BoundaryJet boundary("fairness", edge, grid.face);
      BRepAdaptor_Curve edgeCurve(edge);
      for (int j = 1; j < grid.n; ++j)
      {
        const double t = samples.parameters[j];
        gp_Pnt       p;
        gp_Vec       tangent;
        edgeCurve.D1(t, p, tangent);
        if (edge.Orientation() == TopAbs_REVERSED)
          tangent.Reverse();
        auto wanted = frame.z.Crossed(tangent), actual = boundary.at(t).n.Crossed(tangent);
        if (wanted.Magnitude() <= 1e-10 * tangent.Magnitude())
          continue;
        const double cosine = actual.Normalized().Dot(wanted.Normalized());
        out.inwardCosine    = std::min(out.inwardCosine.value_or(1.), cosine);
      }
    }
    for (size_t i = 1; i < pts.size(); ++i)
    {
      auto a = frame.project(pts[i - 1]), b = frame.project(pts[i]);
      if ((b - a).Modulus() < 1e-12 * out.size)
        continue;
      outline.push_back({a, b, measured});
      midpoints.emplace_back((a + b) / 2);
    }
  }
  out.planarFootprint = planar && out.inwardCosine.has_value();
  if (!out.planarFootprint)
    return;
  if (std::none_of(outline.begin(), outline.end(), [](auto& s) { return s.measured; }))
    return;
  // In the oriented projected wire, the interior is left of the tangent.
  NCollection_KDTree<gp_Pnt2d, 2> tree;
  tree.Build(midpoints.data(), midpoints.size());
  double maxHalf = 0;
  for (const auto& s : outline)
    maxHalf = std::max(maxHalf, (s.b - s.a).Modulus() / 2);
  for (const Cell& cell : grid.cells)
  {
    if (!cell.area)
      continue;
    const auto p = frame.project(cell.p);
    double     sq;
    size_t     nearest  = tree.NearestPoint(p, sq) - 1;
    double     distance = std::sqrt(sq);
    gp_XY      foot     = midpoints[nearest].XY();
    tree.ForEachInRange(p, distance + maxHalf, [&](size_t id) {
      const auto&  s  = outline[id - 1];
      const auto   ab = s.b - s.a;
      const auto   q  = s.a + ab * std::clamp((p - s.a).Dot(ab) / ab.SquareModulus(), 0.0, 1.0);
      const double d  = (p - q).Modulus();
      if (d <= distance)
      {
        distance = d;
        nearest  = id - 1;
        foot     = q;
      }
    });
    const auto& s = outline[nearest];
    if (!s.measured || (s.b - s.a).Crossed(p - foot) >= 0)
      continue;
    // At a vertex either adjacent segment can be nearest. Resolve the side
    // of a concave corner against the entire projected outer wire.
    if ((foot - s.a).Modulus() <= 1e-10 * out.size || (foot - s.b).Modulus() <= 1e-10 * out.size)
    {
      bool inside = false;
      for (const auto& line : outline)
        if ((line.a.Y() > p.Y()) != (line.b.Y() > p.Y())
            && p.X()
                 < line.a.X()
                     + (p.Y() - line.a.Y()) * (line.b.X() - line.a.X()) / (line.b.Y() - line.a.Y()))
          inside = !inside;
      if (inside)
        continue;
    }
    out.overhangShare = std::max(out.overhangShare, distance / out.size);
    if (distance <= request.tolerance)
      continue;
    const auto  t = (s.b - s.a).Normalized();
    const gp_XY inward(-t.Y(), t.X());
    double      width = HUGE_VAL;
    for (const auto& other : outline)
    {
      const auto   ab      = other.b - other.a;
      const double divisor = inward.Crossed(ab);
      if (std::abs(divisor) < 1e-12 * ab.Modulus())
        continue;
      const auto   delta    = other.a - foot;
      const double fraction = delta.Crossed(inward) / divisor, length = delta.Crossed(ab) / divisor;
      if (fraction >= 0 && fraction <= 1 && length > 1e-8 * out.size)
        width = std::min(width, length);
    }
    if (std::isfinite(width))
      out.overhangWidthShare =
        std::max(out.overhangWidthShare, (distance - request.tolerance) / width);
  }
}
} // namespace

void boundaryReadings(const Grid&            g,
                      const Frame&           frame,
                      const FairnessRequest& request,
                      FillFairness&          out)
{
  seams(g, request, out);
  overhang(g, frame, request, out);
}
} // namespace BRepExt::fairness
