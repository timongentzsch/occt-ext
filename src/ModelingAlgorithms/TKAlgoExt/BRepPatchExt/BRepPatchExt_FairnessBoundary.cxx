// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepPatchExt_FairnessData.hxx>
#include <BRepAdaptor_Curve.hxx>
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

} // namespace

void boundaryReadings(const Grid& g, const FairnessRequest& request, FillFairness& out)
{
  seams(g, request, out);
  std::vector<patch_side::Side> positional;
  for (const auto& side : request.sides)
    if (side.order == 0 && !side.support.IsNull())
      positional.push_back(sideData(side));
  for (const auto& bank :
       patch_fill::measureSkin(g.face,
                               positional,
                               {request.tolerance, request.g1Degrees, request.g2Share}))
  {
    out.outwardDegrees = std::max(out.outwardDegrees.value_or(0), bank.degrees);
    out.skinOverhang   = std::max(out.skinOverhang.value_or(0), bank.distance);
  }
}
} // namespace BRepExt::fairness
