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

void fullness(const Grid& g, const FairnessRequest& request, FillFairness& out)
{
  constexpr double    cornerShare = 0.05, turn = 0.1;
  std::vector<gp_Pnt> rim;
  for (const auto& side : request.sides)
  {
    const auto points = sample(side.edge, g.n).points;
    rim.insert(rim.end(), points.begin(), points.end());
  }
  const double flat = std::sin(request.g1Degrees * M_PI / 180);
  for (size_t i = 0; i < request.sides.size(); ++i)
  {
    const auto& side = request.sides[i];
    if (side.order < 1 || side.support.IsNull())
      continue;
    const auto        samples = sample(side.edge, 2 * g.n);
    BoundaryJet       boundary("fairness", side.edge, side.support);
    BRepAdaptor_Curve curve(side.edge);
    // An end is a corner unless another side continues the edge there in its direction.
    bool corner[2] = {true, true};
    for (int end : {0, 1})
    {
      gp_Pnt p;
      gp_Vec d;
      curve.D1(samples.parameters[end ? 2 * g.n : 0], p, d);
      for (const auto& other : request.sides)
      {
        if (&other == &side)
          continue;
        BRepAdaptor_Curve adjacent(other.edge);
        for (double s : {adjacent.FirstParameter(), adjacent.LastParameter()})
        {
          gp_Pnt q;
          gp_Vec e;
          adjacent.D1(s, q, e);
          if (q.Distance(p) <= request.tolerance
              && d.Crossed(e).Magnitude() <= flat * d.Magnitude() * e.Magnitude())
            corner[end] = false;
        }
      }
    }
    std::vector<double> readings;
    for (int j = 1; j < 2 * g.n; j += 2)
    {
      const double share = j / (2.0 * g.n);
      if ((corner[0] && share < cornerShare) || (corner[1] && share > 1 - cornerShare))
        continue;
      const double t = samples.parameters[j];
      gp_Pnt       p;
      gp_Vec       tangent;
      curve.D1(t, p, tangent);
      const auto support = boundary.at(t);
      // The fill's side of the neighbour is the one the rest of the rim lies on.
      double toward = 0;
      for (const gp_Pnt& other : rim)
        toward += gp_Vec(p, other).Dot(support.n);
      const gp_Vec inner  = toward < 0 ? -support.n : support.n;
      double       radius = HUGE_VAL;
      for (const gp_Pnt& other : rim)
      {
        const gp_Vec to(p, other);
        const double far = to.Dot(inner);
        if (far > flat * to.Magnitude() && to.Magnitude() > request.tolerance)
          radius = std::min(radius, to.SquareMagnitude() / (2 * far));
      }
      if (!std::isfinite(radius))
        continue;
      const auto   uv     = g.foot(support.p);
      const auto   fill   = surfaceJet("fairness", g.surface, uv.X(), uv.Y());
      const gp_Vec across = support.n.Crossed(tangent).Normalized();
      const gp_Vec onFill = (across - fill.n * across.Dot(fill.n)).Normalized();
      readings.push_back((fill.curvature(onFill, onFill) * (fill.n.Dot(inner) < 0 ? -1 : 1)
                          - support.curvature(across, across) * (toward < 0 ? -1 : 1))
                         * radius);
    }
    if (readings.empty())
      continue;
    FairnessFullness reading{i, readings.front(), readings.front(), 0};
    // A turning point is counted once the reading has come back from it by a tenth of its size.
    double low = readings.front(), high = readings.front();
    int    way = 0;
    for (double q : readings)
    {
      reading.least     = std::min(reading.least, q);
      reading.most      = std::max(reading.most, q);
      low               = std::min(low, q);
      high              = std::max(high, q);
      const double size = turn * std::max(std::abs(low), std::abs(high));
      if (way <= 0 && q > low + size)
      {
        reading.turns += way < 0;
        way  = 1;
        high = q;
      }
      else if (way >= 0 && q < high - size)
      {
        reading.turns += way > 0;
        way = -1;
        low = q;
      }
    }
    out.fullness.push_back(reading);
  }
}

} // namespace

void boundaryReadings(const Grid& g, const FairnessRequest& request, FillFairness& out)
{
  seams(g, request, out);
  fullness(g, request, out);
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
