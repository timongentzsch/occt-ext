// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepPatchExt_FairnessData.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <array>

namespace BRepExt::fairness
{
namespace
{
struct Trace
{
  gp_Pnt           p;
  gp_Vec           normal;
  double           curvature;
  std::vector<int> links;
};

void signChange(double value, double floor, int& previous, int& changes)
{
  if (std::abs(value) <= floor)
    return;
  const int sign = value > 0 ? 1 : -1;
  changes += previous != 0 && previous != sign;
  previous = sign;
}

struct End
{
  gp_Pnt p;
  gp_Vec tangent;
  double curvature = 0;
};

// Match to the actual input at this end of the cut. A smooth support fixes its
// tangent; two independent positional tangents fix a regular corner plane too.
End endData(const Trace&           end,
            const Trace&           next,
            const gp_Pln&          cut,
            const FairnessRequest& request,
            double                 reach)
{
  const gp_Dir        plane = cut.Axis().Direction();
  End                 result{end.p, {}};
  std::vector<gp_Vec> directions;
  std::vector<End>    supports;
  double              nearest = HUGE_VAL;
  for (const auto& side : request.sides)
  {
    double                      a, b;
    const auto                  curve = BRep_Tool::Curve(side.edge, a, b);
    GeomAPI_ProjectPointOnCurve project(end.p, curve, a, b);
    double                      t =
      end.p.SquareDistance(curve->Value(a)) < end.p.SquareDistance(curve->Value(b)) ? a : b;
    if (project.NbPoints() && project.LowerDistance() < curve->Value(t).Distance(end.p))
      t = project.LowerDistanceParameter();
    gp_Pnt p;
    gp_Vec d;
    curve->D1(t, p, d);
    for (int it = 0; it < 8; ++it)
    {
      double h = gp_Vec(cut.Location(), p).Dot(plane), slope = d.Dot(plane);
      if (std::abs(h) <= request.tolerance || std::abs(slope) < 1e-12 * d.Magnitude())
        break;
      t = std::clamp(t - h / slope, a, b);
      curve->D1(t, p, d);
    }
    if (cut.Distance(p) > request.tolerance)
      continue;
    if (p.Distance(end.p) > reach || d.SquareMagnitude() == 0)
      continue;
    const double distance = p.Distance(end.p);
    if (distance < nearest)
    {
      result.p = p;
      nearest  = distance;
    }
    directions.push_back(d.Normalized());
    if (side.order == 0)
      continue;
    const auto jet = surfaceJet("fairness", side.edge, side.support, t);
    result.tangent = gp_Vec(plane).Crossed(jet.n);
    if (result.tangent.SquareMagnitude() < 1e-16)
      continue;
    const double transverse = result.tangent.Magnitude();
    result.tangent.Normalize();
    if (result.tangent.Dot(gp_Vec(end.p, next.p)) < 0)
      result.tangent.Reverse();
    if (side.order == 2)
      result.curvature = jet.curvature(result.tangent, result.tangent) / transverse
                         * (gp_Vec(plane).Crossed(result.tangent).Dot(jet.n) < 0 ? -1 : 1);
    supports.push_back({p, result.tangent, result.curvature});
    result.tangent   = {};
    result.curvature = 0;
  }
  if (!supports.empty())
  {
    // Keep only compatible endpoint data. Multiple neighbours can prescribe
    // different curvatures at a corner. Neither sign then binds the section.
    gp_Vec sum;
    double bend     = 0;
    bool   positive = false, negative = false;
    for (const End& support : supports)
    {
      if (support.p.Distance(end.p) > nearest + request.tolerance)
        continue;
      sum += support.tangent;
      bend += support.curvature;
      positive |= support.curvature > 0;
      negative |= support.curvature < 0;
    }
    if (sum.SquareMagnitude() > 1e-16)
      result.tangent = sum.Normalized();
    result.curvature = positive && negative ? 0 : bend / supports.size();
    return result;
  }
  if (directions.size() > 1)
  {
    const gp_Vec normal = directions[0].Crossed(directions[1]);
    result.tangent      = gp_Vec(plane).Crossed(normal);
    if (result.tangent.SquareMagnitude() > 1e-16)
    {
      result.tangent.Normalize();
      if (result.tangent.Dot(gp_Vec(end.p, next.p)) < 0)
        result.tangent.Reverse();
    }
  }
  return result;
}

void readTrace(const std::vector<Trace>& nodes,
               const std::vector<int>&   path,
               const gp_Pln&             plane,
               const FairnessRequest&    request,
               double                    floor,
               double                    reach,
               FillFairness&             out)
{
  if (path.size() < 4)
    return;
  const gp_Dir    m = plane.Axis().Direction();
  FairnessSection result;
  result.plane          = plane;
  int         previous  = 0;
  const auto& lastLinks = nodes[path.back()].links;
  const bool  closed =
    std::find(lastLinks.begin(), lastLinks.end(), path.front()) != lastLinks.end();
  int          firstSign = 0;
  const size_t segments  = closed ? path.size() : path.size() - 1;
  for (size_t j = 0; j < segments; ++j)
  {
    const auto& a = nodes[path[j]];
    gp_Vec      t(a.p, nodes[path[(j + 1) % path.size()]].p);
    signChange(a.curvature * (gp_Vec(m).Crossed(t).Dot(a.normal) < 0 ? -1 : 1),
               floor,
               previous,
               result.changes);
    if (!firstSign)
      firstSign = previous;
  }
  if (closed)
  {
    result.changes += previous && firstSign != previous;
    out.sections.push_back(result);
    return;
  }
  const End first = endData(nodes[path.front()], nodes[path[1]], plane, request, reach);
  const End last = endData(nodes[path.back()], nodes[path[path.size() - 2]], plane, request, reach);

  // Ordered interpolation data provide a lower bound: successive secants of a
  // convex graph turn one way. Include prescribed endpoint tangents and bends.
  struct Datum
  {
    size_t station;
    gp_Pnt p;
    gp_Vec tangent{};
    double curvature = 0;
  };

  std::vector<Datum> data{{0, first.p}, {path.size() - 1, last.p}};
  for (const auto& guide : request.guides)
  {
    const auto        samples = sample(guide, 32);
    BRepAdaptor_Curve curve(guide);
    const bool        coplanar =
      std::all_of(samples.points.begin(), samples.points.end(), [&](const gp_Pnt& p) {
        return plane.Distance(p) <= request.tolerance;
      });
    for (size_t j = 0; j < samples.points.size(); ++j)
    {
      const auto& p = samples.points[j];
      if (plane.Distance(p) > request.tolerance)
        continue;
      auto nearest = std::min_element(path.begin(), path.end(), [&](int a, int b) {
        return nodes[a].p.SquareDistance(p) < nodes[b].p.SquareDistance(p);
      });
      if (nodes[*nearest].p.Distance(p) <= reach)
      {
        const size_t k = nearest - path.begin();
        gp_Vec       tangent;
        double       bend = 0;
        if (coplanar && (j == 0 || j + 1 == samples.points.size()))
        {
          gp_Pnt ignored;
          gp_Vec second;
          curve.D2(samples.parameters[j], ignored, tangent, second);
          if (tangent.SquareMagnitude() > 0)
            bend = tangent.Crossed(second).Dot(m) / std::pow(tangent.Magnitude(), 3);
          const gp_Vec along(nodes[path[k ? k - 1 : k]].p,
                             nodes[path[std::min(k + 1, path.size() - 1)]].p);
          if (tangent.Dot(along) < 0)
          {
            tangent.Reverse();
            bend = -bend;
          }
        }
        data.push_back({k, p, tangent, bend});
      }
    }
  }
  std::sort(data.begin(), data.end(), [](const auto& a, const auto& b) {
    return a.station < b.station;
  });
  previous = 0;
  // The forced turns depend only on the prescribed data. The delivered
  // surface's curvature scale can be large precisely because it has a defect.
  const double inputFloor = 1e-9 / out.size;
  signChange(first.curvature, inputFloor, previous, result.forced);
  gp_Vec tangent = first.tangent;
  auto   turn    = [&](gp_Vec direction, double length) {
    if (direction.SquareMagnitude() < 1e-20)
      return;
    direction.Normalize();
    if (tangent.SquareMagnitude() > 1e-12)
      signChange(tangent.Crossed(direction).Dot(m),
                 std::max(1e-7, inputFloor * length),
                 previous,
                 result.forced);
    tangent = direction;
  };
  for (size_t j = 1; j < data.size(); ++j)
  {
    gp_Vec chord(data[j - 1].p, data[j].p);
    if (data[j].station != data[j - 1].station)
      turn(chord, chord.Magnitude() / 2);
    turn(data[j].tangent, 0);
    signChange(data[j].curvature, inputFloor, previous, result.forced);
  }
  turn(-last.tangent, 0);
  signChange(-last.curvature, inputFloor, previous, result.forced);
  out.sections.push_back(result);
}

// March the physical plane on the trimmed grid. Edge IDs join segments without
// a spatial weld, so nearby branches remain separate on a folded projection.
void cut(const Grid& g, const gp_Pln& plane, const FairnessRequest& request, FillFairness& out)
{
  std::vector<double> height(g.cells.size());
  for (size_t i = 0; i < height.size(); ++i)
    height[i] = gp_Vec(plane.Location(), g.cells[i].p).Dot(plane.Axis().Direction());
  std::vector<int>   ids(2 * height.size(), -1);
  std::vector<Trace> nodes;
  auto               node = [&](int a, int b, int idKey) {
    int& id = ids[idKey];
    if (id >= 0)
      return id;
    const double s     = height[a] / (height[a] - height[b]);
    const auto   start = g.uv(a).XY();
    auto         delta = g.uv(b).XY() - start;
    if (g.wrapU && std::abs(delta.X()) > g.du * 1.5)
      delta.SetX(-std::copysign(g.du, delta.X()));
    if (g.wrapV && std::abs(delta.Y()) > g.dv * 1.5)
      delta.SetY(-std::copysign(g.dv, delta.Y()));
    const auto uv        = start + delta * s;
    const auto jet       = surfaceJet("fairness", g.surface, uv.X(), uv.Y());
    gp_Vec     t         = jet.n.Crossed(plane.Axis().Direction());
    double     curvature = 0;
    if (t.SquareMagnitude() > 1e-16)
    {
      const double transverse = t.Magnitude();
      t.Normalize();
      curvature = jet.curvature(t, t) / transverse;
    }
    id = static_cast<int>(nodes.size());
    nodes.push_back({jet.p, jet.n, curvature, {}});
    return id;
  };
  for (int y = 0; y < g.n - 1 + g.wrapV; ++y)
    for (int x = 0; x < g.n - 1 + g.wrapU; ++x)
    {
      const int a = y * g.n + x, b = y * g.n + (x + 1) % g.n, d = (y + 1) % g.n * g.n + x,
                c         = (y + 1) % g.n * g.n + (x + 1) % g.n;
      const int corners[] = {a, b, c, d}, edgeIds[] = {2 * a, 2 * b + 1, 2 * d, 2 * a + 1};
      bool      inside = true;
      for (int a : corners)
        inside &= g.cells[a].area > 0;
      if (!inside)
        continue;
      std::array<int, 4> crossings;
      int                count = 0;
      for (int j = 0; j < 4; ++j)
      {
        const int a = corners[j], b = corners[(j + 1) % 4];
        if ((height[a] > 0) != (height[b] > 0))
          crossings[count++] = node(a, b, edgeIds[j]);
      }
      if (count == 4
          && (height[corners[0]] * height[corners[2]] < height[corners[1]] * height[corners[3]]))
        std::rotate(crossings.begin(), crossings.begin() + 1, crossings.end());
      for (int j = 1; j < count; j += 2)
      {
        nodes[crossings[j]].links.push_back(crossings[j - 1]);
        nodes[crossings[j - 1]].links.push_back(crossings[j]);
      }
    }
  std::vector<char> seen(nodes.size());
  for (int pass : {1, 2})
    for (size_t i = 0; i < nodes.size(); ++i)
    {
      if (seen[i] || static_cast<int>(nodes[i].links.size()) != pass)
        continue;
      std::vector<int> path;
      int              at = static_cast<int>(i);
      while (!seen[at])
      {
        seen[at] = true;
        path.push_back(at);
        const auto& links = nodes[at].links;
        auto next = std::find_if(links.begin(), links.end(), [&](int j) { return !seen[j]; });
        if (next == links.end())
          break;
        at = *next;
      }
      readTrace(nodes, path, plane, request, 0.05 * g.rms, 3 * out.size / g.n, out);
    }
}
} // namespace

void sections(const Grid& g, const Frame& f, const FairnessRequest& request, FillFairness& out)
{
  std::vector<gp_Pln> planes;
  auto                add = [&](gp_Pnt p, gp_Vec normal) {
    if (normal.SquareMagnitude() < 1e-20)
      return;
    gp_Pln plane(p, normal);
    for (const auto& q : planes)
      if (std::abs(q.Axis().Direction().Dot(plane.Axis().Direction())) > 1 - 1e-10
          && q.Distance(p) < out.size * 1e-8)
        return;
    planes.push_back(plane);
  };
  for (const auto& guide : request.guides)
  {
    const auto samples = sample(guide, 4);
    gp_Vec     chord(samples.points.front(), samples.points.back());
    gp_Vec     normal = chord.Crossed(gp_Vec(samples.points.front(), samples.points[2]));
    if (normal.Magnitude() < 1e-8 * chord.SquareMagnitude())
      normal = chord.Crossed(f.z);
    add(samples.points[2], normal);
    BRepAdaptor_Curve curve(guide);
    for (int j : {0, 2, 4})
    {
      gp_Pnt p;
      gp_Vec tangent;
      curve.D1(samples.parameters[j], p, tangent);
      add(p, tangent);
    }
  }
  // Connect opposite sides at three corresponding arclength stations.
  std::vector<std::vector<gp_Pnt>> sides;
  for (const auto& side : request.sides)
    sides.push_back(sample(side.edge, 4).points);
  for (size_t i = 0; i < sides.size(); ++i)
    for (size_t j = 0; j < i; ++j)
    {
      const auto &a = sides[i], &b = sides[j];
      const auto  pa = f.project(a[2]), pb = f.project(b[2]);
      if (pa.Dot(pb) > -0.5 * pa.Modulus() * pb.Modulus())
        continue;
      const bool reverse =
        a[0].Distance(b[0]) + a[4].Distance(b[4]) > a[0].Distance(b[4]) + a[4].Distance(b[0]);
      for (int t : {1, 2, 3})
        add(a[t], gp_Vec(a[t], b[reverse ? 4 - t : t]).Crossed(f.z));
    }
  for (const gp_Pln& plane : planes)
    cut(g, plane, request, out);
}
} // namespace BRepExt::fairness
