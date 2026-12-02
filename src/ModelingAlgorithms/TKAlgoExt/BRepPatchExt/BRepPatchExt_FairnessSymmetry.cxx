// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepPatchExt_FairnessData.hxx>
#include <BRepTools.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <gp_Ax3.hxx>

namespace BRepExt::fairness
{
namespace
{
using Run = std::vector<gp_Pnt>;

struct Feature
{
  Run                 curve;
  int                 role;
  std::vector<Run>    supportRim{};
  std::vector<gp_Pnt> supportInterior{};
};

bool sameRun(const Run& a, const Run& b, const gp_Trsf& motion, double tolerance)
{
  if (a.size() != b.size())
    return false;
  if (a.size() > 2 && a.front().Distance(a.back()) <= tolerance
      && b.front().Distance(b.back()) <= tolerance)
  {
    const int n = static_cast<int>(a.size()) - 1;
    for (int start = 0; start < n; ++start)
    {
      if (a.front().Transformed(motion).Distance(b[start]) > tolerance)
        continue;
      for (int direction : {-1, 1})
      {
        bool match = true;
        for (int j = 1; j < n && match; ++j)
          match =
            a[j].Transformed(motion).Distance(b[(start + direction * j + n) % n]) <= tolerance;
        if (match)
          return true;
      }
    }
    return false;
  }
  bool forward = true, backward = true;
  for (size_t i = 0; i < a.size() && (forward || backward); ++i)
  {
    const auto p = a[i].Transformed(motion);
    forward &= p.Distance(b[i]) <= tolerance;
    backward &= p.Distance(b[b.size() - 1 - i]) <= tolerance;
  }
  return forward || backward;
}

bool matches(const Feature& a, const Feature& b, const gp_Trsf& motion, double tol)
{
  if (a.role != b.role || a.supportRim.size() != b.supportRim.size()
      || !sameRun(a.curve, b.curve, motion, tol))
    return false;
  std::vector<bool> used(b.supportRim.size());
  for (const auto& edge : a.supportRim)
  {
    size_t j = 0;
    while (j < used.size() && (used[j] || !sameRun(edge, b.supportRim[j], motion, tol)))
      ++j;
    if (j == used.size())
      return false;
    used[j] = true;
  }
  return true;
}

gp_Ax3 basis(const gp_Pnt& a, const gp_Pnt& b, const gp_Pnt& c)
{
  const gp_Vec x(a, b);
  return {a, x.Crossed(gp_Vec(a, c)), x};
}
} // namespace

void symmetry(const Grid& grid, const FairnessRequest& request, FillFairness& out)
{
  std::vector<Feature>            features;
  std::vector<gp_Pnt>             anchors;
  const double                    tol = request.tolerance;
  std::vector<const TopoDS_Face*> supports;
  for (const auto& side : request.sides)
  {
    Feature f{sample(side.edge, 32).points, side.order};
    for (int i : {0, 8, 16, 24, 32})
    {
      const auto& p = f.curve[i];
      if (std::none_of(anchors.begin(), anchors.end(), [&](const gp_Pnt& q) {
            return p.Distance(q) < tol;
          }))
        anchors.push_back(p);
    }
    if (!side.support.IsNull())
    {
      for (TopExp_Explorer it(side.support, TopAbs_EDGE); it.More(); it.Next())
      {
        const auto& e = TopoDS::Edge(it.Current());
        if (!BRep_Tool::Degenerated(e))
          f.supportRim.push_back(sample(e, 16).points);
      }
      double u0, u1, v0, v1;
      BRepTools::UVBounds(side.support, u0, u1, v0, v1);
      BRepTopAdaptor_FClass2d inside(side.support, Precision::PConfusion());
      const auto              s = BRep_Tool::Surface(side.support);
      for (int u = 1; u < 5; ++u)
        for (int v = 1; v < 5; ++v)
        {
          gp_Pnt2d uv(u0 + (u1 - u0) * u / 5, v0 + (v1 - v0) * v / 5);
          if (inside.Perform(uv) != TopAbs_OUT)
            f.supportInterior.push_back(s->Value(uv.X(), uv.Y()));
        }
    }
    features.push_back(std::move(f));
    supports.push_back(&side.support);
  }
  for (const auto& guide : request.guides)
    features.push_back({sample(guide, 32).points, -1});
  for (const auto& point : request.points)
    features.push_back({{point}, -2});
  if (anchors.size() < 3)
    fail("fairness", no_solution, "the rim has no frame");
  const gp_Pnt a = anchors.front();
  const gp_Pnt b = *std::max_element(anchors.begin(), anchors.end(), [&](auto& p, auto& q) {
    return a.SquareDistance(p) < a.SquareDistance(q);
  });
  const gp_Vec ab(a, b);
  auto         height = [&](const gp_Pnt& p) {
    return gp_Vec(a, p).Crossed(ab).Magnitude() / ab.Magnitude();
  };
  const gp_Pnt c = *std::max_element(anchors.begin(), anchors.end(), [&](auto& p, auto& q) {
    return height(p) < height(q);
  });
  if (height(c) <= tol)
    fail("fairness", no_solution, "the rim landmarks are collinear at tolerance");
  const auto           source = basis(a, b, c);
  std::vector<gp_Trsf> motions(1); // identity
  for (const auto& x : anchors)
    for (const auto& y : anchors)
    {
      if (std::abs(x.Distance(y) - a.Distance(b)) > 2 * tol)
        continue;
      for (const auto& z : anchors)
      {
        if (std::abs(x.Distance(z) - a.Distance(c)) > 2 * tol
            || std::abs(y.Distance(z) - b.Distance(c)) > 2 * tol
            || gp_Vec(x, y).Crossed(gp_Vec(x, z)).Magnitude() <= tol * ab.Magnitude())
          continue;
        const auto target = basis(x, y, z);
        gp_Trsf    proper, mirror;
        proper.SetDisplacement(source, target);
        mirror.SetMirror(target.Ax2());
        for (const auto& motion : {proper, mirror * proper})
        {
          if (std::any_of(motions.begin(), motions.end(), [&](const auto& known) {
                if (known.IsNegative() != motion.IsNegative())
                  return false;
                for (const auto& p : {a, b, c})
                  if (p.Transformed(known).Distance(p.Transformed(motion)) > tol)
                    return false;
                return true;
              }))
            continue;
          std::vector<bool> used(features.size());
          bool              valid = true;
          for (const auto& f : features)
          {
            size_t j = 0;
            for (; j < features.size(); ++j)
            {
              if (used[j] || !matches(f, features[j], motion, tol))
                continue;
              if (!f.supportInterior.empty())
              {
                const auto            s = BRep_Tool::Surface(*supports[j]);
                ShapeAnalysis_Surface projection(s);
                if (std::any_of(f.supportInterior.begin(),
                                f.supportInterior.end(),
                                [&](const gp_Pnt& p) {
                                  auto q  = p.Transformed(motion);
                                  auto uv = projection.ValueOfUV(q, tol * 0.01);
                                  return s->Value(uv.X(), uv.Y()).Distance(q) > tol;
                                }))
                  continue;
              }
              break;
            }
            if (j == features.size())
            {
              valid = false;
              break;
            }
            used[j] = true;
          }
          if (!valid)
            continue;
          motions.push_back(motion);
          ++out.symmetries;
          for (int i : grid.seedCells)
            out.symmetryShare =
              std::max(out.symmetryShare,
                       grid.distance(grid.cells[i].p.Transformed(motion)) / out.size);
        }
      }
    }
}
} // namespace BRepExt::fairness
