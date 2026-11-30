// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepPatchExt_FairnessData.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepTools.hxx>
#include <TopoDS_Wire.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <GCPnts_UniformAbscissa.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>

namespace BRepExt::fairness
{
EdgeSamples sample(const TopoDS_Edge& edge, int intervals)
{
  BRepAdaptor_Curve      curve(edge);
  GCPnts_UniformAbscissa along(curve, intervals + 1);
  if (!along.IsDone() || along.NbPoints() != intervals + 1)
    fail("fairness", no_solution, "cannot sample the edge by arc length");
  EdgeSamples result;
  for (int i = 1; i <= along.NbPoints(); ++i)
  {
    const double t = along.Parameter(i);
    result.parameters.push_back(t);
    result.points.push_back(curve.Value(t));
  }
  return result;
}

Frame rimFrame(const TopoDS_Face& face)
{
  std::vector<gp_Pnt> loop;
  double              length = 0;
  for (BRepTools_WireExplorer it(BRepTools::OuterWire(face), face); it.More(); it.Next())
  {
    const TopoDS_Edge& edge = it.Current();
    if (BRep_Tool::Degenerated(edge))
      continue;
    auto points = sample(edge, 32).points;
    if (edge.Orientation() == TopAbs_REVERSED)
      std::reverse(points.begin(), points.end());
    for (size_t i = 1; i < points.size(); ++i)
      length += points[i].Distance(points[i - 1]);
    loop.insert(loop.end(), points.begin(), points.end() - 1);
  }
  if (loop.empty())
    fail("fairness", invalid_input, "the outer wire has no measurable edges");
  return patch_fill::meanPlane(loop, length);
}

Grid::Grid(const TopoDS_Face& f, int density)
    : face(f),
      surface(BRep_Tool::Surface(f)),
      project(new ShapeAnalysis_Surface(surface)),
      trim(f, Precision::PConfusion()),
      n(density),
      cells(n * n)
{
  double u1, v1;
  BRepTools::UVBounds(f, u0, u1, v0, v1);
  du    = (u1 - u0) / n;
  dv    = (v1 - v0) / n;
  wrapU = surface->IsUPeriodic() && std::abs(u1 - u0 - surface->UPeriod()) < 1e-9 * (u1 - u0);
  wrapV = surface->IsVPeriodic() && std::abs(v1 - v0 - surface->VPeriod()) < 1e-9 * (v1 - v0);
  std::vector<gp_Pnt> points;
  for (int i = 0; i < n * n; ++i)
  {
    const gp_Pnt2d at = uv(i);
    if (trim.Perform(at, false) == TopAbs_OUT)
      continue;
    const SurfaceJet jet = surfaceJet("fairness", surface, at.X(), at.Y());
    const gp_Vec     a = jet.u.Normalized(), b = jet.n.Crossed(a);
    const double     xx = jet.curvature(a, a), yy = jet.curvature(b, b), xy = jet.curvature(a, b);
    Cell&            c = cells[i];
    c                  = {jet.p, jet.n, jet.u.Crossed(jet.v).Magnitude() * du * dv, (xx + yy) / 2};
    area += c.area;
    rms += c.area * (xx * xx + yy * yy + 2 * xy * xy);
    if (i % n % 4 == 0 && i / n % 4 == 0)
    {
      points.push_back(c.p);
      seedCells.push_back(i);
    }
  }
  if (!(area > 0) || points.empty())
    fail("fairness", no_solution, "grid does not resolve the trim");
  rms = std::sqrt(rms / area);
  seeds.Build(points.data(), points.size());
  for (TopExp_Explorer it(f, TopAbs_EDGE); it.More(); it.Next())
  {
    const auto& edge = TopoDS::Edge(it.Current());
    if (BRep_Tool::Degenerated(edge) || BRep_Tool::IsClosed(edge, f))
      continue;
    const auto samples = sample(edge, 2 * n);
    rim.insert(rim.end(), samples.points.begin(), samples.points.end());
  }
  if (rim.empty())
    fail("fairness", invalid_input, "a fill needs a physical rim");
  boundary.Build(rim.data(), rim.size());
}

int Grid::neighbor(int i, int d) const
{
  int x = i % n + (d == 0) - (d == 1), y = i / n + (d == 2) - (d == 3);
  if (wrapU)
    x = (x + n) % n;
  if (wrapV)
    y = (y + n) % n;
  if (x < 0 || y < 0 || x >= n || y >= n || cells[y * n + x].area == 0)
    return -1;
  return y * n + x;
}

gp_Pnt2d Grid::uv(int i) const
{
  return {u0 + (i % n + 0.5) * du, v0 + (i / n + 0.5) * dv};
}

gp_Pnt2d Grid::foot(const gp_Pnt& p) const
{
  const auto start = uv(seedCells[seeds.NearestPoint(p) - 1]);
  const auto at    = project->NextValueOfUV(start, p, 1e-10);
  if (trim.Perform(at) != TopAbs_OUT)
    return at;
  // A true support station can lie just beyond the delivered trim even on a
  // feasible fit. Read its jet on the actual face, including at an edge.
  BRepExtrema_DistShapeShape nearest(BRepBuilderAPI_MakeVertex(p).Vertex(), face);
  if (!nearest.IsDone() || !nearest.NbSolution())
    fail("fairness", no_solution, "cannot project onto the trimmed face");
  const auto support = nearest.SupportOnShape2(1);
  if (support.ShapeType() == TopAbs_VERTEX)
    return BRep_Tool::Parameters(TopoDS::Vertex(support), face);
  double u, v;
  if (support.ShapeType() == TopAbs_EDGE)
  {
    nearest.ParOnEdgeS2(1, u);
    double first, last;
    return BRep_Tool::CurveOnSurface(TopoDS::Edge(support), face, first, last)->Value(u);
  }
  nearest.ParOnFaceS2(1, u, v);
  return {u, v};
}

double Grid::distance(const gp_Pnt& p) const
{
  const auto at = foot(p);
  return surface->Value(at.X(), at.Y()).Distance(p);
}
} // namespace BRepExt::fairness

BRepExt::FillFairness BRepExt::measureFillFairness(const TopoDS_Face&     face,
                                                   const FairnessRequest& request,
                                                   int                    density,
                                                   const TopoDS_Face&     finerFit)
{
  using namespace fairness;
  if (face.IsNull() || request.sides.empty() || density < 16 || density > 2048
      || !(request.tolerance > 0) || !(request.g2Share > 0)
      || !(request.g1Degrees > 0 && request.g1Degrees < 90))
    fail("fairness",
         invalid_input,
         "expected a face, rim, positive tolerances and a grid of 16 to 2048");
  for (const auto& guide : request.guides)
    if (guide.IsNull() || BRep_Tool::Degenerated(guide))
      fail("fairness", invalid_input, "expected a regular guide edge");
  std::vector<gp_Pnt> rim;
  for (const auto& side : request.sides)
  {
    if (side.edge.IsNull() || BRep_Tool::Degenerated(side.edge) || side.order < 0 || side.order > 2
        || (side.order && side.support.IsNull()))
      fail("fairness", invalid_input, "invalid rim constraint");
    const auto points = sample(side.edge, 32).points;
    rim.insert(rim.end(), points.begin(), points.end());
  }
  FillFairness out;
  for (auto i = rim.begin(); i != rim.end(); ++i)
    for (auto j = rim.begin(); j != i; ++j)
      out.size = std::max(out.size, i->Distance(*j));
  if (!(out.size > 0))
    fail("fairness", invalid_input, "the rim has zero size");
  const Frame frame = rimFrame(face);
  Grid        grid(face, density);
  fields(grid, frame, out);
  sections(grid, frame, request, out);
  boundaryReadings(grid, frame, request, out);
  symmetry(grid, request, out);
  if (!finerFit.IsNull())
  {
    const Grid other(finerFit, density);
    double     difference = 0;
    for (const auto* g : {static_cast<const Grid*>(&grid), &other})
      for (int index : g->seedCells)
        difference = std::max(difference, (g == &grid ? other : grid).distance(g->cells[index].p));
    out.finerFitShare = difference / out.size;
  }
  return out;
}

double BRepExt::fillSectionChange(const TopoDS_Face& face,
                                  const gp_Pnt&      first,
                                  const gp_Pnt&      last,
                                  const gp_Vec&      translation,
                                  int                stations)
{
  const gp_Vec chord(first, last);
  if (face.IsNull() || !(chord.Magnitude() > 0) || stations < 1)
    fail("fairness",
         invalid_input,
         "expected a trimmed face, a nonzero section chord and interior stations");
  auto distance = [&](const gp_Pnt& p) {
    BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(p).Vertex(), face);
    if (!d.IsDone())
      fail("fairness", no_solution, "cannot measure the section clearance");
    return d.Value();
  };
  double change = 0;
  for (int i = 0; i < stations; ++i)
  {
    const gp_Pnt p = first.Translated(chord * ((i + 1.) / (stations + 1.)));
    change         = std::max(change, std::abs(distance(p) - distance(p.Translated(translation))));
  }
  return change / chord.Magnitude();
}
