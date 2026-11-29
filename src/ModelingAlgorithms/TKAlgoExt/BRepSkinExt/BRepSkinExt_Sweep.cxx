// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Checks.hxx>
#include <BRepOffsetExt_Parts.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepTools_ReShape.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GProp_PEquation.hxx>
#include <GeomConvert.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_Plane.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>
#include <gp_Pln.hxx>

namespace BRepExt
{
namespace
{
// A spline lies in the convex hull of its poles (positive weights), so poles that spread no
// more than the tolerance across a plane bound the whole face's distance to it.
TopoDS_Shape withTrimmedPlanes(const TopoDS_Shape& swept, double tolerance)
{
  BRepTools_ReShape reshape;
  for (TopExp_Explorer it(swept, TopAbs_FACE); it.More(); it.Next())
  {
    const TopoDS_Face face    = TopoDS::Face(it.Current().Oriented(TopAbs_FORWARD));
    const auto        surface = BRep_Tool::Surface(face);
    if (!surface->IsKind(STANDARD_TYPE(Geom_BSplineSurface))
        && !surface->IsKind(STANDARD_TYPE(Geom_BezierSurface)))
      continue;
    const auto                       spline = GeomConvert::SurfaceToBSplineSurface(surface);
    const auto&                      poles  = spline->Poles();
    const NCollection_Array1<gp_Pnt> points(poles(poles.LowerRow(), poles.LowerCol()),
                                            1,
                                            poles.Length());
    const GProp_PEquation            fit(points, std::min(tolerance, BRep_Tool::Tolerance(face)));
    if (!fit.IsPlanar())
      continue;
    double u0, u1, v0, v1;
    surface->Bounds(u0, u1, v0, v1);
    gp_Pnt at;
    gp_Vec du, dv;
    surface->D1((u0 + u1) / 2, (v0 + v1) / 2, at, du, dv);
    gp_Pln plane = fit.Plane();
    // The plane faces the way the spline did, so the face keeps its side of the body.
    if (du.Crossed(dv).Dot(gp_Vec(plane.Axis().Direction())) < 0)
      plane.UReverse();
    TopoDS_Face  planar;
    BRep_Builder builder;
    builder.MakeFace(planar, new Geom_Plane(plane), BRep_Tool::Tolerance(face));
    for (TopoDS_Iterator wire(face); wire.More(); wire.Next())
      builder.Add(planar, wire.Value());
    reshape.Replace(face, planar);
  }
  const TopoDS_Shape result = reshape.Apply(swept);
  if (!BRepCheck_Analyzer(result).IsValid())
    fail("sweep", no_solution, "the trimmed planes do not make a valid sweep");
  return result;
}
} // namespace

EvolutionData sweep(OcctKernel&         kernel,
                    uint32_t            profile,
                    uint32_t            path,
                    const SweepOptions& o,
                    double              tolerance)
{
  // Twist and guides need frames of our own; the stock builder has corners and closed paths.
  const bool framed = o.twist != 0 || !o.guides.empty();
  if (o.corner < SweepCorner::Transformed || o.corner > SweepCorner::Round
      || o.guideMethod < GuideMethod::Point || o.guideMethod > GuideMethod::Curve)
    fail("sweep", invalid_input, "invalid corner or guide method");
  if (framed && o.parallel)
    fail("sweep", invalid_input, "twist and guides need normal alignment");
  const EvolutionData made =
    framed ? sweepFramed(kernel,
                         profile,
                         path,
                         o.twist,
                         o.scale,
                         o.guides,
                         o.guideMethod,
                         tolerance,
                         o.solid)
           : sweepSection(kernel, profile, path, o.scale, o.corner, o.parallel, o.solid, tolerance);
  if (!o.simplify && !(framed && o.solid))
    return made;
  const TopoDS_Shape swept = get(kernel, made.resultId);
  release(kernel, made.resultId);
  try
  {
    const TopoDS_Shape result = o.simplify ? withTrimmedPlanes(swept, tolerance) : swept;
    if (framed && o.solid)
    {
      if (result.ShapeType() != TopAbs_SOLID)
        fail("sweep", no_solution, "the framed sweep did not close into one solid");
      if (intersectsItself(result))
        fail("sweep", no_solution, "the framed solid intersects itself");
    }
    return stored(kernel, result);
  }
  catch (const Standard_Failure& error)
  {
    fail("sweep", no_solution, error.what());
  }
}
} // namespace BRepExt
