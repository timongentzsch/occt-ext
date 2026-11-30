// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Operations.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepFilletExt_Untouched.hxx>
#include <BRepSurfaceExt_NormalSection.hxx>
#include <BRepSurfaceExt_Tools.hxx>
#include <GeomAlgoExt_ParameterRectangle.hxx>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepTools.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Tool.hxx>
#include <ShapeAnalysis_Surface.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Pln.hxx>

#include <algorithm>
#include <cmath>

namespace BRepExt
{
namespace
{
constexpr const char* op = "extendSheetEdge";

struct Depths
{
  double a, b;
};

Depths targetDepths(const TopoDS_Shape& target,
                    const gp_Pnt&       a,
                    const gp_Pnt&       b,
                    const gp_Vec&       outward,
                    SheetTargetHit      choice,
                    double              tolerance)
{
  const bool solid = target.ShapeType() == TopAbs_SOLID;
  if (!solid && target.ShapeType() != TopAbs_FACE)
    fail(op, unsupported_geometry, "target must be a planar face or a planar-walled solid");
  std::vector<Depths> hits;
  for (TopExp_Explorer it(target, TopAbs_FACE); it.More(); it.Next())
  {
    BRepAdaptor_Surface wall(TopoDS::Face(it.Current()));
    if (wall.GetType() != GeomAbs_Plane)
      fail(op, unsupported_geometry, "target walls must be planar");
    const auto   plane = wall.Plane();
    const gp_Vec m(plane.Axis().Direction());
    const double den = outward.Dot(m);
    if (std::abs(den) <= Precision::Angular())
      continue;
    const Depths hit{gp_Vec(a, plane.Location()).Dot(m) / den,
                     gp_Vec(b, plane.Location()).Dot(m) / den};
    const auto   front =
      BRepBuilderAPI_MakeEdge(a.Translated(outward * hit.a), b.Translated(outward * hit.b)).Edge();
    Untouched<BRepAlgoAPI_Cut> uncovered(front, it.Current());
    if (!uncovered.IsDone())
      fail(op, no_solution, "could not check target coverage");
    if (!TopExp_Explorer(uncovered.Shape(), TopAbs_EDGE).More())
      hits.push_back(hit);
    else if (solid)
    {
      Untouched<BRepAlgoAPI_Common> part(front, it.Current());
      if (!part.IsDone() || TopExp_Explorer(part.Shape(), TopAbs_EDGE).More())
        fail(op, unsupported_geometry, "a target wall meets only part of the edge span");
    }
  }
  if (hits.size() != (solid ? 2u : 1u))
    fail(op, no_solution, "target does not provide full-span transverse boundaries");
  if (solid)
  {
    if (hits[0].a > hits[1].a)
      std::swap(hits[0], hits[1]);
    if (hits[0].a + tolerance >= hits[1].a || hits[0].b + tolerance >= hits[1].b)
      fail(op, unsupported_geometry, "target walls meet or cross across the selected span");
    if (choice == SheetTargetHit::OutsideOnly)
    {
      if (std::min(hits[1].a, hits[1].b) <= tolerance)
        fail(op,
             unsupported_geometry,
             "outside-only extension requires a forward exit across the edge");
      return hits.front();
    }
    if (choice == SheetTargetHit::Last || std::max(hits[0].a, hits[0].b) <= tolerance)
      return hits.back();
  }
  return hits.front();
}

TopoDS_Face planarStrip(const TopoDS_Edge&    edge,
                        const gp_Pln&         plane,
                        const SheetExtension& extent,
                        const TopoDS_Shape&   target,
                        double                tolerance)
{
  if (BRepAdaptor_Curve(edge).GetType() != GeomAbs_Line)
    fail(op, unsupported_geometry, "a straight outer edge on the plane is required");
  TopoDS_Vertex va, vb;
  TopExp::Vertices(edge, va, vb, true);
  gp_Pnt a = BRep_Tool::Pnt(va), b = BRep_Tool::Pnt(vb);
  if (a.Distance(b) <= tolerance)
    fail(op, invalid_input, "the selected edge is shorter than tolerance");
  const gp_Dir normal  = plane.Position().XDirection().Crossed(plane.Position().YDirection());
  const gp_Vec outward = gp_Vec(a, b).Crossed(gp_Vec(normal)).Normalized();
  Depths       depth{extent.distance, extent.distance};
  if (!target.IsNull())
    depth = targetDepths(target, a, b, outward, extent.hit, tolerance);
  if (std::min(depth.a, depth.b) <= tolerance)
  {
    if (target.IsNull() || target.ShapeType() != TopAbs_SOLID
        || extent.hit != SheetTargetHit::OutsideOnly || std::max(depth.a, depth.b) <= tolerance)
      fail(op, no_solution, "the entire edge must reach the target going outward");
    // At the entry wall the new strip has zero width.
    const gp_Pnt crossing =
      a.Translated(gp_Vec(a, b) * std::clamp(depth.a / (depth.a - depth.b), 0., 1.));
    if (depth.a <= tolerance)
    {
      a       = crossing;
      depth.a = 0;
    }
    else
    {
      b       = crossing;
      depth.b = 0;
    }
  }
  BRepBuilderAPI_MakePolygon rim;
  rim.Add(b);
  rim.Add(a);
  if (depth.a > 0)
    rim.Add(a.Translated(outward * depth.a));
  if (depth.b > 0)
    rim.Add(b.Translated(outward * depth.b));
  rim.Close();
  if (!rim.IsDone())
    fail(op, no_solution, "could not construct the extension boundary");
  BRepBuilderAPI_MakeFace strip(plane, rim.Wire());
  if (!strip.IsDone())
    fail(op, no_solution, "could not construct the extension strip");
  return strip.Face();
}

TopoDS_Face extrusionStrip(OcctKernel&           kernel,
                           const TopoDS_Face&    face,
                           const TopoDS_Edge&    edge,
                           const SheetExtension& extent,
                           double                tolerance)
{
  double u0, u1, v0, v1;
  BRepTools::UVBounds(face, u0, u1, v0, v1);
  if (extent.target || BRep_Tool::IsClosed(edge, face)
      || !GeomAlgoExt::parameterRectangle(face, u0, u1, v0, v1))
    fail(op,
         unsupported_geometry,
         "curved sheets require a distance and a full outside side of a parameter rectangle");
  const int  side    = surfacing::boundarySide(op, face, edge);
  const auto surface = BRep_Tool::Surface(face);
  if (side >= 2)
    return BRepBuilderAPI_MakeFace(surface,
                                   u0,
                                   u1,
                                   side == 2 ? v0 - extent.distance : v1,
                                   side == 2 ? v0 : v1 + extent.distance,
                                   tolerance)
      .Face();
  const gp_Vec ruling(surface->Value(u0, v0), surface->Value(u0, v1));
  if (ruling.Magnitude() <= tolerance)
    fail(op, invalid_input, "the ruling is shorter than tolerance");
  const auto section = surface->VIso(v0);
  if (!surfacing::isNormalSection(section, gp_Dir(ruling), tolerance))
    fail(op, unsupported_geometry, "the section must lie in a plane normal to the ruling");

  struct Temporary
  {
    OcctKernel& kernel;
    uint32_t    id;

    ~Temporary() { release(kernel, id); }
  };

  const auto      profile = BRepBuilderAPI_MakeEdge(section, u0, u1).Edge();
  const Temporary source{kernel, store(kernel, BRepBuilderAPI_MakeWire(profile).Wire())};
  const Temporary continued{
    kernel,
    extendCurve(kernel, source.id, side == 0, extent.shape, extent.distance, 0, tolerance)
      .resultId};
  BRepTools_WireExplorer walk(TopoDS::Wire(get(kernel, continued.id)));
  if (side == 1)
    walk.Next();
  BRepPrimAPI_MakePrism sweep(walk.Current(), ruling);
  if (!sweep.IsDone() || sweep.Shape().ShapeType() != TopAbs_FACE)
    fail(op, no_solution, "could not extrude the continued section");
  auto strip = TopoDS::Face(sweep.Shape());
  // A sweep takes its side from the direction of its edge: give it the sheet's, which it
  // shares the tangent plane with at the join.
  gp_Pnt join, onStrip;
  gp_Vec du, dv, ds, dt;
  surface->D1(side == 0 ? u0 : u1, (v0 + v1) / 2, join, du, dv);
  const auto swept = BRep_Tool::Surface(strip);
  const auto at    = ShapeAnalysis_Surface(swept).ValueOfUV(join, tolerance);
  swept->D1(at.X(), at.Y(), onStrip, ds, dt);
  if ((ds.Crossed(dt).Dot(du.Crossed(dv)) < 0) != (strip.Orientation() == TopAbs_REVERSED))
    strip.Reverse();
  return strip;
}
} // namespace

EvolutionData extendSheetEdge(OcctKernel&           kernel,
                              uint32_t              faceId,
                              uint32_t              edgeId,
                              const SheetExtension& extent,
                              double                tolerance)
{
  const auto& input = get(kernel, faceId);
  if (input.ShapeType() != TopAbs_FACE || !std::isfinite(tolerance) || tolerance <= 0
      || !std::isfinite(extent.distance) || extent.distance < 0
      || (!extent.target && extent.distance <= tolerance) || extent.shape < CurveExtension::Natural
      || extent.shape > CurveExtension::Reflective || extent.hit < SheetTargetHit::First
      || extent.hit > SheetTargetHit::OutsideOnly)
    fail(
      op,
      invalid_input,
      "a face, positive tolerance, sheet shape, limit and outward distance or target are required");
  const auto face = TopoDS::Face(input.Oriented(TopAbs_FORWARD));
  const auto edge =
    TopoDS::Edge(subShapes(kernel, op, BRepTools::OuterWire(face), {edgeId}, TopAbs_EDGE).front());
  BRepAdaptor_Surface support(face);
  TopoDS_Face         strip;
  if (support.GetType() == GeomAbs_Plane)
    strip = planarStrip(edge,
                        support.Plane(),
                        extent,
                        extent.target ? get(kernel, extent.target) : TopoDS_Shape(),
                        tolerance);
  else if (support.GetType() == GeomAbs_Cylinder || support.GetType() == GeomAbs_SurfaceOfExtrusion)
    strip = extrusionStrip(kernel, face, edge, extent, tolerance);
  else
    fail(op, unsupported_geometry, "requires a plane, cylinder or linear extrusion");
  Untouched<BRepAlgoAPI_Common> overlap(face, strip);
  if (!overlap.IsDone() || TopExp_Explorer(overlap.Shape(), TopAbs_FACE).More())
    fail(op, no_solution, "extension overlaps the original face");
  TopoDS_Shape result = strip;
  if (extent.modify)
  {
    Untouched<BRepAlgoAPI_Fuse> join(face, strip);
    if (!join.IsDone())
      fail(op, no_solution, "could not join the extension to the face");
    join.SimplifyResult();
    TopExp_Explorer faces(join.Shape(), TopAbs_FACE);
    if (!faces.More())
      fail(op, no_solution, "extension produced no face");
    result = faces.Current();
    faces.Next();
    if (faces.More())
    {
      BRepBuilderAPI_Sewing sew(tolerance);
      sew.Add(join.Shape());
      sew.Perform();
      result = sew.SewedShape();
      if (result.IsNull() || result.ShapeType() != TopAbs_SHELL)
        fail(op, no_solution, "extension did not produce one connected sheet");
    }
  }
  if (!BRepCheck_Analyzer(result).IsValid())
    fail(op, no_solution, "invalid extended sheet");
  if (input.Orientation() == TopAbs_REVERSED)
    result.Reverse();
  return stored(kernel, result);
}
} // namespace BRepExt
