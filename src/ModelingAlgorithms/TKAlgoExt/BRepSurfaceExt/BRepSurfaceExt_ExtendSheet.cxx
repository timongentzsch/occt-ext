// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Operations.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepFilletExt_Untouched.hxx>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Pln.hxx>

#include <cmath>

namespace BRepExt
{
EvolutionData extendSheet(OcctKernel&           kernel,
                          uint32_t              faceId,
                          uint32_t              edgeId,
                          const SheetExtension& extent,
                          double                tolerance)
{
  constexpr const char* op    = "extendSheet";
  const auto&           input = get(kernel, faceId);
  if (input.ShapeType() != TopAbs_FACE || !std::isfinite(tolerance) || tolerance <= 0
      || !std::isfinite(extent.distance) || extent.distance < 0
      || (!extent.target && extent.distance <= tolerance))
    fail(op,
         invalid_input,
         "a face, positive tolerance and an outward distance or target are required");
  const auto face = TopoDS::Face(input.Oriented(TopAbs_FORWARD));
  const auto edge =
    TopoDS::Edge(subShapes(kernel, op, BRepTools::OuterWire(face), {edgeId}, TopAbs_EDGE).front());
  BRepAdaptor_Surface support(face);
  if (support.GetType() != GeomAbs_Plane || BRepAdaptor_Curve(edge).GetType() != GeomAbs_Line)
    fail(op, unsupported_geometry, "a straight outer edge on a planar face is required");

  TopoDS_Vertex va, vb;
  TopExp::Vertices(edge, va, vb, true);
  const gp_Pnt a = BRep_Tool::Pnt(va), b = BRep_Tool::Pnt(vb);
  if (a.Distance(b) <= tolerance)
    fail(op, invalid_input, "the selected edge is shorter than tolerance");
  const gp_Pln plane   = support.Plane();
  const gp_Dir normal  = plane.Position().XDirection().Crossed(plane.Position().YDirection());
  const gp_Vec outward = gp_Vec(a, b).Crossed(gp_Vec(normal)).Normalized();
  double       da = extent.distance, db = extent.distance;
  if (extent.target)
  {
    const auto& target = get(kernel, extent.target);
    if (target.ShapeType() != TopAbs_FACE)
      fail(op, unsupported_geometry, "target must be a planar face");
    BRepAdaptor_Surface wall(TopoDS::Face(target));
    if (wall.GetType() != GeomAbs_Plane)
      fail(op, unsupported_geometry, "target must be a planar face");
    const auto   targetPlane = wall.Plane();
    const gp_Vec m(targetPlane.Axis().Direction());
    const double denominator = outward.Dot(m);
    if (std::abs(denominator) <= Precision::Angular())
      fail(op, no_solution, "extension is parallel to the target");
    da = gp_Vec(a, targetPlane.Location()).Dot(m) / denominator;
    db = gp_Vec(b, targetPlane.Location()).Dot(m) / denominator;
    if (std::min(da, db) <= tolerance)
      fail(op, no_solution, "the entire edge must reach the target going outward");
    const auto front =
      BRepBuilderAPI_MakeEdge(a.Translated(outward * da), b.Translated(outward * db)).Edge();
    Untouched<BRepAlgoAPI_Cut> uncovered(front, target);
    if (!uncovered.IsDone() || TopExp_Explorer(uncovered.Shape(), TopAbs_EDGE).More())
      fail(op, no_solution, "the finite target does not cover the entire new edge");
  }
  auto rim =
    BRepBuilderAPI_MakePolygon(b, a, a.Translated(outward * da), b.Translated(outward * db), true);
  BRepBuilderAPI_MakeFace strip(plane, rim.Wire());
  if (!strip.IsDone())
    fail(op, no_solution, "could not construct the extension strip");
  Untouched<BRepAlgoAPI_Common> overlap(face, strip.Face());
  if (!overlap.IsDone() || TopExp_Explorer(overlap.Shape(), TopAbs_FACE).More())
    fail(op, no_solution, "extension overlaps the original face");
  Untouched<BRepAlgoAPI_Fuse> join(face, strip.Face());
  if (!join.IsDone())
    fail(op, no_solution, "could not join the extension to the face");
  join.SimplifyResult();
  TopExp_Explorer faces(join.Shape(), TopAbs_FACE);
  if (!faces.More())
    fail(op, no_solution, "extension produced no face");
  // The union keeps the side of the forward face it was given.
  auto result = faces.Current();
  if (input.Orientation() == TopAbs_REVERSED)
    result.Reverse();
  faces.Next();
  if (faces.More() || !BRepCheck_Analyzer(result).IsValid())
    fail(op, no_solution, "extension did not produce one valid face");
  return stored(kernel, result);
}
} // namespace BRepExt
