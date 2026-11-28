// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepSkinExt_ThroughSections.hxx>
#include <BRepSurfaceExt_Tools.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>

#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRep_Tool.hxx>
#include <GeomLib_IsPlanarSurface.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>

#include <cmath>

namespace BRepExt
{
EvolutionData skinBetween(OcctKernel& kernel, LoftEnd first, LoftEnd last, double tolerance)
{
  const char* op = "skinBetween";
  if (!std::isfinite(tolerance) || tolerance <= 0.)
    fail(op, invalid_input, "positive finite tolerance required");
  for (const auto& end : {first, last})
    if (end.order < 0 || end.order > 2 || !std::isfinite(end.tension) || end.tension <= 0.
        || end.tension > 10.)
      fail(op, invalid_input, "end order must be 0 to 2 and tension in (0,10]");

  const auto& a = get(kernel, first.profile);
  const auto& b = get(kernel, last.profile);
  if (a.IsSame(b))
    fail(op, invalid_input, "two distinct sections required");
  if (first.support || last.support)
  {
    if (!first.support || !last.support || a.ShapeType() != TopAbs_EDGE
        || b.ShapeType() != TopAbs_EDGE)
      fail(op, unsupported_geometry, "a supported strip requires two edges with adjacent faces");
    return bridgeSurface(kernel,
                         first.profile,
                         first.support,
                         last.profile,
                         last.support,
                         first.order,
                         last.order,
                         first.tension,
                         last.tension,
                         tolerance);
  }

  const bool caps = a.ShapeType() == TopAbs_FACE && b.ShapeType() == TopAbs_FACE;
  if (first.tension != 1. || last.tension != 1. || (!caps && (first.order || last.order)))
    fail(op,
         unsupported_geometry,
         "free sections require positional ends and cap tensions must be one");
  std::vector<TopoDS_Wire> wires;
  for (const auto& shape : {a, b})
  {
    if (caps)
    {
      const auto      face = TopoDS::Face(shape);
      TopExp_Explorer it(face, TopAbs_WIRE);
      if (!it.More() || !GeomLib_IsPlanarSurface(BRep_Tool::Surface(face), tolerance).IsPlanar())
        fail(op, unsupported_geometry, "a cap must be planar and have one closed boundary");
      wires.push_back(TopoDS::Wire(it.Current()));
      it.Next();
      if (it.More() || !BRep_Tool::IsClosed(wires.back()))
        fail(op, unsupported_geometry, "a cap must have one closed boundary");
    }
    else if (shape.ShapeType() == TopAbs_WIRE)
      wires.push_back(TopoDS::Wire(shape));
    else if (shape.ShapeType() == TopAbs_EDGE)
      wires.push_back(BRepBuilderAPI_MakeWire(TopoDS::Edge(shape)).Wire());
    else
      fail(op, unsupported_geometry, "select two curves or two cap faces");
  }
  return stored(kernel, throughWires(wires, {}, {}, caps, false));
}
} // namespace BRepExt
