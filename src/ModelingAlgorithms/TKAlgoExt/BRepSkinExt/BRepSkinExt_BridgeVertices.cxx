// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRep_Tool.hxx>
#include <Geom_BezierCurve.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>

#include <cmath>

namespace BRepExt
{
EvolutionData skinBridgeVertices(OcctKernel& kernel,
                                 LoftVertex  first,
                                 LoftVertex  last,
                                 double      tolerance)
{
  const char* op = "skinBridgeVertices";
  if (!std::isfinite(tolerance) || tolerance <= 0.)
    fail(op, invalid_input, "positive finite tolerance required");
  const auto vertex = [&](const LoftVertex& end) {
    if (end.order < 0 || end.order > 3 || !std::isfinite(end.speed) || end.speed <= 0.
        || !std::isfinite(end.acceleration) || !std::isfinite(end.jerk))
      fail(op, invalid_input, "order must be 0 to 3 with positive speed and finite end controls");
    const auto& shape = get(kernel, end.vertex);
    if (shape.ShapeType() != TopAbs_VERTEX)
      fail(op, invalid_input, "an end selection must be a vertex");
    return TopoDS::Vertex(shape);
  };
  const auto   a = vertex(first), b = vertex(last);
  const double length = BRep_Tool::Pnt(a).Distance(BRep_Tool::Pnt(b));
  if (!(length > tolerance))
    fail(op, invalid_input, "the bridge vertices coincide");
  const int degree = first.order + last.order + 1;
  if (degree == 1)
    return stored(kernel, BRepBuilderAPI_MakeEdge(a, b).Edge());
  NCollection_Array1<gp_Pnt> poles(1, degree + 1);
  const auto setEnd = [&](const LoftVertex& end, const TopoDS_Vertex& v, int index, int step) {
    const gp_Pnt anchor = BRep_Tool::Pnt(v);
    poles(index)        = anchor;
    if (!end.order)
      return;
    if (!end.edge || get(kernel, end.edge).ShapeType() != TopAbs_EDGE)
      fail(op, invalid_input, "a derivative needs an incident edge");
    const auto    edge = TopoDS::Edge(get(kernel, end.edge));
    TopoDS_Vertex low, high;
    TopExp::Vertices(edge, low, high);
    if (low.IsNull() || high.IsNull() || low.IsSame(high) || BRep_Tool::Degenerated(edge))
      fail(op, unsupported_geometry, "an open regular support edge is required");
    if (!v.IsSame(low) && !v.IsSame(high))
      fail(op, invalid_input, "the selected vertex must be an end of its support");
    BRepAdaptor_Curve curve(edge);
    const bool        atLow = v.IsSame(low);
    const double      u     = atLow ? curve.FirstParameter() : curve.LastParameter();
    const double      sign  = atLow ? -1. : 1.;
    gp_Pnt            p;
    gp_Vec            d, dd, ddd;
    if (end.order == 3)
      curve.D3(u, p, d, dd, ddd);
    else if (end.order == 2)
      curve.D2(u, p, d, dd);
    else
      curve.D1(u, p, d);
    const double speed = d.Magnitude();
    if (!(speed > gp::Resolution()) || !std::isfinite(speed))
      fail(op, unsupported_geometry, "support tangent is singular");
    const gp_Vec tangent = d / speed;
    const double v1      = length * end.speed;
    const gp_Vec p1      = tangent * (sign * v1 / degree);
    poles(index + step)  = anchor.Translated(p1);
    if (end.order < 2)
      return;
    const gp_Vec scaledD2   = dd / speed / speed;
    const double tangential = scaledD2.Dot(tangent);
    const gp_Vec curvature  = scaledD2 - tangent * tangential;
    const double v2         = length * end.acceleration;
    const gp_Vec p2 = (curvature * (v1 * v1) + tangent * (sign * v2)) / (degree * (degree - 1));
    poles(index + 2 * step) = anchor.Translated(2. * p1 + p2);
    if (end.order < 3)
      return;
    const gp_Vec scaledD3 = ddd / speed / speed / speed;
    // Differentiate the unit-speed curvature; its tangent component is -|K|².
    const gp_Vec third = scaledD3 - tangent * (scaledD3.Dot(tangent) + curvature.SquareMagnitude())
                         - 3. * tangential * curvature;
    const gp_Vec p3    = (third * (sign * v1 * v1 * v1) + curvature * (3. * v1 * v2)
                          + tangent * (sign * length * end.jerk))
                         / (degree * (degree - 1) * (degree - 2));
    poles(index + 3 * step) = anchor.Translated(3. * p1 + 3. * p2 + p3);
  };
  setEnd(first, a, 1, 1);
  setEnd(last, b, degree + 1, -1);
  for (const auto& pole : poles)
    if (!std::isfinite(pole.X()) || !std::isfinite(pole.Y()) || !std::isfinite(pole.Z()))
      fail(op, invalid_input, "bridge derivatives exceed the finite model range");
  BRepBuilderAPI_MakeEdge made(new Geom_BezierCurve(poles), a, b);
  if (!made.IsDone())
    fail(op, no_solution, "failed to build the bridge between its endpoints");
  return stored(kernel, made.Edge());
}
} // namespace BRepExt
