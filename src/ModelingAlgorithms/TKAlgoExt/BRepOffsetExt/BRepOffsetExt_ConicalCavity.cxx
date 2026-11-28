// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepOffsetExt_Solid.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <gp_Lin.hxx>

#include <algorithm>
#include <array>
#include <cmath>

namespace BRepExt
{
namespace
{
struct End
{
  TopoDS_Face cap;
  gp_Pnt      centre;
  double      radius = 0;
  bool        open   = false;
};

// A single complete circle bounds a disk. An annulus, a sector or a trimmed side
// with another boundary does not enclose the meridian used below.
bool diskEnd(End& end, const gp_Lin& axis)
{
  TopExp_Explorer edge(end.cap, TopAbs_EDGE);
  if (!edge.More())
    return false;
  const BRepAdaptor_Curve rim(TopoDS::Edge(edge.Current()));
  edge.Next();
  if (edge.More() || rim.GetType() != GeomAbs_Circle
      || std::abs(rim.LastParameter() - rim.FirstParameter() - 2 * M_PI) > Precision::Angular())
    return false;
  const gp_Circ circle = rim.Circle();
  if (!circle.Axis().Direction().IsParallel(axis.Direction(), Precision::Angular())
      || axis.Distance(circle.Location()) > Precision::Confusion())
    return false;
  end.centre = circle.Location();
  end.radius = circle.Radius();
  return true;
}
} // namespace

std::optional<ConeCavity> clippedConeCavity(const TopoDS_Shape&              solid,
                                            const std::vector<TopoDS_Shape>& openings,
                                            double                           wall,
                                            Lineage&                         walls)
{
  if (openings.empty())
    return std::nullopt;
  TopoDS_Face        side;
  std::array<End, 2> ends;
  size_t             caps = 0;
  for (TopExp_Explorer faces(solid, TopAbs_FACE); faces.More(); faces.Next())
  {
    const TopoDS_Face face = TopoDS::Face(faces.Current());
    const auto        type = BRepAdaptor_Surface(face, false).GetType();
    if (type == GeomAbs_Cone && side.IsNull())
      side = face;
    else if (type == GeomAbs_Plane && caps < ends.size())
      ends[caps++].cap = face;
    else
      return std::nullopt;
  }
  if (side.IsNull() || caps == 0)
    return std::nullopt;
  const BRepAdaptor_Surface surface(side);
  if (std::abs(surface.LastUParameter() - surface.FirstUParameter() - 2 * M_PI)
      > Precision::Angular())
    return std::nullopt;
  const gp_Cone cone = surface.Cone();
  for (size_t i = 0; i < caps; ++i)
  {
    if (!diskEnd(ends[i], gp_Lin(cone.Axis())))
      return std::nullopt;
    ends[i].open = std::any_of(openings.begin(), openings.end(), [&](const TopoDS_Shape& f) {
      return f.IsSame(ends[i].cap);
    });
  }
  if (std::any_of(openings.begin(), openings.end(), [&](const TopoDS_Shape& f) {
        return f.IsSame(side);
      }))
    return std::nullopt;
  if (caps == 1)
    ends[1].centre = cone.Apex();
  else if (ends[0].radius < ends[1].radius)
    std::swap(ends[0], ends[1]);
  const auto&  wide   = ends[0];
  const auto&  narrow = ends[1];
  const gp_Vec toApex(wide.centre, cone.Apex());
  const double length = toApex.Magnitude();
  if (length <= Precision::Confusion())
    return std::nullopt;
  const gp_Dir axis(toApex);
  const double height = gp_Vec(wide.centre, narrow.centre).Dot(axis);
  const double slope  = wide.radius / length;
  if (height <= 0
      || std::abs(wide.radius - slope * height - narrow.radius) > Precision::Confusion())
    return std::nullopt;

  // Fork dc0596466b translated the meridian by its unit normal: the inner radius
  // is R - slope*z - wall*sqrt(1 + slope^2) and its positive branch ends at zero.
  const double apex = (wide.radius - wall * std::hypot(1.0, slope)) / slope;
  const double top  = height - (!narrow.cap.IsNull() && !narrow.open ? wall : 0);
  if (apex > top || !BRepCheck_Analyzer(solid).IsValid())
    return std::nullopt;
  const double bottom = wide.open ? 0 : wall;
  ConeCavity   cavity;
  if (narrow.open)
    cavity.sealedOpening = narrow.cap;
  if (apex <= bottom)
    return cavity; // The retained surfaces enclose no positive volume.

  const double innerHeight = apex - bottom, innerRadius = slope * innerHeight;
  if (std::min(innerHeight, innerRadius) <= Precision::Confusion())
    fail("shell", no_solution, "the conical cavity is below the geometric resolution", {side});
  BRepPrimAPI_MakeCone inner(gp_Ax2(wide.centre.Translated(bottom * gp_Vec(axis)), axis),
                             innerRadius,
                             0,
                             innerHeight);
  cavity.tool = inner.Shape();
  walls.set(side, {inner.Cone().LateralFace()});
  walls.set(wide.cap, {inner.Cone().BottomFace()});
  if (!narrow.cap.IsNull())
    walls.set(narrow.cap, {});
  walls.within(cavity.tool);
  return cavity;
}
} // namespace BRepExt
