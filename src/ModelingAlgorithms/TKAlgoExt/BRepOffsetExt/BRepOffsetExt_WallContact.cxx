// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepOffsetExt_Solid.hxx>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRep_Tool.hxx>
#include <GeomAlgoExt_Cancel.hxx>
#include <GeomAlgoExt_ModelTolerance.hxx>
#include <IntAna_QuadQuadGeo.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <optional>

namespace BRepExt
{
namespace
{
struct WallPlane
{
  TopoDS_Face face;
  gp_Pln      plane; // Outward support relative to a body vertex.
  double      inset; // Zero for an opening.

  gp_Pln shifted() const
  {
    return gp_Pln(plane.Location().Translated(-inset * gp_Vec(plane.Axis().Direction())),
                  plane.Axis().Direction());
  }
};

double signedDistance(const gp_Pln& plane, const gp_Pnt& point)
{
  return gp_Vec(plane.Location(), point).Dot(plane.Axis().Direction());
}

//! Keep a point in the section of the meeting plane. When a new halfspace cuts it off,
//! its boundary must intersect the previous section. Clip that line to the prior halfspaces.
bool hasContactPoint(const gp_Pln& meeting, const std::vector<WallPlane>& walls, double slack)
{
  gp_Pnt point = meeting.Location();
  for (size_t i = 0; i < walls.size(); ++i)
  {
    if (signedDistance(walls[i].plane, point) + walls[i].inset <= slack)
      continue;
    checkCancelled("shell");
    const IntAna_QuadQuadGeo cut(meeting, walls[i].shifted(), tolerance::rounding(1), slack);
    if (!cut.IsDone() || cut.TypeInter() != IntAna_Line)
      return false;
    const gp_Lin line = cut.Line(1);
    double first = -std::numeric_limits<double>::infinity();
    double last  = std::numeric_limits<double>::infinity();
    for (size_t j = 0; j < i; ++j)
    {
      const WallPlane& wall = walls[j];
      const double room = -signedDistance(wall.plane, line.Location()) - wall.inset;
      const double slope = wall.plane.Axis().Direction().Dot(line.Direction());
      if (std::abs(slope) <= tolerance::rounding(1))
      {
        if (room < -slack)
          return false;
      }
      else if (slope > 0)
        last = std::min(last, room / slope);
      else
        first = std::max(first, room / slope);
      if (first > last)
        return false;
    }
    point = line.Location().Translated(gp_Vec(line.Direction()) * std::clamp(0.0, first, last));
  }
  return std::all_of(walls.begin(), walls.end(), [&](const WallPlane& wall) {
    return signedDistance(wall.plane, point) + wall.inset <= slack;
  });
}
} // namespace

bool planarWallContact(const TopoDS_Shape& solid, const std::vector<TopoDS_Shape>& openings,
                       double thickness)
try
{
  // Remove a common placement before comparing plane separations, including on distant parts.
  const TopoDS_Shape    body    = solid.Located(TopLoc_Location());
  const TopLoc_Location unplace = solid.Location().Inverted();
  ShapeSet              open;
  for (const TopoDS_Shape& face : openings)
    open.Add(face.Moved(unplace));
  TopExp_Explorer firstVertex(body, TopAbs_VERTEX);
  if (!firstVertex.More())
    return false;
  const gp_Pnt           origin = BRep_Tool::Pnt(TopoDS::Vertex(firstVertex.Current()));
  const double           slack  = tolerance::rounding(thickness);
  std::vector<WallPlane> walls;
  std::optional<gp_Pln>  meeting;
  std::map<std::array<double, 3>, size_t> byNormal;
  for (TopExp_Explorer f(body, TopAbs_FACE); f.More(); f.Next())
  {
    checkCancelled("shell");
    const TopoDS_Face         face = TopoDS::Face(f.Current());
    const BRepAdaptor_Surface surface(face, false);
    if (surface.GetType() != GeomAbs_Plane
        || (face.Orientation() != TopAbs_FORWARD && face.Orientation() != TopAbs_REVERSED))
      return false;
    const gp_Pln support = surface.Plane();
    gp_Dir       normal  = support.Axis().Direction();
    if (support.Direct() == (face.Orientation() == TopAbs_REVERSED))
      normal.Reverse();
    const WallPlane next{face, gp_Pln(gp_Pnt(support.Location().XYZ() - origin.XYZ()), normal),
                         open.Contains(face) ? 0.0 : thickness};
    const auto opposite = byNormal.find({-normal.X(), -normal.Y(), -normal.Z()});
    if (opposite != byNormal.end())
    {
      const WallPlane& wall = walls[opposite->second];
      const double travel = wall.inset + next.inset;
      const double width = -signedDistance(wall.plane, next.plane.Location());
      if (width < travel)
        return false;
      if (travel > 0 && width == travel)
        meeting = wall.shifted();
    }
    // A convex solid has only one complete facet with a given outward normal.
    if (!byNormal.emplace(std::array{normal.X(), normal.Y(), normal.Z()}, walls.size()).second)
      return false;
    walls.push_back(next);
  }
  if (!meeting)
    return false;

  // Each plane must bound the whole polyhedron and its face must own the entire facet.
  // A partly opened coplanar subdivision cannot constrain the whole cavity.
  for (TopExp_Explorer e(body, TopAbs_EDGE); e.More(); e.Next())
    if (BRepAdaptor_Curve(TopoDS::Edge(e.Current())).GetType() != GeomAbs_Line)
      return false;
  ShapeSet vertices;
  TopExp::MapShapes(body, TopAbs_VERTEX, vertices);
  for (const WallPlane& wall : walls)
  {
    checkCancelled("shell");
    ShapeSet incident;
    TopExp::MapShapes(wall.face, TopAbs_VERTEX, incident);
    for (const TopoDS_Shape& vertex : vertices)
    {
      const gp_Pnt p(BRep_Tool::Pnt(TopoDS::Vertex(vertex)).XYZ() - origin.XYZ());
      const double d = signedDistance(wall.plane, p);
      if (incident.Contains(vertex) ? std::abs(d) > slack : d >= -slack)
        return false;
    }
  }
  return hasContactPoint(*meeting, walls, slack) && BRepCheck_Analyzer(solid).IsValid();
}
catch (const Standard_Failure&)
{
  checkCancelled("shell");
  return false;
}
} // namespace BRepExt
