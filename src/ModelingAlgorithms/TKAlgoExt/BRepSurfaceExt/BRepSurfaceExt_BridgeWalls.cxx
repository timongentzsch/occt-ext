// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepSurfaceExt_Bridge.hxx>
#include <BRepToolsExt_Checks.hxx>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box2d.hxx>
#include <IntAna_QuadQuadGeo.hxx>
#include <NCollection_Map.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>

#include <cmath>
#include <tuple>

namespace BRepExt
{
namespace
{
constexpr const char* op = "bridgeWalls";
using FaceSet            = NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>;

struct WallBand
{
  TopoDS_Face face;
  gp_Pln      plane;
  gp_Dir      direction;
  double      start, end, near, far;
};

gp_Dir orientedNormal(const TopoDS_Face& face, const gp_Pln& plane)
{
  auto n = plane.Position().XDirection().Crossed(plane.Position().YDirection());
  return face.Orientation() == TopAbs_REVERSED ? n.Reversed() : n;
}

WallBand band(const TopoDS_Face& face,
              const gp_Pln&      plane,
              const gp_Dir&      otherNormal,
              const gp_Lin&      seam,
              bool               flip,
              double             tol)
{
  const gp_Dir normal = orientedNormal(face, plane);
  gp_Dir       side(gp_Vec(otherNormal) - gp_Vec(normal) * normal.Dot(otherNormal));
  const auto   uv = [&](const gp_Pnt& point) {
    const gp_Vec v(seam.Location(), point);
    return gp_Pnt2d(v.Dot(gp_Vec(seam.Direction())), v.Dot(gp_Vec(side)));
  };
  Bnd_Box2d bounds;
  int       edges = 0;
  for (TopExp_Explorer it(face, TopAbs_EDGE); it.More(); it.Next())
  {
    BRepAdaptor_Curve c(TopoDS::Edge(it.Current()));
    if (c.GetType() != GeomAbs_Line)
      fail(op, unsupported_geometry, "wall trims must form a straight-sided rectangle");
    const auto p = uv(c.Value(c.FirstParameter())), q = uv(c.Value(c.LastParameter()));
    if (std::abs(p.X() - q.X()) > tol && std::abs(p.Y() - q.Y()) > tol)
      fail(op, unsupported_geometry, "wall rectangle must run parallel to the intersection");
    bounds.Add(p);
    bounds.Add(q);
    ++edges;
  }
  if (edges != 4 || !BRepCheck_Analyzer(face).IsValid())
    fail(op, unsupported_geometry, "each wall must be a valid four-sided rectangle");
  double s0, s1, x0, x1;
  bounds.Get(s0, x0, s1, x1);
  if ((x1 <= tol) != flip)
  {
    side.Reverse();
    std::tie(x0, x1) = std::pair{-x1, -x0};
  }
  return {face, plane, side, s0, s1, x0, x1};
}

surfacing::Boundary trimWall(const WallBand& wall, const gp_Lin& seam, double setback, double tol)
{
  if (setback < wall.near - tol || setback >= wall.far - tol)
    fail(op, no_solution, "the rail falls outside its wall or consumes it");
  const auto point = [&](double s, double depth) {
    return seam.Location().Translated(gp_Vec(seam.Direction()) * s
                                      + gp_Vec(wall.direction) * depth);
  };
  BRepBuilderAPI_MakePolygon outline;
  outline.Add(point(wall.start, setback));
  outline.Add(point(wall.end, setback));
  const auto rail = outline.Edge();
  outline.Add(point(wall.end, wall.far));
  outline.Add(point(wall.start, wall.far));
  outline.Close();
  BRepBuilderAPI_MakeFace make(wall.plane, outline.Wire());
  if (!make.IsDone())
    fail(op, no_solution, "could not trim wall at the rail");
  auto face = make.Face();
  face.Orientation(wall.face.Orientation());
  double first, last;
  auto   curve = BRep_Tool::Curve(rail, first, last);
  return {rail, face, curve, first, last};
}

TopoDS_Shape bridgePair(const TopoDS_Face&       first,
                        const TopoDS_Face&       second,
                        const BridgeWallPair&    pair,
                        BridgeShape              shape,
                        const BridgeWallOptions& options,
                        double                   tol)
{
  BRepAdaptor_Surface a(first), b(second);
  if (a.GetType() != GeomAbs_Plane || b.GetType() != GeomAbs_Plane)
    fail(op, unsupported_geometry, "wall width requires two planar supports");
  const auto         p = a.Plane(), q = b.Plane();
  IntAna_QuadQuadGeo cross(p, q, Precision::Angular(), tol);
  if (!cross.IsDone() || cross.TypeInter() != IntAna_Line)
    fail(op, unsupported_geometry, "wall planes must intersect in a line");
  const auto seam  = cross.Line(1);
  const auto left  = band(first, p, orientedNormal(second, q), seam, pair.first.flip, tol);
  const auto right = band(second, q, orientedNormal(first, p), seam, pair.second.flip, tol);
  if (std::abs(left.start - right.start) > tol || std::abs(left.end - right.end) > tol)
    fail(op, unsupported_geometry, "wall spans along the intersection must agree");
  const double setback =
    options.width / (gp_Vec(left.direction) - gp_Vec(right.direction)).Magnitude();
  const auto leftRail  = trimWall(left, seam, setback, tol),
             rightRail = trimWall(right, seam, setback, tol);
  auto       trim      = options.trim;
  if (trim == BridgeTrim::Short || trim == BridgeTrim::Long)
  {
    if (std::abs(left.far - right.far) <= tol)
      fail(op, invalid_input, "equal wall depths require an explicit trim side");
    trim = ((left.far < right.far) == (trim == BridgeTrim::Short)) ? BridgeTrim::First
                                                                   : BridgeTrim::Second;
  }
  const bool   trimA  = trim == BridgeTrim::Both || trim == BridgeTrim::First;
  const bool   trimB  = trim == BridgeTrim::Both || trim == BridgeTrim::Second;
  const int    order  = shape == BridgeShape::Smooth ? 2 : 0;
  TopoDS_Shape joined = surfacing::bridgeFace(op,
                                              leftRail,
                                              rightRail,
                                              order,
                                              order,
                                              options.tension,
                                              options.tension,
                                              tol);
  if (trimA || trimB)
  {
    // The bridge has the first wall's side and goes in first: the sheet keeps that side, and a
    // second wall facing the other way is turned over.
    BRepBuilderAPI_Sewing sew(tol);
    sew.Add(joined);
    if (trimA)
      sew.Add(leftRail.face);
    if (trimB)
      sew.Add(rightRail.face);
    sew.Perform();
    joined = sew.SewedShape();
    if (joined.IsNull() || joined.ShapeType() != TopAbs_SHELL
        || !BRepCheck_Analyzer(joined).IsValid())
      fail(op, no_solution, "trimmed walls did not join the bridge into a valid sheet");
  }
  if (trimA && trimB)
    return joined;
  BRep_Builder    builder;
  TopoDS_Compound result;
  builder.MakeCompound(result);
  builder.Add(result, joined);
  if (!trimA)
    builder.Add(result, first);
  if (!trimB)
    builder.Add(result, second);
  return result;
}
} // namespace

EvolutionData bridgeWalls(OcctKernel&                        kernel,
                          const std::vector<BridgeWallPair>& pairs,
                          BridgeShape                        shape,
                          const BridgeWallOptions&           options,
                          double                             tolerance)
{
  if (pairs.empty() || !std::isfinite(tolerance) || tolerance <= 0 || !std::isfinite(options.width)
      || options.width <= tolerance || !std::isfinite(options.tension) || options.tension <= 0
      || options.tension > 10 || options.trim < BridgeTrim::Both
      || options.trim > BridgeTrim::Second || shape < BridgeShape::Smooth
      || shape > BridgeShape::Chamfer)
    fail(
      op,
      invalid_input,
      "wall pairs, positive width and tolerance, shape, trim and tension in (0,10] are required");
  FaceSet         used;
  BRep_Builder    builder;
  TopoDS_Compound result;
  builder.MakeCompound(result);
  for (const auto& pair : pairs)
  {
    const auto first  = surfacing::faceOf(kernel, op, pair.first.face),
               second = surfacing::faceOf(kernel, op, pair.second.face);
    // Two bridges would each keep their own trimmed copy of a wall they share.
    if (!used.Add(first) || !used.Add(second))
      fail(op, invalid_input, "a wall face is selected more than once");
    const auto made = bridgePair(first, second, pair, shape, options, tolerance);
    if (pairs.size() == 1)
      return stored(kernel, made);
    builder.Add(result, made);
  }
  return stored(kernel, result);
}
} // namespace BRepExt
