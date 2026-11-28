// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_GeomUtil.hxx>

#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <Bnd_Box2d.hxx>
#include <ElSLib.hxx>
#include <GeomPlate_MakeApprox.hxx>
#include <GeomPlate_PlateG1Criterion.hxx>
#include <GeomPlate_Surface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Plane.hxx>
#include <Plate_PinpointConstraint.hxx>
#include <Plate_Plate.hxx>
#include <Precision.hxx>

#include <algorithm>

namespace BRepExt
{
namespace
{
constexpr const char* op = "constrainedSurface";

gp_Pln referencePlane(const std::vector<gp_Pnt>& points, Vec3 direction)
{
  size_t first = 0, last = 0;
  double diameter2 = 0.;
  for (size_t i = 0; i < points.size(); ++i)
    for (size_t j = i + 1; j < points.size(); ++j)
    {
      const double d2 = points[i].SquareDistance(points[j]);
      if (d2 > diameter2)
      {
        diameter2 = d2;
        first     = i;
        last      = j;
      }
    }
  if (diameter2 <= Precision::SquareConfusion())
    fail(op, invalid_input, "the picks have no resolvable diameter");
  const gp_Dir chord(gp_Vec(points[first], points[last]));
  gp_Vec       normal;
  for (const gp_Pnt& point : points)
  {
    const gp_Vec cross = gp_Vec(chord).Crossed(gp_Vec(points[first], point));
    if (cross.SquareMagnitude() > normal.SquareMagnitude())
      normal = cross;
  }
  if (normal.SquareMagnitude() <= Precision::SquareConfusion())
    fail(op, invalid_input, "the picks are collinear within kernel resolution");
  const gp_Dir z(normal);
  gp_Dir       x = chord;
  if (direction.x != 0. || direction.y != 0. || direction.z != 0.)
  {
    x = gp_Dir(direction.x, direction.y, direction.z);
    if (x.IsParallel(z, Precision::Angular()))
      fail(op, invalid_input, "the rectangle direction must project into the point plane");
  }
  return gp_Pln(gp_Ax3(points[first], z, x));
}
} // namespace

EvolutionData constrainedSurface(OcctKernel&              kernel,
                                 const std::vector<Vec3>& picks,
                                 double                   tolerance,
                                 double                   angleDegrees,
                                 ConstrainedOptimize      optimize,
                                 double                   margin,
                                 Vec3                     direction)
try
{
  if (!std::isfinite(tolerance) || tolerance <= 0. || !std::isfinite(angleDegrees)
      || angleDegrees <= 0. || angleDegrees > 180. || !std::isfinite(margin) || margin < 0.
      || !finite(direction)
      || (optimize != ConstrainedOptimize::Performance
          && optimize != ConstrainedOptimize::Smoothness))
    fail(op, invalid_input, "invalid tolerance, angle, margin, direction or optimization mode");

  std::vector<gp_Pnt> points;
  for (const Vec3& pick : picks)
  {
    if (!finite(pick))
      fail(op, invalid_input, "the point coordinates must be finite");
    const gp_Pnt point(pick.x, pick.y, pick.z);
    if (std::none_of(points.begin(), points.end(), [&](const gp_Pnt& other) {
          return other.SquareDistance(point) == 0.;
        }))
      points.push_back(point);
  }
  if (points.size() < 3)
    fail(op, invalid_input, "at least three distinct picks are required");

  gp_Pln                plane = referencePlane(points, direction);
  Bnd_Box2d             box;
  bool                  planar = true;
  std::vector<gp_Pnt2d> uv;
  for (const gp_Pnt& point : points)
  {
    double u, v;
    ElSLib::Parameters(plane, point, u, v);
    uv.emplace_back(u, v);
    box.Add(uv.back());
    planar = planar && plane.Distance(point) <= tolerance;
  }
  double u0, u1, v0, v1;
  box.Get(u0, v0, u1, v1);
  // MakeApprox enlarges its parameter intervals about zero in both directions.
  const gp_XY centre((u0 + u1) * 0.5, (v0 + v1) * 0.5);
  plane.SetLocation(ElSLib::Value(centre.X(), centre.Y(), plane));
  for (gp_Pnt2d& p : uv)
    p.ChangeCoord() -= centre;
  const double              hu = (u1 - u0) * 0.5, hv = (v1 - v0) * 0.5;
  occ::handle<Geom_Surface> surface = new Geom_Plane(plane);
  if (!planar)
  {
    Plate_Plate plate;
    for (size_t i = 0; i < points.size(); ++i)
    {
      const gp_Pnt base = surface->Value(uv[i].X(), uv[i].Y());
      plate.Load(Plate_PinpointConstraint(uv[i].XY(), gp_Vec(base, points[i]).XYZ()));
    }
    plate.SolveTI(3);
    if (!plate.IsDone())
      fail(op, no_solution, "the projected point constraints do not define a plate");
    occ::handle<GeomPlate_Surface> fitted = new GeomPlate_Surface(surface, plate);
    const auto   continuity = optimize == ConstrainedOptimize::Smoothness ? GeomAbs_C2 : GeomAbs_C1;
    const double enlarge    = 1. + margin / std::min(hu, hv);
    NCollection_Sequence<gp_XY>  parameters;
    NCollection_Sequence<gp_XYZ> normals;
    for (const gp_Pnt2d& p : uv)
    {
      parameters.Append(p.XY());
      const auto jet = fitted->EvalD1(p.X(), p.Y());
      normals.Append(jet.D1U.Crossed(jet.D1V).XYZ());
    }
    const double               radians = angleDegrees * M_PI / 180.;
    GeomPlate_PlateG1Criterion criterion(parameters, normals, radians);
    GeomPlate_MakeApprox       approx(fitted, criterion, tolerance, 9, 8, continuity, enlarge);
    if (approx.Surface().IsNull() || !(approx.ApproxError() <= tolerance))
      fail(op, no_solution, "the plate could not be approximated within tolerance");
    surface = approx.Surface();
    for (size_t i = 0; i < points.size(); ++i)
    {
      const auto   out = surface->EvalD1(uv[i].X(), uv[i].Y());
      const gp_Vec reference(normals.Value(static_cast<int>(i + 1)));
      if (!(out.Point.Distance(points[i]) <= tolerance)
          || !(out.D1U.Crossed(out.D1V).Angle(reference) <= radians))
        fail(op,
             no_solution,
             "the delivered surface misses a positional or angular tolerance at a pick");
    }
  }
  BRepBuilderAPI_MakeFace face(surface,
                               -hu - margin,
                               hu + margin,
                               -hv - margin,
                               hv + margin,
                               Precision::Confusion());
  if (!face.IsDone() || !BRepCheck_Analyzer(face.Face()).IsValid())
    fail(op, no_solution, "the constrained surface could not be bounded by a valid face");
  return stored(kernel, face.Face());
}
catch (const Standard_Failure& failure)
{
  fail(op, no_solution, failure.what());
}
} // namespace BRepExt
