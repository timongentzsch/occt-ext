// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

// Planar profiles swept between two signed distances, with drafted walls or as a wall.
#include <BRepSkinExt_DraftFaces.hxx>
#include <BRepToolsExt_History.hxx>
#include <BRepFilletExt_Untouched.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <GeomAlgoExt_ModelTolerance.hxx>
#include <BRepToolsExt_GeomUtil.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <BRepCheck_Analyzer.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>

namespace BRepExt
{
namespace
{
constexpr const char* op = "extrude";

//! What lies between the region and its offset by `thickness` in the profile plane.
TopoDS_Shape wallSection(OcctKernel& kernel, uint32_t id, double thickness)
{
  const auto& face = get(kernel, id);
  const auto  handle =
    offsetRegion(kernel, id, thickness, OffsetGap::Natural, Precision::Confusion()).resultId;
  const TopoDS_Shape offset = get(kernel, handle);
  release(kernel, handle);
  Untouched<BRepAlgoAPI_Cut> band(thickness > 0. ? offset : face, thickness > 0. ? face : offset);
  if (!band.IsDone() || !TopExp_Explorer(band.Shape(), TopAbs_FACE).More())
    fail(op, no_solution, "the profile and its offset do not bound a wall", {face});
  return band.Shape();
}

//! The prism with every side face drafted about the plane through `neutral` across `normal`.
TopoDS_Shape drafted(BRepPrimAPI_MakePrism& prism,
                     double                 angle,
                     const gp_Dir&          normal,
                     const gp_Pnt&          neutral)
{
  const auto                first = prism.FirstShape(), last = prism.LastShape();
  std::vector<TopoDS_Shape> walls;
  for (TopExp_Explorer it(prism.Shape(), TopAbs_FACE); it.More(); it.Next())
    if (!it.Current().IsSame(first) && !it.Current().IsSame(last))
      walls.push_back(it.Current());
  FaceHistory history(op, {}, 1);
  return draftShapeFaces(prism.Shape(), walls, angle, normal, gp_Pln(neutral, normal), history);
}

//! The planar support of a profile, its normal on the face's outer side.
gp_Ax1 profileAxis(const TopoDS_Shape& profile)
{
  if (profile.IsNull() || profile.ShapeType() != TopAbs_FACE)
    fail(op, unsupported_geometry, "extrusion requires planar faces");
  const auto& face = TopoDS::Face(profile);
  if (BRep_Tool::Surface(face).IsNull())
    fail(op, invalid_input, "the profile has no supporting surface", {profile});
  const BRepAdaptor_Surface support(face);
  if (support.GetType() != GeomAbs_Plane)
    fail(op, unsupported_geometry, "the profile must be planar", {profile});
  if (Precision::IsInfinite(support.FirstUParameter())
      || Precision::IsInfinite(support.LastUParameter())
      || Precision::IsInfinite(support.FirstVParameter())
      || Precision::IsInfinite(support.LastVParameter())
      || !TopExp_Explorer(profile, TopAbs_WIRE).More() || !BRepCheck_Analyzer(profile).IsValid())
    fail(op, invalid_input, "the profile must be valid and bounded", {profile});
  const gp_Pln plane = support.Plane();
  return gp_Ax1(plane.Location(), orientedPlaneNormal(plane, profile.Orientation()));
}

//! `common` is the unit direction of every profile; without it each goes along its own normal.
EvolutionData extruded(OcctKernel&                  kernel,
                       const std::vector<uint32_t>& profiles,
                       const gp_Vec*                common,
                       double                       distance,
                       const ExtrudeControls&       controls,
                       const Vec3*                  neutralPoint)
{
  const double span  = distance - controls.secondDistance;
  const double angle = controls.draftAngle, thickness = controls.wallThickness;
  if (profiles.empty() || !std::isfinite(span) || std::abs(span) <= Precision::Confusion())
    fail(op, invalid_input, "extrusion needs profiles and two finite, distinct distances");
  if (!std::isfinite(angle) || (angle != 0. && std::abs(angle) <= Precision::Angular())
      || std::abs(angle) >= M_PI / 2 || (neutralPoint && !finite(*neutralPoint)))
    fail(op, invalid_input, "draft needs a finite neutral point and an angle below 90 degrees");
  if (!std::isfinite(thickness)
      || (thickness != 0. && std::abs(thickness) <= Precision::Confusion()))
    fail(op, invalid_input, "a wall thickness other than zero must exceed the linear resolution");
  if (thickness != 0. && angle != 0.)
    fail(op, unsupported_geometry, "wall thickness together with draft is not defined");
  BRep_Builder    builder;
  TopoDS_Compound parts;
  if (profiles.size() > 1)
    builder.MakeCompound(parts);
  for (const uint32_t id : profiles)
  {
    const TopoDS_Shape& profile = get(kernel, id);
    const gp_Ax1        axis    = profileAxis(profile);
    const gp_Vec        normal(axis.Direction());
    const gp_Vec        unit = common ? *common : normal;
    if (std::abs(unit.Dot(normal) * span) <= Precision::Confusion())
      fail(op, unsupported_geometry, "the direction lies in the profile plane", {profile});
    if (angle != 0. && std::abs(unit.Dot(normal)) < 1. - tolerance::angle)
      fail(op, unsupported_geometry, "draft requires a direction square to the profile", {profile});
    TopoDS_Shape solid;
    try
    {
      gp_Trsf start;
      start.SetTranslation(unit * controls.secondDistance);
      const auto section = thickness == 0. ? profile : wallSection(kernel, id, thickness);
      BRepPrimAPI_MakePrism prism(section.Moved(TopLoc_Location(start)), unit * span, true);
      if (!prism.IsDone() || (angle == 0. && !BRepCheck_Analyzer(prism.Shape()).IsValid()))
        fail(op, no_solution, "the profile could not be extruded to a valid solid", {profile});
      const gp_Pnt neutral =
        neutralPoint ? gp_Pnt(neutralPoint->x, neutralPoint->y, neutralPoint->z) : axis.Location();
      solid = angle == 0. ? solidIfSingle(prism.Shape())
                          : drafted(prism, angle, axis.Direction(), neutral);
    }
    catch (const Standard_Failure& error)
    {
      fail(op, no_solution, error.what(), {profile});
    }
    if (profiles.size() == 1)
      return stored(kernel, solid);
    builder.Add(parts, solid);
  }
  return stored(kernel, parts);
}
} // namespace

EvolutionData extrudeProfiles(OcctKernel&                  kernel,
                              const std::vector<uint32_t>& profiles,
                              Vec3                         direction,
                              double                       distance,
                              const ExtrudeControls&       controls,
                              const Vec3*                  neutralPoint)
{
  const double length = std::hypot(direction.x, direction.y, direction.z);
  if (!std::isfinite(length) || length <= gp::Resolution())
    fail(op, invalid_input, "extrusion needs a finite nonzero direction");
  const gp_Vec unit(direction.x / length, direction.y / length, direction.z / length);
  return extruded(kernel, profiles, &unit, distance, controls, neutralPoint);
}

EvolutionData extrudeAlongNormals(OcctKernel&                  kernel,
                                  const std::vector<uint32_t>& profiles,
                                  double                       distance,
                                  const ExtrudeControls&       controls,
                                  const Vec3*                  neutralPoint)
{
  return extruded(kernel, profiles, nullptr, distance, controls, neutralPoint);
}
} // namespace BRepExt
