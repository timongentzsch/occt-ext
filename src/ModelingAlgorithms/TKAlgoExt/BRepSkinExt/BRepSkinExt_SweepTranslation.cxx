// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepSkinExt_SweepTranslation.hxx>

#include <BRepAlgoExt_Geometry.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBooleanExt_Accept.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepLib.hxx>
#include <BRepPrimAPI_MakeHalfSpace.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <GeomAlgoExt_Cancel.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <TopoDS.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Sphere.hxx>

namespace BRepExt
{
namespace
{
constexpr char operation[] = "sweepTranslation";

//! Intersect the trim with the forward part of its carrier, where outward normal dot motion > 0.
//! On a quadric F=0, grad(F) dot motion is affine, so its zero set is a plane.
TopoDS_Shape forwardPart(const TopoDS_Face& face, const gp_Dir& motion)
{
  const BRepAdaptor_Surface surface(face);
  gp_Ax3                    frame;
  gp_Pnt                    origin;
  gp_Vec                    normal(motion);
  switch (surface.GetType())
  {
    case GeomAbs_Plane:
      return orientedPlaneNormal(surface.Plane(), face.Orientation()).Dot(motion)
                 > Precision::Angular()
               ? TopoDS_Shape(face)
               : TopoDS_Shape();
    case GeomAbs_Sphere:
      frame  = surface.Sphere().Position();
      origin = frame.Location();
      break;
    case GeomAbs_Cylinder:
      frame  = surface.Cylinder().Position();
      origin = frame.Location();
      normal -= gp_Vec(frame.Direction()) * motion.Dot(frame.Direction());
      break;
    case GeomAbs_Cone:
    {
      const gp_Cone cone = surface.Cone();
      frame          = cone.Position();
      origin         = cone.Apex();
      const double c = std::cos(cone.SemiAngle());
      normal = normal * (c * c) - gp_Vec(frame.Direction()) * motion.Dot(frame.Direction());
      break;
    }
    default:
      fail(operation, unsupported_geometry, "The face has no supported translational silhouette");
  }
  if (normal.Magnitude() <= Precision::Angular())
    return {};
  if (frame.Direct() == (face.Orientation() == TopAbs_REVERSED))
    normal.Reverse();
  const gp_Dir side(normal);
  const auto   plane = BRepBuilderAPI_MakeFace(gp_Pln(origin, side)).Face();
  const auto   half  = BRepPrimAPI_MakeHalfSpace(plane, origin.Translated(gp_Vec(side))).Solid();
  BRepAlgoAPI_Common clip;
  clip.SetArguments({face});
  clip.SetTools({half});
  clip.SetNonDestructive(true);
  clip.Build();
  if (!clip.IsDone() || clip.HasErrors())
    fail(operation, no_solution, "The forward portion of a face could not be isolated");
  return clip.Shape();
}
} // namespace

TopoDS_Solid sweepTranslation(const TopoDS_Solid& solid, const gp_Vec& displacement)
{
  checkCancelled(operation);
  const double length = displacement.Magnitude();
  if (solid.IsNull() || !std::isfinite(length) || !accepts(solid, true))
    fail(operation, invalid_input, "A closed solid and a finite displacement are required");
  if (length == 0.)
    return solid;
  if (length <= Precision::Confusion())
    fail(operation, invalid_input, "The displacement is below the prism construction tolerance");

  // MakePrism builds missing 3D curves on its argument. Give it private topology once.
  auto body = TopoDS::Solid(BRepBuilderAPI_Copy(solid, false, false).Shape());
  if (!BRepLib::OrientClosedSolid(body))
    fail(operation, invalid_input, "The solid has no classifiable interior");
  const gp_Dir                   motion(displacement);
  NCollection_List<TopoDS_Shape> prisms;
  for (TopExp_Explorer faces(body, TopAbs_FACE); faces.More(); faces.Next())
  {
    checkCancelled(operation);
    const auto& face = TopoDS::Face(faces.Current());
    if (face.Orientation() != TopAbs_FORWARD && face.Orientation() != TopAbs_REVERSED)
      continue;
    const auto front = forwardPart(face, motion);
    for (TopExp_Explorer parts(front, TopAbs_FACE); parts.More(); parts.Next())
    {
      BRepPrimAPI_MakePrism prism(parts.Current(), displacement);
      if (!prism.IsDone() || prism.Shape().ShapeType() != TopAbs_SOLID)
        fail(operation, no_solution, "A forward face could not be swept");
      auto piece = TopoDS::Solid(prism.Shape());
      if (!BRepLib::OrientClosedSolid(piece))
        fail(operation, no_solution, "A swept face has no classifiable interior");
      prisms.Append(piece);
    }
  }
  // Each occupied interval on a line parallel to the motion grows from its forward endpoint.
  // One union of those extrusions also resolves overlaps between nonconvex parts.
  if (prisms.IsEmpty())
    fail(operation, no_solution, "The solid has no forward boundary");
  BRepAlgoAPI_Fuse join;
  join.SetArguments({body});
  join.SetTools(prisms);
  join.SetNonDestructive(true);
  join.Build();
  if (!join.IsDone() || join.HasErrors())
    fail(operation, no_solution, "The swept portions could not be united");
  join.SimplifyResult();
  const auto result = singleSolid(join.Shape());
  if (!accepts(result, true))
    fail(operation, invalid_result, "The swept boundary does not enclose one valid solid");
  checkCancelled(operation);
  return TopoDS::Solid(result);
}
} // namespace BRepExt
