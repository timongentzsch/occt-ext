// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepSkinExt_SweepTranslation.hxx>

#include <BRepAlgoExt_Geometry.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBooleanExt_Accept.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepLib.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeHalfSpace.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <GeomAlgoExt_Cancel.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierSurface.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>
#include <limits>

namespace BRepExt
{
namespace
{
constexpr char operation[] = "sweepTranslation";

template <class Boolean>
TopoDS_Shape trim(const TopoDS_Shape& shape, const TopoDS_Shape& tool)
{
  Boolean clip;
  clip.SetArguments({shape});
  clip.SetTools({tool});
  clip.SetNonDestructive(true);
  clip.Build();
  if (!clip.IsDone() || clip.HasErrors())
    fail(operation, no_solution, "The forward portion of a face could not be isolated");
  return clip.Shape();
}

TopoDS_Shape half(const TopoDS_Shape& shape, const gp_Pnt& origin, const gp_Dir& side)
{
  if (!TopExp_Explorer(shape, TopAbs_FACE).More())
    return shape;
  const auto plane = BRepBuilderAPI_MakeFace(gp_Pln(origin, side)).Face();
  return trim<BRepAlgoAPI_Common>(
    shape,
    BRepPrimAPI_MakeHalfSpace(plane, origin.Translated(gp_Vec(side))).Solid());
}

//! Implicit gradients point outward on a forward face with a direct surface frame.
bool reverseGradient(const gp_Ax3& frame, const TopoDS_Face& face)
{
  return frame.Direct() == (face.Orientation() == TopAbs_REVERSED);
}

TopoDS_Shape torusFront(const TopoDS_Face& face, const gp_Torus& torus, const gp_Dir& motion)
{
  const double r = torus.MinorRadius(), major = torus.MajorRadius();
  if (major <= r)
    fail(operation, unsupported_geometry, "The torus must have a regular ring section");
  const auto& axis = torus.Axis().Direction();
  const auto  side = reverseGradient(torus.Position(), face) ? motion.Reversed() : motion;
  if (motion.IsParallel(axis, Precision::Angular()))
    return half(face, torus.Location(), side);
  if (!motion.IsNormal(axis, Precision::Angular()))
    fail(operation, unsupported_geometry, "An oblique toroidal silhouette is not supported");

  // For transverse motion, n.d has the sign of (rho - R) times radial dot d.
  // The cylinder rho=R separates the two patches and spans the entire minor circle in height.
  const gp_Pnt    origin = torus.Location();
  const gp_Ax2    base(origin.Translated(gp_Vec(axis) * (-2. * r)), axis);
  const auto      cylinder = BRepPrimAPI_MakeCylinder(base, major, 4. * r).Solid();
  TopoDS_Compound front;
  BRep_Builder    builder;
  builder.MakeCompound(front);
  builder.Add(front, half(trim<BRepAlgoAPI_Cut>(face, cylinder), origin, side));
  builder.Add(front, half(trim<BRepAlgoAPI_Common>(face, cylinder), origin, side.Reversed()));
  return front;
}

//! A regular planar spline has a constant oriented normal. Its positive rational weights
//! keep the entire surface in the convex hull of its poles. Check that hull against the
//! tangent plane to roundoff before using a single normal for the whole trim.
template <typename Surface>
bool planarSpline(const TopoDS_Face&         face,
                  const Surface&             net,
                  const BRepAdaptor_Surface& surface,
                  gp_Dir&                    normal)
{
  gp_Pnt point;
  if (!outwardNormal(face,
                     (surface.FirstUParameter() + surface.LastUParameter()) * .5,
                     (surface.FirstVParameter() + surface.LastVParameter()) * .5,
                     point,
                     normal))
    return false;
  const auto magnitude = [](const gp_Pnt& p) {
    return std::abs(p.X()) + std::abs(p.Y()) + std::abs(p.Z());
  };
  const double base = magnitude(point);
  for (int row = 1; row <= net->NbUPoles(); ++row)
    for (int column = 1; column <= net->NbVPoles(); ++column)
    {
      const gp_Pnt pole  = net->Pole(row, column);
      const double scale = base + magnitude(pole);
      if (std::abs(gp_Vec(point, pole).Dot(gp_Vec(normal)))
          > 32. * std::numeric_limits<double>::epsilon() * scale)
        return false;
    }
  return true;
}

//! Intersect the trim with the forward part of its carrier, where outward normal dot motion > 0.
//! On a quadric F=0, grad(F) dot motion is affine, so its zero set is a plane.
TopoDS_Shape forwardPart(const TopoDS_Face& face, const gp_Dir& motion)
{
  const BRepAdaptor_Surface surface(face);
  gp_Ax3                    frame;
  gp_Pnt                    origin;
  gp_Vec                    normal(motion);
  const auto                planarPart = [&](const gp_Dir& outward) {
    return outward.Dot(motion) > Precision::Angular() ? TopoDS_Shape(face) : TopoDS_Shape();
  };
  switch (surface.GetType())
  {
    case GeomAbs_Plane:
      return planarPart(orientedPlaneNormal(surface.Plane(), face.Orientation()));
    case GeomAbs_Torus:
      return torusFront(face, surface.Torus(), motion);
    case GeomAbs_BezierSurface:
    case GeomAbs_BSplineSurface: {
      gp_Dir     outward;
      const bool flat = surface.GetType() == GeomAbs_BezierSurface
                          ? planarSpline(face, surface.Bezier(), surface, outward)
                          : planarSpline(face, surface.BSpline(), surface, outward);
      if (flat)
        return planarPart(outward);
      fail(operation, unsupported_geometry, "The spline has a curved translational silhouette");
    }
    case GeomAbs_Sphere:
      frame  = surface.Sphere().Position();
      origin = frame.Location();
      break;
    case GeomAbs_Cylinder:
      frame  = surface.Cylinder().Position();
      origin = frame.Location();
      normal -= gp_Vec(frame.Direction()) * motion.Dot(frame.Direction());
      break;
    case GeomAbs_Cone: {
      const gp_Cone cone = surface.Cone();
      frame              = cone.Position();
      const double c     = std::cos(cone.SemiAngle());
      const double s     = std::sin(cone.SemiAngle());
      const gp_Vec axis(frame.Direction());
      const double axial = motion.Dot(frame.Direction());
      const double first = cone.RefRadius() + s * surface.FirstVParameter();
      const double last  = cone.RefRadius() + s * surface.LastVParameter();
      // On one nappe n.d ranges between -s*d_axial +/- c*|d_transverse|, up to orientation.
      // When the sign is constant the dividing plane can touch only the apex or a generator.
      if (first * last >= 0. && std::abs(s * axial) >= c * normal.Crossed(axis).Magnitude())
      {
        bool forward = -s * axial * (first + last) > 0.;
        if (reverseGradient(frame, face))
          forward = !forward;
        return forward ? TopoDS_Shape(face) : TopoDS_Shape();
      }
      normal = (normal - axis * axial) * (c * c) - axis * (s * s * axial);
      // Anchor the plane near the reference circle. The apex of a shallow cone can be far away.
      const double magnitude = normal.Magnitude();
      if (magnitude <= gp::Resolution())
        fail(operation, no_solution, "The conical silhouette normal is indeterminate");
      normal /= magnitude;
      origin = frame.Location().Translated(normal * (s * c * cone.RefRadius() * axial / magnitude));
      break;
    }
    default:
      fail(operation, unsupported_geometry, "The face has no supported translational silhouette");
  }
  if (normal.Magnitude() <= Precision::Angular())
    return {};
  if (reverseGradient(frame, face))
    normal.Reverse();
  return half(face, origin, gp_Dir(normal));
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
