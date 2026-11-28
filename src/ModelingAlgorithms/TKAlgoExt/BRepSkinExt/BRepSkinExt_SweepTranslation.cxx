// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepSkinExt_SweepTranslation.hxx>

#include <BRepAlgoExt_Geometry.hxx>
#include <BRepAlgoExt_Prism.hxx>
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
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierSurface.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>
#include <gp_Trsf.hxx>
#include <limits>

namespace BRepExt
{
namespace
{
constexpr char operation[] = "sweepTranslation";

TopoDS_Solid solidPrism(const TopoDS_Shape& face, const gp_Vec& displacement)
{
  BRepPrimAPI_MakePrism prism(face, displacement);
  if (!prism.IsDone() || prism.Shape().ShapeType() != TopAbs_SOLID)
    return {};
  auto solid = TopoDS::Solid(prism.Shape());
  return BRepLib::OrientClosedSolid(solid) ? solid : TopoDS_Solid();
}

//! A bounded solid with translation-invariant walls and exactly two parallel planar caps
//! occupies the interval between those caps on each line through the back cap. Extending
//! those intervals by the displacement preserves every wire, including holes in an oblique cap.
TopoDS_Solid extendPrism(const TopoDS_Solid& solid, const gp_Dir& motion, double length)
{
  constexpr double alignment = 64. * std::numeric_limits<double>::epsilon();
  TopoDS_Face      back, front;
  for (TopExp_Explorer faces(solid, TopAbs_FACE); faces.More(); faces.Next())
  {
    checkCancelled(operation);
    const auto&               face = TopoDS::Face(faces.Current());
    const BRepAdaptor_Surface surface(face);
    if (face.Orientation() != TopAbs_FORWARD && face.Orientation() != TopAbs_REVERSED)
      return {};
    if (isPrismWall(surface, motion, alignment))
      continue;
    if (surface.GetType() != GeomAbs_Plane)
      return {};
    auto& cap =
      orientedPlaneNormal(surface.Plane(), face.Orientation()).Dot(motion) > 0. ? front : back;
    if (!cap.IsNull())
      return {};
    cap = face;
  }
  if (back.IsNull() || front.IsNull())
    return {};
  const auto normal = BRepAdaptor_Surface(front).Plane().Axis().Direction();
  if (!normal.IsParallel(BRepAdaptor_Surface(back).Plane().Axis().Direction(), alignment))
    return {};
  const double          incidence = normal.Dot(motion);
  const TopExp_Explorer start(back, TopAbs_VERTEX), end(front, TopAbs_VERTEX);
  if (std::abs(incidence) <= std::sqrt(std::numeric_limits<double>::epsilon()) || !start.More()
      || !end.More())
    return {};
  const gp_Vec across(BRep_Tool::Pnt(TopoDS::Vertex(start.Current())),
                      BRep_Tool::Pnt(TopoDS::Vertex(end.Current())));
  const double depth = across.Dot(gp_Vec(normal)) / incidence;
  if (!(depth > Precision::Confusion()) || !std::isfinite(depth + length))
    return {};
  const auto result = solidPrism(back, gp_Vec(motion) * (depth + length));
  return accepts(result, true) ? result : TopoDS_Solid();
}

TopoDS_Shape intersect(const TopoDS_Shape& shape, const TopoDS_Shape& tool)
{
  BRepAlgoAPI_Common clip;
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
  return intersect(shape,
                   BRepPrimAPI_MakeHalfSpace(plane, origin.Translated(gp_Vec(side))).Solid());
}

//! Implicit gradients point outward on a forward face with a direct surface frame.
bool reverseGradient(const gp_Ax3& frame, const TopoDS_Face& face)
{
  return frame.Direct() == (face.Orientation() == TopAbs_REVERSED);
}

TopoDS_Shape torusFront(const TopoDS_Face& face, const gp_Torus& torus, const gp_Dir& motion)
{
  if (torus.MajorRadius() <= torus.MinorRadius())
    fail(operation, unsupported_geometry, "The torus must have a regular ring section");
  const auto& frame = torus.Position();
  const auto& axis  = frame.Direction();
  const auto  side  = reverseGradient(frame, face) ? motion.Reversed() : motion;
  const bool  axial = motion.IsParallel(axis, Precision::Angular());
  if (!axial && !motion.IsNormal(axis, Precision::Angular()))
    fail(operation, unsupported_geometry, "An oblique toroidal silhouette is not supported");

  // A complete ring torus has only parameter seams. A trimmed one must retain its own wires.
  bool complete = true;
  for (TopExp_Explorer edges(face, TopAbs_EDGE); complete && edges.More(); edges.Next())
    complete = BRep_Tool::IsClosed(TopoDS::Edge(edges.Current()), face);
  const auto patch = [&](double u0, double u1, double v0, double v1) -> TopoDS_Shape {
    const auto part = BRepBuilderAPI_MakeFace(torus, u0, u1, v0, v1).Face();
    return complete ? TopoDS_Shape(part) : intersect(face, part);
  };

  if (axial)
    return side.Dot(axis) > 0. ? patch(0., 2. * M_PI, 0., M_PI) : patch(0., 2. * M_PI, -M_PI, 0.);

  // The normal flux has the sign of cos(v) * cos(u - bearing). Its four zero
  // lines are exact isocircles, including where the two forward patches meet.
  const double u =
    std::atan2(side.Dot(frame.YDirection()), side.Dot(frame.XDirection())) - M_PI / 2.;
  BRep_Builder    builder;
  TopoDS_Compound front;
  builder.MakeCompound(front);
  builder.Add(front, patch(u, u + M_PI, -M_PI / 2., M_PI / 2.));
  builder.Add(front, patch(u + M_PI, u + 2. * M_PI, M_PI / 2., 1.5 * M_PI));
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
    case GeomAbs_SurfaceOfExtrusion:
      if (isPrismWall(surface, motion, Precision::Angular()))
        return {};
      fail(operation,
           unsupported_geometry,
           "The extrusion has an oblique translational silhouette");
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

//! A solid union may fail where several swept patches meet at a tangent.
TopoDS_Solid unite(const TopoDS_Solid& body, const NCollection_List<TopoDS_Shape>& additions)
{
  BRepAlgoAPI_Fuse join;
  join.SetArguments({body});
  join.SetTools(additions);
  join.SetNonDestructive(true);
  join.Build();
  if (!join.IsDone() || join.HasErrors())
    return {};
  const auto raw = singleSolid(join.Shape());
  if (raw.IsNull())
    return {};
  join.SimplifyResult();
  const auto result = singleSolid(join.Shape());
  if (accepts(result, true))
    return TopoDS::Solid(result);
  return !raw.IsSame(result) && accepts(raw, true) ? TopoDS::Solid(raw) : TopoDS_Solid();
}

TopoDS_Solid sweepFront(const TopoDS_Solid&                   body,
                        const NCollection_List<TopoDS_Shape>& front,
                        const gp_Vec&                         displacement)
{
  NCollection_List<TopoDS_Shape> prisms;
  for (const auto& face : front)
  {
    checkCancelled(operation);
    const auto piece = solidPrism(face, displacement);
    if (piece.IsNull())
      return {};
    prisms.Append(piece);
  }
  return unite(body, prisms);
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
  const gp_Dir motion(displacement);
  try
  {
    const auto prism = extendPrism(body, motion, length);
    if (!prism.IsNull())
    {
      checkCancelled(operation);
      return prism;
    }
  }
  catch (const Standard_Failure&)
  {
    // An imported cap that cannot be extruded in one piece can still use the forward faces.
  }
  NCollection_List<TopoDS_Shape> front;
  for (TopExp_Explorer faces(body, TopAbs_FACE); faces.More(); faces.Next())
  {
    checkCancelled(operation);
    const auto& face = TopoDS::Face(faces.Current());
    if (face.Orientation() != TopAbs_FORWARD && face.Orientation() != TopAbs_REVERSED)
      continue;
    const auto region = forwardPart(face, motion);
    for (TopExp_Explorer parts(region, TopAbs_FACE); parts.More(); parts.Next())
      front.Append(parts.Current());
  }
  // Each occupied interval on a line parallel to the motion grows from its forward endpoint.
  if (front.IsEmpty())
    fail(operation, no_solution, "The solid has no forward boundary");
  auto result = sweepFront(body, front, displacement);
  if (result.IsNull() && length / 2. > Precision::Confusion())
  {
    // S+[0,d] is also the union of S+[0,d/2] and its translate by d/2. This resolves a
    // failed multiple intersection using one two-solid union, with the same exact boundary.
    const gp_Vec step  = displacement * .5;
    const auto   first = sweepFront(body, front, step);
    if (!first.IsNull())
    {
      gp_Trsf pose;
      pose.SetTranslation(step);
      result = unite(first, {first.Moved(TopLoc_Location(pose))});
    }
  }
  if (result.IsNull())
    fail(operation, no_solution, "The swept boundary could not be united into one valid solid");
  checkCancelled(operation);
  return result;
}
} // namespace BRepExt
