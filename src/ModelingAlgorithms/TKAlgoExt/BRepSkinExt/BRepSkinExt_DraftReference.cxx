// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

// The neutral plane and pull direction of draftFaces taken from a reference face or a curve.
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_GeomUtil.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <Precision.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <gp_Ax3.hxx>

namespace BRepExt
{
namespace
{
constexpr const char* op = "draftFaces";

//! The plane of a reference face, its normal on the face's outer side.
gp_Ax1 referenceAxis(const TopoDS_Shape& shape)
{
  if (shape.IsNull() || shape.ShapeType() != TopAbs_FACE)
    fail(op, invalid_input, "the draft reference must be a face");
  const auto& face = TopoDS::Face(shape);
  if (BRep_Tool::Surface(face).IsNull())
    fail(op, invalid_input, "the reference face has no surface", {face});
  const BRepAdaptor_Surface support(face);
  if (support.GetType() != GeomAbs_Plane)
    fail(op, unsupported_geometry, "the draft reference must be a planar face", {face});
  const gp_Pln plane = support.Plane();
  return gp_Ax1(plane.Location(), orientedPlaneNormal(plane, face.Orientation()));
}

Vec3 vec(const gp_XYZ& v)
{
  return {v.X(), v.Y(), v.Z()};
}
} // namespace

EvolutionData draftFacesFromReference(OcctKernel&                  kernel,
                                      uint32_t                     body,
                                      const std::vector<uint32_t>& faces,
                                      double                       angle,
                                      uint32_t                     neutralFace,
                                      const std::vector<int>&      hashes,
                                      int                          bound,
                                      double                       neutralOffset,
                                      uint32_t                     pullFace)
{
  if (!std::isfinite(neutralOffset))
    fail(op, invalid_input, "the neutral offset must be finite");
  const gp_Ax1 neutral = referenceAxis(get(kernel, neutralFace));
  const gp_Dir normal  = neutral.Direction();
  const gp_Dir pull    = pullFace ? referenceAxis(get(kernel, pullFace)).Direction() : normal;
  return draftFaces(kernel,
                    body,
                    faces,
                    angle,
                    vec(pull.XYZ()),
                    vec(neutral.Location().XYZ() + normal.XYZ() * neutralOffset),
                    vec(normal.XYZ()),
                    hashes,
                    bound);
}

EvolutionData draftFacesAboutCurve(OcctKernel&                  kernel,
                                   uint32_t                     body,
                                   const std::vector<uint32_t>& faces,
                                   double                       angle,
                                   uint32_t                     curve,
                                   Vec3                         pullDirection,
                                   const std::vector<int>&      hashes,
                                   int                          bound)
{
  const auto& anchor = get(kernel, curve);
  if (anchor.IsNull() || (anchor.ShapeType() != TopAbs_EDGE && anchor.ShapeType() != TopAbs_WIRE))
    fail(op, invalid_input, "the draft anchor must be an edge or a wire");
  const double length = std::hypot(pullDirection.x, pullDirection.y, pullDirection.z);
  if (!std::isfinite(length) || length <= gp::Resolution())
    fail(op, invalid_input, "the pull direction must be finite and not zero");
  const gp_Dir pull(pullDirection.x / length, pullDirection.y / length, pullDirection.z / length);
  const TopExp_Explorer vertex(anchor, TopAbs_VERTEX);
  if (!vertex.More())
    fail(op, unsupported_geometry, "the draft anchor must be bounded", {anchor});
  const gp_Pnt origin = BRep_Tool::Pnt(TopoDS::Vertex(vertex.Current()));
  // The anchor's extent along the pull direction, as the height of its box in a frame whose z is
  // that direction.
  gp_Trsf frame;
  frame.SetTransformation(gp_Ax3(origin, pull));
  Bnd_Box box;
  BRepBndLib::AddOptimal(anchor.Moved(TopLoc_Location(frame)), box, false, false);
  const double flat = BRep_Tool::MaxTolerance(anchor, TopAbs_EDGE) + Precision::Confusion();
  if (box.IsVoid() || box.IsOpen() || box.CornerMin().Z() < -flat || box.CornerMax().Z() > flat)
    fail(op,
         unsupported_geometry,
         "the draft anchor must lie in one plane across the pull direction",
         {anchor});
  return draftFaces(kernel,
                    body,
                    faces,
                    angle,
                    vec(pull.XYZ()),
                    vec(origin.XYZ()),
                    vec(pull.XYZ()),
                    hashes,
                    bound);
}
} // namespace BRepExt
