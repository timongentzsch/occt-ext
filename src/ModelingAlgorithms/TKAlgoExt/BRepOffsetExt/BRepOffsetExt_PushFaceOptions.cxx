// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepOffsetExt_Parts.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <BRepAdaptor_Surface.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepOffsetAPI_DraftAngle.hxx>
#include <GeomAlgoExt_Cancel.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>

#include <optional>

namespace BRepExt
{
namespace
{
// The constant distance from `moving` to the support of `reference` along the moving face's
// oriented normal, whatever their trims; none where the supports are not parallel.
std::optional<double> normalSeparation(const TopoDS_Face& moving,
                                       const TopoDS_Face& reference,
                                       double             tolerance)
{
  const BRepAdaptor_Surface a(moving), b(reference);
  if (a.GetType() != b.GetType())
    return {};
  const auto radial = [&](const auto& from, const auto& to) {
    const bool outward = from.Direct() != (moving.Orientation() == TopAbs_REVERSED);
    return outward ? to.Radius() - from.Radius() : from.Radius() - to.Radius();
  };
  switch (a.GetType())
  {
    case GeomAbs_Plane: {
      const gp_Pln from = a.Plane(), to = b.Plane();
      const gp_Dir n = orientedPlaneNormal(from, moving.Orientation());
      if (n.IsParallel(to.Axis().Direction(), Precision::Angular()))
        return gp_Vec(from.Location(), to.Location()).Dot(n);
      break;
    }
    case GeomAbs_Cylinder: {
      const auto from = a.Cylinder(), to = b.Cylinder();
      auto       axis = to.Axis();
      if (axis.Direction().Dot(from.Axis().Direction()) < 0)
        axis.Reverse();
      if (from.Axis().IsCoaxial(axis, Precision::Angular(), tolerance))
        return radial(from, to);
      break;
    }
    case GeomAbs_Sphere: {
      const auto from = a.Sphere(), to = b.Sphere();
      if (from.Location().Distance(to.Location()) <= tolerance)
        return radial(from, to);
      break;
    }
    default:
      break;
  }
  return {};
}
} // namespace

EvolutionData pushFace(OcctKernel&             kernel,
                       uint32_t                body,
                       uint32_t                moving,
                       double                  distance,
                       double                  tolerance,
                       const std::vector<int>& hashes,
                       int                     bound,
                       PushFaceOptions         options)
{
  const char*  op    = "pushFace";
  const double angle = options.adjacentAngle;
  if (!std::isfinite(distance) || !std::isfinite(tolerance) || tolerance <= 0
      || !std::isfinite(angle) || std::abs(angle) >= M_PI / 2
      || (angle != 0 && std::abs(angle) <= Precision::Angular())
      || !std::isfinite(options.neutralOffset) || options.grow < FaceGrow::None
      || options.grow > FaceGrow::Moving)
    fail(op,
         invalid_input,
         "a finite distance and pivot, positive tolerance, valid grow and an angle below 90 "
         "degrees are required");
  if (angle == 0 && distance != 0)
    return offsetFaces(kernel, body, {moving}, distance, tolerance, hashes, bound, options.grow);

  const TopoDS_Shape given = solidIfSingle(get(kernel, body));
  if (given.ShapeType() != TopAbs_SOLID && given.ShapeType() != TopAbs_SHELL
      && given.ShapeType() != TopAbs_FACE)
    fail(op, invalid_input, "the shape must be a solid or sheet");
  const TopoDS_Face face =
    TopoDS::Face(subShapes(kernel, op, given, {moving}, TopAbs_FACE).front());
  FaceHistory history(op, hashes, bound);
  if (angle == 0)
    return history.finish(store(kernel, given));
  const BRepAdaptor_Surface surface(face);
  if (given.ShapeType() != TopAbs_SOLID || surface.GetType() != GeomAbs_Plane)
    fail(op, unsupported_geometry, "adjacent draft requires one planar face of a solid", {face});

  const gp_Dir normal = orientedPlaneNormal(surface.Plane(), face.Orientation());
  const gp_Pln neutral(
    surface.Plane().Location().Translated(gp_Vec(normal) * options.neutralOffset),
    normal);
  TopoDS_Shape work = given;
  Lineage      images(given);
  if (distance != 0)
  {
    const auto offset =
      offsetFaces(kernel, body, {moving}, distance, tolerance, {}, bound, options.grow);
    work = get(kernel, offset.resultId);
    release(kernel, offset.resultId);
    images.throughHistory(offset.history);
    images.within(work);
  }
  const auto& cap = images.of(face);
  if (cap.size() != 1)
    fail(op, no_solution, "the moving face must remain one face to draft its neighbours", {face});

  Adjacency owners;
  TopExp::MapShapesAndAncestors(work, TopAbs_EDGE, TopAbs_FACE, owners);
  ShapeSet neighbours;
  for (TopExp_Explorer edges(cap.front(), TopAbs_EDGE); edges.More(); edges.Next())
    for (const auto& owner : owners.FindFromKey(edges.Current()))
      if (!owner.IsSame(cap.front()))
        neighbours.Add(owner);

  if (neighbours.IsEmpty())
    fail(op, unsupported_geometry, "the moving face has no adjacent walls", {face});
  BRepOffsetAPI_DraftAngle draft(work);
  try
  {
    for (const auto& neighbour : neighbours)
    {
      const TopoDS_Face adjacent = TopoDS::Face(neighbour);
      const auto        type     = BRepAdaptor_Surface(adjacent).GetType();
      if (type != GeomAbs_Plane && type != GeomAbs_Cylinder && type != GeomAbs_Cone)
        fail(op,
             unsupported_geometry,
             "adjacent draft supports planes, cylinders and cones",
             {face});
      draft.Add(adjacent, normal, angle, neutral);
      if (!draft.AddDone())
        fail(op, no_solution, "an adjacent wall could not turn about the neutral plane", {face});
    }
    draft.Build(progress(true)->Start());
  }
  catch (const Standard_Failure&)
  {
    checkCancelled(op);
    fail(op,
         no_solution,
         "the adjacent walls could not be drafted about the neutral plane",
         {face});
  }
  checkCancelled(op);
  if (!draft.IsDone() || draft.Shape().IsNull() || !BRepCheck_Analyzer(draft.Shape()).IsValid())
    fail(op, no_solution, "the angled walls do not close a valid solid", {face});
  images.throughBoth(draft);
  images.within(draft.Shape());
  images.modified(history);
  auto result    = history.finish(store(kernel, draft.Shape()));
  result.history = images.history();
  return result;
}

EvolutionData pushFaceTo(OcctKernel&             kernel,
                         uint32_t                body,
                         uint32_t                moving,
                         uint32_t                reference,
                         double                  tolerance,
                         const std::vector<int>& hashes,
                         int                     bound,
                         PushFaceOptions         options)
{
  const char* op = "pushFaceTo";
  const auto  face =
    TopoDS::Face(subShapes(kernel, op, get(kernel, body), {moving}, TopAbs_FACE).front());
  const auto& target = get(kernel, reference);
  if (target.ShapeType() != TopAbs_FACE || face.IsSame(target) || !std::isfinite(tolerance)
      || tolerance <= 0)
    fail(op,
         invalid_input,
         "a distinct reference face and a finite positive tolerance are required");
  const auto distance = normalSeparation(face, TopoDS::Face(target), tolerance);
  if (!distance)
    fail(op,
         unsupported_geometry,
         "the two supports must be parallel planes, coaxial cylinders or concentric spheres",
         {face, target});
  return pushFace(kernel,
                  body,
                  moving,
                  std::abs(*distance) <= tolerance ? 0. : *distance,
                  tolerance,
                  hashes,
                  bound,
                  options);
}

} // namespace BRepExt
