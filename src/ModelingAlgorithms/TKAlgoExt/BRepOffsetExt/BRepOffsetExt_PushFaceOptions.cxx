// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepOffsetExt_Parts.hxx>
#include <BRepSurfaceExt_Tools.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepOffsetAPI_DraftAngle.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box2d.hxx>
#include <ElSLib.hxx>
#include <GeomAPI_IntCS.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomAlgoExt_Cancel.hxx>
#include <GeomConvert.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <IntTools_Context.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>
#include <gp_Lin.hxx>

#include <optional>

namespace BRepExt
{
namespace
{
// The moving face as `body` holds it and the reference face, checked.
std::pair<TopoDS_Face, TopoDS_Face> facePair(OcctKernel& kernel,
                                             const char* op,
                                             uint32_t    body,
                                             uint32_t    moving,
                                             uint32_t    reference,
                                             double      tolerance)
{
  const auto face =
    TopoDS::Face(subShapes(kernel, op, get(kernel, body), {moving}, TopAbs_FACE).front());
  const auto& target = get(kernel, reference);
  if (target.ShapeType() != TopAbs_FACE || face.IsSame(target) || !std::isfinite(tolerance)
      || tolerance <= 0)
    fail(op,
         invalid_input,
         "a distinct reference face and a finite positive tolerance are required");
  return {face, TopoDS::Face(target)};
}

struct NormalOffset
{
  double distance;
  double tolerance;
};

// Offset along the moving normal and the tolerance left for its construction.
std::optional<NormalOffset> normalSeparation(const TopoDS_Face& moving,
                                             const TopoDS_Face& reference,
                                             double             tolerance)
{
  const BRepAdaptor_Surface a(moving), b(reference);
  if (a.GetType() != b.GetType())
    return {};
  // On an unbounded support even a small tilt gives an unbounded separation.
  const auto parallel = [](const gp_Ax1& from, const gp_Ax1& to) {
    return from.Direction().XYZ().CrossSquareMagnitude(to.Direction().XYZ()) == 0.;
  };
  const auto radial =
    [&](const auto& from, const auto& to, double eccentricity) -> std::optional<NormalOffset> {
    const double dr = to.Radius() - from.Radius();
    if (std::abs(dr) + eccentricity <= tolerance)
      return NormalOffset{0., tolerance};
    if (eccentricity >= tolerance)
      return {};
    const bool outward = from.Direct() != (moving.Orientation() == TopAbs_REVERSED);
    return NormalOffset{outward ? dr : -dr, tolerance - eccentricity};
  };
  switch (a.GetType())
  {
    case GeomAbs_Plane: {
      const gp_Pln from = a.Plane(), to = b.Plane();
      if (parallel(from.Axis(), to.Axis()))
      {
        const gp_Dir n = orientedPlaneNormal(from, moving.Orientation());
        const double d = gp_Vec(from.Location(), to.Location()).Dot(n);
        return NormalOffset{std::abs(d) <= tolerance ? 0. : d, tolerance};
      }
      break;
    }
    case GeomAbs_Cylinder: {
      const auto from = a.Cylinder(), to = b.Cylinder();
      if (parallel(from.Axis(), to.Axis()))
        return radial(from, to, gp_Lin(from.Axis()).Distance(to.Location()));
      break;
    }
    case GeomAbs_Sphere: {
      const auto from = a.Sphere(), to = b.Sphere();
      return radial(from, to, from.Location().Distance(to.Location()));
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
      // OpenCascade's draft sets a wall at the angle to the direction whatever its lean was, so
      // only a wall along the direction is turned by the angle, and stays put at none.
      const TopoDS_Face         adjacent = TopoDS::Face(neighbour);
      const BRepAdaptor_Surface wall(adjacent);
      const double              angular = Precision::Angular();
      if (!(wall.GetType() == GeomAbs_Plane
            && wall.Plane().Axis().Direction().IsNormal(normal, angular))
          && !(wall.GetType() == GeomAbs_Cylinder
               && wall.Cylinder().Axis().Direction().IsParallel(normal, angular)))
        fail(op,
             unsupported_geometry,
             "adjacent draft needs planar or cylindrical walls along the push direction",
             {adjacent});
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
  const char* op            = "pushFaceTo";
  const auto [face, target] = facePair(kernel, op, body, moving, reference, tolerance);
  const auto offset         = normalSeparation(face, target, tolerance);
  if (!offset)
    fail(op,
         unsupported_geometry,
         "the two supports must be parallel planes, coaxial cylinders or concentric spheres",
         {face, target});
  return pushFace(kernel,
                  body,
                  moving,
                  offset->distance,
                  offset->tolerance,
                  hashes,
                  bound,
                  options);
}

EvolutionData matchFace(OcctKernel&             kernel,
                        uint32_t                body,
                        uint32_t                moving,
                        uint32_t                reference,
                        double                  tolerance,
                        const std::vector<int>& hashes,
                        int                     bound,
                        FaceGrow                grow)
{
  const char* op            = "matchFace";
  const auto [face, target] = facePair(kernel, op, body, moving, reference, tolerance);
  if (grow < FaceGrow::None || grow > FaceGrow::Moving)
    fail(op, invalid_input, "grow must be None, Fixed or Moving");
  if (const auto offset = normalSeparation(face, target, tolerance))
    return pushFace(kernel,
                    body,
                    moving,
                    offset->distance,
                    offset->tolerance,
                    hashes,
                    bound,
                    {grow});

  Handle(Geom_BSplineSurface) support;
  const BRepAdaptor_Surface   surface(target);
  if (surface.GetType() == GeomAbs_Plane)
  {
    // A patch of the plane that holds the moving face's box as projected onto it and each place
    // where an edge that leaves the face crosses it, which is where the corners go.
    const gp_Pln plane = surface.Plane();
    Bnd_Box2d    extent;
    const auto   hold = [&](const gp_Pnt& point) {
      double u, v;
      ElSLib::Parameters(plane, point, u, v);
      extent.Add(gp_Pnt2d(u, v));
    };
    Bnd_Box box;
    BRepBndLib::Add(face, box);
    const gp_Pnt low = box.CornerMin(), high = box.CornerMax();
    for (int corner = 0; corner < 8; ++corner)
      hold(gp_Pnt(corner & 1 ? high.X() : low.X(),
                  corner & 2 ? high.Y() : low.Y(),
                  corner & 4 ? high.Z() : low.Z()));
    Adjacency leaving;
    TopExp::MapShapesAndAncestors(get(kernel, body), TopAbs_VERTEX, TopAbs_EDGE, leaving);
    ShapeSet own;
    TopExp::MapShapes(face, TopAbs_EDGE, own);
    for (TopExp_Explorer corner(face, TopAbs_VERTEX); corner.More(); corner.Next())
      for (const auto& edge : leaving.FindFromKey(corner.Current()))
      {
        double     first, last;
        const auto curve = BRep_Tool::Curve(TopoDS::Edge(edge), first, last);
        if (own.Contains(edge) || curve.IsNull())
          continue;
        const GeomAPI_IntCS crossing(curve, new Geom_Plane(plane));
        for (int i = 1; crossing.IsDone() && i <= crossing.NbPoints(); ++i)
          hold(crossing.Point(i));
      }
    double u0, v0, u1, v1;
    extent.Get(u0, v0, u1, v1);
    support = GeomConvert::SurfaceToBSplineSurface(
      new Geom_RectangularTrimmedSurface(new Geom_Plane(plane), u0, u1, v0, v1));
  }
  else if (surface.GetType() == GeomAbs_BSplineSurface
           || surface.GetType() == GeomAbs_BezierSurface)
  {
    if (surface.IsUPeriodic() || surface.IsVPeriodic())
      fail(op,
           unsupported_geometry,
           "periodic spline reference supports are not supported",
           {target});
    support = splineFromData(op, faceSpline(kernel, reference));
  }
  else
    fail(op,
         unsupported_geometry,
         "the reference must be a plane, a spline surface or at a constant distance from the "
         "moving face",
         {face, target});

  // The face keeps its orientation on the new support, which therefore has to face as the old
  // one does: by the sum over points inside the face of how far the two normals agree.
  double agreement = 0;
  for (const gp_Pnt2d& uv : parametersAcross(face, 3, new IntTools_Context))
  {
    gp_Pnt at, on;
    gp_Dir outward;
    if (!outwardNormal(face, uv.X(), uv.Y(), at, outward))
      continue;
    GeomAPI_ProjectPointOnSurf nearest(at, support);
    if (nearest.NbPoints() == 0)
      continue;
    double u, v;
    nearest.LowerDistanceParameters(u, v);
    gp_Vec du, dv;
    support->D1(u, v, on, du, dv);
    const gp_Vec normal = du.Crossed(dv);
    if (normal.Magnitude() > gp::Resolution())
      agreement += gp_Vec(outward).Dot(normal.Normalized());
  }
  if (agreement == 0)
    fail(op,
         no_solution,
         "the reference's side could not be told from the moving face",
         {face, target});
  if ((agreement < 0) != (face.Orientation() == TopAbs_REVERSED))
    support->UReverse();

  const uint32_t carrier =
    store(kernel, BRepBuilderAPI_MakeFace(support, Precision::Confusion()).Face());
  const std::vector<double> spline = faceSpline(kernel, carrier);
  release(kernel, carrier);
  return replaceFaceSupport(kernel, body, moving, spline, tolerance, hashes, bound);
}

} // namespace BRepExt
