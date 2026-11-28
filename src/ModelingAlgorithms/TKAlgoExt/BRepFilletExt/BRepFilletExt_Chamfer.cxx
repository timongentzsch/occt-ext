// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Checks.hxx>
#include <GeomAlgoExt_ModelTolerance.hxx>
#include <BRepToolsExt_GeomUtil.hxx>
#include <BRepAlgoExt_Prism.hxx>
#include <BRepAlgoExt_FaceBlend.hxx>
#include <BRepFilletExt_BlendChecks.hxx>
#include <optional>
#include <string>
#include <algorithm>
#include <BRepFilletExt_Untouched.hxx>
#include <BRepToolsExt_History.hxx>
#include <BRepAlgoExt_Contours.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_BooleanOperation.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepTools.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <gp_Cylinder.hxx>
#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepPrimAPI_MakeHalfSpace.hxx>
#include <BRep_Tool.hxx>
#include <Precision.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Solid.hxx>
#include <cmath>
#include <limits>
#include <gp_Pln.hxx>

namespace BRepExt
{
namespace
{
struct PlanarSection
{
  gp_Vec alongFirst, alongSecond;
  bool   reentrant;
};

PlanarSection planarSection(const TopoDS_Face& a,
                            const TopoDS_Face& b,
                            const TopoDS_Edge& edge,
                            const gp_Dir&      tangent)
{
  const auto normal = [](const TopoDS_Face& face) {
    return gp_Vec(orientedPlaneNormal(BRepAdaptor_Surface(face).Plane()));
  };
  // In the forward face's parameter frame, its material lies left of the oriented boundary.
  const auto into = [&](const TopoDS_Face& face, const gp_Vec& n) {
    const gp_Vec direction = n.Crossed(gp_Vec(tangent)).Normalized();
    return BRepTools::OriEdgeInFace(edge, face) == TopAbs_REVERSED ? -direction : direction;
  };
  const auto   nb = normal(b), da = into(a, normal(a)), db = into(b, nb);
  const double turn = da.Dot(b.Orientation() == TopAbs_REVERSED ? -nb : nb);
  if (std::abs(turn) <= Precision::Angular())
    fail("chamfer", invalid_input, "coplanar faces have no bevel");
  return {da, db, turn > 0.};
}

EvolutionData isolatedChamfer(OcctKernel&             kernel,
                              const TopoDS_Shape&     shape,
                              const TopoDS_Edge&      edge,
                              const TopoDS_Face&      a,
                              const TopoDS_Face&      b,
                              double                  distance1,
                              double                  distance2,
                              double                  angle,
                              const std::vector<int>& hashes,
                              int                     bound)
{
  const char* op = "chamfer";
  // A triangle extruded only over the selected straight edge has normal end caps.
  // It never visits the tangent contour, even when that contour closes around a rim.
  BRepAdaptor_Curve   curve(edge);
  BRepAdaptor_Surface sa(a), sb(b);
  if (curve.GetType() != GeomAbs_Line || sa.GetType() != GeomAbs_Plane
      || sb.GetType() != GeomAbs_Plane)
    fail(op,
         unsupported_geometry,
         "isolated chamfer requires a straight edge between planar supports");
  const auto [da, db, reentrant] = planarSection(a, b, edge, curve.Line().Direction());
  if (angle > 0)
  {
    // In the normal section the sine rule gives d2/sin(angle) = d1/sin(pi - theta - angle).
    // For a square wedge this reduces to d2 = d1*tan(angle).
    const double theta = da.Angle(db);
    if (theta + angle >= M_PI - Precision::Angular())
      fail(op, no_solution, "the chamfer line does not meet its second support");
    distance2 = distance1 * std::sin(angle) / std::sin(theta + angle);
  }
  const auto first = curve.Value(curve.FirstParameter()), last = curve.Value(curve.LastParameter());
  BRepBuilderAPI_MakePolygon     triangle(first,
                                          first.Translated(da * distance1),
                                          first.Translated(db * distance2),
                                          true);
  const auto                     section = BRepBuilderAPI_MakeFace(triangle.Wire()).Face();
  BRepPrimAPI_MakePrism          prism(section, gp_Vec(first, last));
  NCollection_List<TopoDS_Shape> args, tools;
  args.Append(shape);
  tools.Append(prism.Shape());
  BRepAlgoAPI_BooleanOperation change;
  change.SetArguments(args);
  change.SetTools(tools);
  change.SetOperation(reentrant ? BOPAlgo_FUSE : BOPAlgo_CUT);
  change.SetNonDestructive(true);
  change.Build();
  if (!change.IsDone() || !BRepExt::invalidity(change.Shape(), shape).empty())
    fail(op, no_solution, "isolated chamfer did not produce a valid body");
  if (reentrant)
  {
    // Both legs of the added wedge must be in contact over their full width.
    // A surviving part of either rectangular face would hang beyond the support.
    for (TopExp_Explorer it(section, TopAbs_EDGE); it.More(); it.Next())
    {
      const auto leg = TopoDS::Edge(it.Current());
      if (TopExp::FirstVertex(leg).IsSame(triangle.FirstVertex())
          || TopExp::LastVertex(leg).IsSame(triangle.FirstVertex()))
        for (const auto& wall : prism.Generated(leg))
          if (!change.IsDeleted(wall))
            fail(op, no_solution, "the isolated chamfer extends past its supporting face");
    }
  }
  auto solids = TopExp_Explorer(change.Shape(), TopAbs_SOLID);
  if (!solids.More())
    fail(op, no_solution, "isolated chamfer consumes the body");
  const auto result = solids.Current();
  solids.Next();
  if (solids.More())
    fail(op, no_solution, "isolated chamfer splits the body");
  FaceHistory history(op, hashes, bound);
  history.collect(change, shape);
  return history.finish(store(kernel, result));
}

// OCCT's spline chamfer can be valid with a cap contact that is not the requested offset.
// Certify both contacts for a planar cap against vertical extrusion/cylinder walls.
bool chamferHasSetbacks(const Adjacency&           beside,
                        BRepFilletAPI_MakeChamfer& maker,
                        double                     first,
                        double                     second,
                        const TopoDS_Shape&        reference)
{
  for (int contour = 1; contour <= maker.NbContours(); ++contour)
  {
    ShapeSet caps, walls, outline, newFaces;
    for (int e = 1; e <= maker.NbEdges(contour); ++e)
    {
      const auto edge = maker.Edge(contour, e);
      for (const auto& made : maker.Generated(edge))
        if (made.ShapeType() == TopAbs_FACE)
          newFaces.Add(made);
      for (TopExp_Explorer vertex(edge, TopAbs_VERTEX); vertex.More(); vertex.Next())
        for (const auto& made : maker.Generated(vertex.Current()))
          if (made.ShapeType() == TopAbs_FACE)
            newFaces.Add(made);
      const auto* pair = beside.Seek(edge);
      if (!pair || pair->Extent() != 2)
        continue;
      auto cap  = TopoDS::Face(pair->First());
      auto wall = TopoDS::Face(pair->Last());
      if (BRepAdaptor_Surface(cap).GetType() != GeomAbs_Plane)
        std::swap(cap, wall);
      BRepAdaptor_Surface flat(cap), side(wall);
      if (flat.GetType() != GeomAbs_Plane)
        continue;
      const auto normal   = flat.Plane().Axis().Direction();
      bool       vertical = side.GetType() == GeomAbs_SurfaceOfExtrusion
                            && normal.IsParallel(side.Direction(), BRepExt::tolerance::angle);
      if (side.GetType() == GeomAbs_Cylinder)
        vertical = normal.IsParallel(side.Cylinder().Axis().Direction(), BRepExt::tolerance::angle);
      if (!vertical)
        continue;
      caps.Add(cap);
      walls.Add(wall);
      outline.Add(edge);
    }
    if (caps.IsEmpty())
      continue;
    ShapeSet contactEdges;
    for (const auto& face : newFaces)
      TopExp::MapShapes(face, TopAbs_EDGE, contactEdges);
    for (int c = 1; c <= caps.Extent(); ++c)
    {
      const auto   cap          = TopoDS::Face(caps(c));
      const auto   plane        = BRepAdaptor_Surface(cap).Plane();
      const bool   capFirst     = reference.IsNull() || reference.IsSame(cap);
      const double capDistance  = capFirst ? first : second,
                   wallDistance = capFirst ? second : first;
      const auto   check        = [&](const TopoDS_Shape& support, bool onCap) {
        for (const auto& successor : maker.Modified(support))
        {
          for (TopExp_Explorer e(successor, TopAbs_EDGE); e.More(); e.Next())
          {
            if (!contactEdges.Contains(e.Current())
                || BRep_Tool::Degenerated(TopoDS::Edge(e.Current())))
              continue;
            BRepAdaptor_Curve curve(TopoDS::Edge(e.Current()));
            for (int sample = 1; sample < 16; ++sample)
            {
              const auto p =
                curve.Value(curve.FirstParameter()
                            + (curve.LastParameter() - curve.FirstParameter()) * sample / 16);
              double setback = plane.Distance(p);
              if (onCap)
              {
                setback          = std::numeric_limits<double>::infinity();
                const auto point = BRepBuilderAPI_MakeVertex(p).Vertex();
                for (int old = 1; old <= outline.Extent(); ++old)
                {
                  BRepExtrema_DistShapeShape nearest(point, outline(old));
                  if (!nearest.IsDone())
                    return false;
                  setback = std::min(setback, nearest.Value());
                }
              }
              const double distance = onCap ? capDistance : wallDistance;
              if (std::abs(setback - distance) > 1e-6 * distance)
                return false;
            }
          }
        }
        return true;
      };
      if (!check(cap, true))
        return false;
      for (int w = 1; w <= walls.Extent(); ++w)
        if (!check(walls(w), false))
          return false;
    }
  }
  return true;
}
} // namespace

EvolutionData chamfer(OcctKernel&                  kernel,
                      uint32_t                     shapeId,
                      const std::vector<uint32_t>& edgeIds,
                      double                       distance1,
                      double                       distance2,
                      uint32_t                     referenceId,
                      const std::vector<int>&      hashes,
                      int                          bound,
                      double                       angle,
                      bool                         propagate)
{
  const char* op = "chamfer";
  const auto& shape = get(kernel, shapeId);
  if (!std::isfinite(distance1) || !std::isfinite(distance2) || distance1 <= 0 || distance2 <= 0
      || !std::isfinite(angle) || angle < 0 || angle >= M_PI / 2)
    fail(op, invalid_input, "chamfer distances must be positive");
  if (!referenceId && (distance1 != distance2 || angle > 0))
    fail(op, invalid_input, "asymmetric chamfer requires a reference face");
  auto edges = subShapes(kernel, op, shape, edgeIds, TopAbs_EDGE);
  Adjacency adjacency;
  TopExp::MapShapesAndUniqueAncestors(shape, TopAbs_EDGE, TopAbs_FACE, adjacency);
  edges.erase(std::remove_if(
                edges.begin(),
                edges.end(),
                [&](const auto& edge) { return tangentBlendEdge(adjacency, TopoDS::Edge(edge)); }),
              edges.end());
  if (edges.empty())
    fail(op,
         unsupported_geometry,
         "the selected edges are tangent: there is nothing to bevel",
         {},
         FailureKind::TangentEdge);
  if (!propagate && edges.size() != 1)
    fail(op, unsupported_geometry, "isolated chamfer requires one selected edge");
  const bool symmetric = distance1 == distance2 && angle == 0 && !referenceId;
  if (propagate && symmetric)
    edges = blendContours<BRepFilletAPI_MakeChamfer>(shape, edges);
  std::vector<std::pair<TopoDS_Face, TopoDS_Face>> supports;
  for (const auto& selected : edges)
  {
    const auto& adjacent = adjacency.FindFromKey(selected);
    if (adjacent.Extent() != 2)
      fail(op, invalid_input, "each chamfer edge must have two adjacent faces");
    auto a = TopoDS::Face(adjacent.First()), b = TopoDS::Face(adjacent.Last());
    if (referenceId)
    {
      const auto& ref = get(kernel, referenceId);
      if (b.IsSame(ref))
        std::swap(a, b);
      else if (!a.IsSame(ref))
        fail(op, invalid_input, "reference face must border every selected edge");
    }
    supports.emplace_back(a, b);
  }
  if (!propagate)
    return isolatedChamfer(kernel,
                           shape,
                           TopoDS::Edge(edges.front()),
                           supports.front().first,
                           supports.front().second,
                           distance1,
                           distance2,
                           angle,
                           hashes,
                           bound);
  BRepFilletAPI_MakeChamfer  maker(shape);
  std::optional<std::string> nativeError;
  for (size_t i = 0; i < edges.size(); ++i)
  {
    try
    {
      if (angle > 0)
        maker.AddDA(distance1, angle, TopoDS::Edge(edges[i]), supports[i].first);
      else
        maker.Add(distance1, distance2, TopoDS::Edge(edges[i]), supports[i].first);
    }
    catch (const Standard_Failure& error)
    {
      nativeError = std::string("OCCT chamfer: ") + error.what();
    }
  }
  // The walker can return a valid solid with the wrong setback where a propagated
  // planar cap contour changes from an extrusion to a spline wall.
  bool mixedWalls = false;
  for (int contour = 1; !mixedWalls && contour <= maker.NbContours(); ++contour)
  {
    bool extrusion = false, spline = false;
    for (int i = 1; i <= maker.NbEdges(contour); ++i)
    {
      const auto& adjacent = adjacency.FindFromKey(maker.Edge(contour, i));
      if (adjacent.Extent() != 2)
        continue;
      BRepAdaptor_Surface a(TopoDS::Face(adjacent.First())), b(TopoDS::Face(adjacent.Last()));
      if (a.GetType() != GeomAbs_Plane && b.GetType() != GeomAbs_Plane)
        continue;
      const auto side = a.GetType() == GeomAbs_Plane ? b.GetType() : a.GetType();
      extrusion |= side == GeomAbs_SurfaceOfExtrusion;
      spline |= side == GeomAbs_BSplineSurface;
    }
    mixedWalls = extrusion && spline;
  }
  bool wrongSetbacks = false;
  if (!mixedWalls && !nativeError)
  {
    try
    {
      maker.Build();
      if (maker.IsDone() && BRepExt::invalidity(maker.Shape(), shape).empty())
      {
        wrongSetbacks =
          angle == 0
          && !chamferHasSetbacks(adjacency, maker, distance1, distance2,
                                 referenceId ? get(kernel, referenceId) : TopoDS_Shape());
        if (!wrongSetbacks)
        {
          FaceHistory history(op, hashes, bound);
          history.collect(maker, shape);
          return history.finish(store(kernel, solidIfSingle(maker.Shape())));
        }
      }
    }
    catch (const Standard_Failure& error)
    {
      nativeError = std::string("OCCT chamfer: ") + error.what();
    }
  }
  std::optional<Failure> faceRefusal;
  if (symmetric)
  {
    // A full cap can still be bevelled beyond the tightest bend of its outline.
    BooleanResult faced;
    try
    {
      ShapeSet runs;
      for (const auto& edge : edges)
        runs.Add(edge);
      for (int contour = 1; contour <= maker.NbContours(); ++contour)
        for (int i = 1; i <= maker.NbEdges(contour); ++i)
          runs.Add(maker.Edge(contour, i));
      faced = faceBlend(op, shape, {runs.begin(), runs.end()}, distance1, true);
    }
    catch (const Failure& refused)
    {
      faceRefusal = refused;
    }
    if (!faceRefusal)
    {
      FaceHistory history(op, hashes, bound);
      history.collect(faced, shape);
      return history.finish(store(kernel, faced.shape));
    }
  }
  if (mixedWalls)
    fail(op,
         unsupported_geometry,
         "chamfer across an extrusion/B-spline support transition is unsupported: "
         "OCCT does not preserve the requested setback");
  if (wrongSetbacks)
    fail(op,
         no_solution,
         "OCCT chamfer contacts do not preserve the requested setbacks; "
           + (faceRefusal
                ? faceRefusal->message
                : std::string("the face bevel does not support these distances or reference")));
  if ((faceRefusal && faceRefusal->kind == FailureKind::CapConsumed)
      || (angle == 0 && distance1 == distance2 && blendConsumesPrismCap(shape, edges, distance1)))
    fail(op, no_solution, "requested distance consumes the planar cap: top face vanishes");
  if (angle > 0)
    fail(op, no_solution, nativeError.value_or("distance-angle chamfer builder failed"),
         edges, FailureKind::NativeBuilder);
  // An infinite bevel plane can remove a vanishing face on a convex polyhedron.
  // On a concave body it could also cut a remote part of the solid.
  for (TopExp_Explorer f(shape, TopAbs_FACE); f.More(); f.Next())
  {
    const auto          face = TopoDS::Face(f.Current());
    BRepAdaptor_Surface s(face);
    if (s.GetType() != GeomAbs_Plane)
      fail(op, no_solution, "builder failed; plane-cut fallback requires a convex polyhedron");
    const auto   plane = s.Plane();
    const gp_Vec n(orientedPlaneNormal(plane, face.Orientation()));
    for (TopExp_Explorer v(shape, TopAbs_VERTEX); v.More(); v.Next())
      if (gp_Vec(plane.Location(), BRep_Tool::Pnt(TopoDS::Vertex(v.Current()))).Dot(n)
          > BRepExt::tolerance::length)
        fail(op,
             no_solution,
             "builder failed; plane-cut fallback cannot change concave "
             "topology");
  }
  NCollection_List<TopoDS_Shape> tools, args;
  args.Append(shape);
  for (size_t i = 0; i < edges.size(); ++i)
  {
    BRepAdaptor_Curve c(TopoDS::Edge(edges[i]));
    if (c.GetType() != GeomAbs_Line)
      fail(op, no_solution, "plane-cut fallback requires straight edges");
    const auto p      = c.Value((c.FirstParameter() + c.LastParameter()) / 2);
    const auto [a, b] = supports[i];
    const auto section = planarSection(a, b, TopoDS::Edge(edges[i]), c.Line().Direction());
    const auto p1      = p.Translated(section.alongFirst * distance1),
               p2      = p.Translated(section.alongSecond * distance2);
    gp_Vec     n = gp_Vec(p1, p2).Crossed(gp_Vec(c.Line().Direction()));
    tools.Append(
      BRepPrimAPI_MakeHalfSpace(BRepBuilderAPI_MakeFace(gp_Pln(p1, gp_Dir(n))).Face(), p).Solid());
  }
  BRepAlgoAPI_Cut cut;
  cut.SetArguments(args);
  cut.SetTools(tools);
  cut.SetNonDestructive(true);
  cut.Build();
  if (!cut.IsDone() || !BRepExt::invalidity(cut.Shape(), shape).empty()
      || !TopExp_Explorer(cut.Shape(), TopAbs_SOLID).More())
    fail(op, no_solution, "support-plane chamfer did not leave a valid solid");
  FaceHistory history(op, hashes, bound);
  history.collect(cut, shape);
  return history.finish(store(kernel, solidIfSingle(cut.Shape())));
}

EvolutionData clipPlane(OcctKernel&             kernel,
                        uint32_t                shapeId,
                        Vec3                    origin,
                        Vec3                    normal,
                        bool                    positive,
                        const std::vector<int>& hashes,
                        int                     bound)
{
  const auto&  shape = get(kernel, shapeId);
  const gp_Pnt p(origin.x, origin.y, origin.z);
  gp_Vec       n(normal.x, normal.y, normal.z);
  if (n.Magnitude() < 1e-15)
    fail("clipPlane", invalid_input, "plane normal must be nonzero");
  n.Normalize();
  const auto half = BRepPrimAPI_MakeHalfSpace(BRepBuilderAPI_MakeFace(gp_Pln(p, gp_Dir(n))).Face(),
                                              p.Translated(n * (positive ? 1 : -1)))
                      .Solid();
  Untouched<BRepAlgoAPI_Common> clip(shape, half);
  if (!clip.IsDone() || !BRepExt::invalidity(clip.Shape(), shape).empty())
    fail("clipPlane", no_solution, "plane clipping failed");
  FaceHistory history("clipPlane", hashes, bound);
  history.collect(clip, shape);
  return history.finish(store(kernel, clip.Shape()));
}
} // namespace BRepExt
