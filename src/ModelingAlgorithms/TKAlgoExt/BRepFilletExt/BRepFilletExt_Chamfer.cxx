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
#include <ElCLib.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_BooleanOperation.hxx>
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

// Points inside every face half-space can reach the entire polyhedron along straight segments.
bool insideFacePlanes(const TopoDS_Shape& shape, const ShapeSet& vertices)
{
  for (TopExp_Explorer it(shape, TopAbs_FACE); it.More(); it.Next())
  {
    const auto                face = TopoDS::Face(it.Current());
    const BRepAdaptor_Surface surface(face);
    if (surface.GetType() != GeomAbs_Plane)
      return false;
    const auto   plane = surface.Plane();
    const gp_Vec normal(orientedPlaneNormal(plane, face.Orientation()));
    for (const auto& vertex : vertices)
      if (gp_Vec(plane.Location(), BRep_Tool::Pnt(TopoDS::Vertex(vertex))).Dot(normal)
          > tolerance::length)
        return false;
  }
  return true;
}

// In a convex polyhedron the two support planes contain the whole body in their wedge.
// A triangle swept over its axial extent therefore cuts exactly the bevel half-space.
EvolutionData planarChamfer(OcctKernel&                                             kernel,
                            const TopoDS_Shape&                                     shape,
                            const std::vector<TopoDS_Shape>&                        edges,
                            const std::vector<std::pair<TopoDS_Face, TopoDS_Face>>& supports,
                            double                                                  distance1,
                            double                                                  distance2,
                            double                                                  angle,
                            bool                                                    wholeBody,
                            const std::vector<int>&                                 hashes,
                            int                                                     bound)
{
  const char* op = "chamfer";
  ShapeSet    vertices;
  if (wholeBody)
  {
    TopExp::MapShapes(shape, TopAbs_VERTEX, vertices);
    if (!insideFacePlanes(shape, vertices))
      fail(op, no_solution, "builder failed; plane-cut fallback requires a convex polyhedron");
  }
  NCollection_List<TopoDS_Shape> args, tools, contactFaces;
  BOPAlgo_Operation              operation = BOPAlgo_CUT;
  args.Append(shape);
  for (size_t i = 0; i < edges.size(); ++i)
  {
    const auto edge    = TopoDS::Edge(edges[i]);
    const auto& [a, b] = supports[i];
    BRepAdaptor_Curve curve(edge);
    if (curve.GetType() != GeomAbs_Line || BRepAdaptor_Surface(a).GetType() != GeomAbs_Plane
        || BRepAdaptor_Surface(b).GetType() != GeomAbs_Plane)
    {
      if (wholeBody)
        fail(op, no_solution, "plane-cut fallback requires straight edges");
      fail(op,
           unsupported_geometry,
           "isolated chamfer requires a straight edge between planar supports");
    }
    const auto line                = curve.Line();
    const auto [da, db, reentrant] = planarSection(a, b, edge, line.Direction());
    double other                   = distance2;
    if (angle > 0)
    {
      const double theta = da.Angle(db);
      if (theta + angle >= M_PI - Precision::Angular())
        fail(op, no_solution, "the chamfer line does not meet its second support");
      other = distance1 * std::sin(angle) / std::sin(theta + angle);
    }
    double low = curve.FirstParameter(), high = curve.LastParameter();
    for (const auto& vertex : vertices)
    {
      const double t = ElCLib::Parameter(line, BRep_Tool::Pnt(TopoDS::Vertex(vertex)));
      low            = std::min(low, t);
      high           = std::max(high, t);
    }
    const auto                 origin = ElCLib::Value(low, line);
    BRepBuilderAPI_MakePolygon triangle(origin, origin.Translated(da * distance1));
    const auto                 firstLeg = triangle.Edge();
    triangle.Add(origin.Translated(db * other));
    triangle.Close();
    BRepPrimAPI_MakePrism prism(BRepBuilderAPI_MakeFace(triangle.Wire()),
                                gp_Vec(line.Direction()) * (high - low));
    tools.Append(prism.Shape());
    if (reentrant && !wholeBody)
    {
      operation = BOPAlgo_FUSE;
      for (const auto& leg : {firstLeg, triangle.Edge()})
        for (const auto& face : prism.Generated(leg))
          contactFaces.Append(face);
    }
  }
  BRepAlgoAPI_BooleanOperation change;
  change.SetArguments(args);
  change.SetTools(tools);
  change.SetOperation(operation);
  change.SetNonDestructive(true);
  change.Build();
  if (!change.IsDone() || !invalidity(change.Shape(), shape).empty())
    fail(op,
         no_solution,
         wholeBody ? "support-plane chamfer did not leave a valid solid"
                   : "isolated chamfer did not produce a valid body");
  if (!wholeBody && operation == BOPAlgo_CUT)
  {
    // Check only removed material. Neighbouring faces can gain a split vertex without losing area.
    BRepAlgoAPI_Common removed(*change.DSFiller());
    removed.SetArguments(args);
    removed.SetTools(tools);
    removed.SetNonDestructive(true);
    removed.Build();
    TopExp::MapShapes(edges.front(), TopAbs_VERTEX, vertices);
    if (!removed.IsDone() || !TopExp_Explorer(removed.Shape(), TopAbs_SOLID).More()
        || !insideFacePlanes(removed.Shape(), vertices))
      fail(op,
           no_solution,
           "the cut needs planar faces enclosing material visible from the selected edge");
  }
  // A surviving rectangular leg of an added wedge would hang past its support.
  for (const auto& face : contactFaces)
    if (!change.IsDeleted(face))
      fail(op, no_solution, "the isolated chamfer extends past its supporting face");
  TopExp_Explorer solids(change.Shape(), TopAbs_SOLID);
  if (!solids.More())
    fail(op,
         no_solution,
         wholeBody ? "support-plane chamfer did not leave a valid solid"
                   : "isolated chamfer consumes the body");
  const auto single = solids.Current();
  solids.Next();
  if (!wholeBody && solids.More())
    fail(op, no_solution, "isolated chamfer splits the body");
  FaceHistory history(op, hashes, bound);
  history.collect(change, shape);
  return history.finish(store(kernel, solids.More() ? change.Shape() : single));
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
      const auto check          = [&](const TopoDS_Shape& support, bool onCap) {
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
  const char* op    = "chamfer";
  const auto& shape = get(kernel, shapeId);
  if (!std::isfinite(distance1) || !std::isfinite(distance2) || distance1 <= 0 || distance2 <= 0
      || !std::isfinite(angle) || angle < 0 || angle >= M_PI / 2)
    fail(op, invalid_input, "chamfer distances must be positive");
  if (!referenceId && (distance1 != distance2 || angle > 0))
    fail(op, invalid_input, "asymmetric chamfer requires a reference face");
  auto      edges = subShapes(kernel, op, shape, edgeIds, TopAbs_EDGE);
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
  const auto bevelPlanes = [&] {
    return planarChamfer(kernel,
                         shape,
                         edges,
                         supports,
                         distance1,
                         distance2,
                         angle,
                         propagate,
                         hashes,
                         bound);
  };
  if (!propagate)
    return bevelPlanes();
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
          && !chamferHasSetbacks(adjacency,
                                 maker,
                                 distance1,
                                 distance2,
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
    fail(op,
         no_solution,
         nativeError.value_or("distance-angle chamfer builder failed"),
         edges,
         FailureKind::NativeBuilder);
  return bevelPlanes();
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
