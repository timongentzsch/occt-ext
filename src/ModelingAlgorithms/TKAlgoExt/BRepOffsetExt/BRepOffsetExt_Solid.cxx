// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

// The offset of a whole body, with the faces that it cannot keep taken out first.
//
// OpenCascade removes faces that an offset shrinks to nothing only where every face is flat
// (BRepOffset_MakeOffset.cxx, `myIsPlanar`): a fillet whose radius the distance reaches comes
// back turned inside out, as an invalid solid or not at all. So the faces are classified first
// (BRepOffsetExt_Parts.hxx), those that vanish are removed from a working copy by extending their
// neighbours (BRepAlgoAPI_Defeaturing), and that copy is offset. What is bent too tightly in a
// part of a face only cannot be removed like that and is refused, naming the face.

#include <GeomAlgoExt_Cancel.hxx>
#include <BRepOffsetExt_Kept.hxx>
#include <BRepOffsetExt_Solid.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <BRepAlgoAPI_Defeaturing.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <Geom_Circle.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <gp_Torus.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepOffset_MakeOffset.hxx>
#include <BRep_Tool.hxx>
#include <GeomLib_IsPlanarSurface.hxx>
#include <Geom_Surface.hxx>
#include <ShapeBuild_ReShape.hxx>
#include <ShapeUpgrade_ShapeDivideContinuity.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>

#include <cmath>

namespace BRepExt
{

namespace
{
// A complete ring torus is C + B_r (core circle C, radius-r ball). Its outward
// parallel body is C + B_(r+d), by associativity of the Minkowski sum. Beyond
// the hole closure the meridian is the disk centred at (R,0), restricted to
// radial coordinate >= 0. Revolve that clipped disk, not the self-crossing
// continuation of the toroidal surface. The derivation is in
// dox/extensions/operations/BRepOffsetExt.md.
TopoDS_Shape closedRingOffset(const TopoDS_Shape& body, double distance, Lineage& faces)
{
  if (!(distance > 0))
    return {};
  TopExp_Explorer it(body, TopAbs_FACE);
  if (!it.More())
    return {};
  const TopoDS_Face source = TopoDS::Face(it.Current());
  it.Next();
  if (it.More())
    return {};
  const BRepAdaptor_Surface support(source);
  if (support.GetType() != GeomAbs_Torus || !(estimatedVolume(body) > 0)
      || !BRepCheck_Analyzer(body).IsValid())
    return {};
  const gp_Torus torus = support.Torus();
  const double   R = torus.MajorRadius(), r = torus.MinorRadius(), a = r + distance;
  if (!(r < R && a > R) || !std::isfinite(a))
    return {};
  const double z = std::sqrt((a - R) * (a + R));
  if (!std::isfinite(z))
    return {};
  const gp_Ax3              axes   = torus.Position();
  const gp_Pnt              centre = axes.Location().Translated(gp_Vec(axes.XDirection()) * R);
  const gp_Ax2              section(centre,
                       gp_Dir(gp_Vec(axes.XDirection()).Crossed(gp_Vec(axes.Direction()))),
                       axes.XDirection());
  const double              angle     = std::acos(-R / a);
  const Handle(Geom_Circle) circle    = new Geom_Circle(section, a);
  const Handle(Geom_TrimmedCurve) arc = new Geom_TrimmedCurve(circle, -angle, angle);
  const gp_Pnt      bottom            = axes.Location().Translated(gp_Vec(axes.Direction()) * -z);
  const gp_Pnt      top               = axes.Location().Translated(gp_Vec(axes.Direction()) * z);
  const TopoDS_Edge rim               = BRepBuilderAPI_MakeEdge(arc, bottom, top).Edge();
  const TopoDS_Edge axis              = BRepBuilderAPI_MakeEdge(top, bottom).Edge();
  const TopoDS_Face disk =
    BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(rim, axis).Wire()).Face();
  BRepPrimAPI_MakeRevol revolve(disk, gp_Ax1(axes.Location(), axes.Direction()), true);
  checkCancelled("offsetSolid");
  if (!revolve.IsDone())
    return {};
  const TopoDS_Shape result = singleSolid(revolve.Shape());
  if (result.IsNull() || !BRepCheck_Analyzer(result).IsValid() || !(estimatedVolume(result) > 0))
    return {};
  std::vector<TopoDS_Shape> images;
  for (TopExp_Explorer f(result, TopAbs_FACE); f.More(); f.Next())
    images.push_back(f.Current());
  faces.set(source, images);
  return result;
}

TopoDS_Shape mergePlanarDivisions(const TopoDS_Shape&              body,
                                  const TopoDS_Shape&              split,
                                  const Handle(BRepTools_History)& history,
                                  Lineage&                         faces)
{
  // A spline knot can split a geometrically planar face. Its two offset
  // planes coincide and have no unique intersection. Remove only seams
  // introduced inside that source face, preserving selectable boundaries.
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> planarSeams;
  for (TopExp_Explorer it(body, TopAbs_FACE); it.More(); it.Next())
  {
    const auto& parts = history->Modified(it.Current());
    if (parts.Size() < 2
        || !GeomLib_IsPlanarSurface(BRep_Tool::Surface(TopoDS::Face(it.Current())),
                                    Precision::Intersection())
              .IsPlanar())
      continue;
    NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> seen;
    for (const auto& part : parts)
    {
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> edges;
      TopExp::MapShapes(part, TopAbs_EDGE, edges);
      for (const auto& edge : edges)
        if (!seen.Add(edge))
          planarSeams.Add(edge);
    }
  }
  if (planarSeams.IsEmpty())
    return split;
  ShapeUpgrade_UnifySameDomain merge(split, false, true, false);
  for (TopExp_Explorer it(split, TopAbs_EDGE); it.More(); it.Next())
    if (!planarSeams.Contains(it.Current()))
      merge.KeepShape(it.Current());
  merge.Build();
  if (merge.Shape().IsNull() || !BRepCheck_Analyzer(merge.Shape()).IsValid())
    return split;
  faces.throughHistory(merge.History());
  faces.within(merge.Shape());
  return merge.Shape();
}
} // namespace

TopoDS_Shape dividedAtC0(const TopoDS_Shape& body, Lineage& faces)
{
  bool any = false;
  for (TopExp_Explorer all(body, TopAbs_FACE); all.More() && !any; all.Next())
    any = BRep_Tool::Surface(TopoDS::Face(all.Current()))->Continuity() == GeomAbs_C0;
  if (!any)
    return body;
  ShapeUpgrade_ShapeDivideContinuity divide(body);
  divide.SetSurfaceCriterion(GeomAbs_C1);
  divide.SetBoundaryCriterion(GeomAbs_C0);
  divide.SetPCurveCriterion(GeomAbs_C0);
  if (!divide.Perform())
    return body;
  const auto history = divide.GetContext()->History();
  faces.throughHistory(history);
  const TopoDS_Shape split = divide.Result();

  try
  {
    return mergePlanarDivisions(body, split, history, faces);
  }
  catch (const Standard_Failure&)
  {
    checkCancelled("offset");
    return split;
  }
}

TopoDS_Shape withoutVanishing(const char*         op,
                              const TopoDS_Shape& solid,
                              double              distance,
                              Lineage&            faces)
{
  const OffsetFate fate = classifyForOffset(solid, distance);
  if (!fate.partial.empty())
    fail(op,
         unsupported_geometry,
         "a face is bent more tightly than the distance in a part of it; its offset would cross "
         "itself there",
         fate.partial);
  if (fate.vanish.empty())
    return solid;
  BRepAlgoAPI_Defeaturing remove;
  remove.SetShape(solid);
  for (const TopoDS_Shape& face : fate.vanish)
    remove.AddFaceToRemove(face);
  remove.Build(progress(true)->Start());
  checkCancelled(op);
  std::vector<TopoDS_Shape> left;
  if (remove.IsDone() && !remove.HasErrors())
    for (const TopoDS_Shape& face : fate.vanish)
      if (!remove.IsDeleted(face))
        left.push_back(face);
  const TopoDS_Shape without =
    remove.IsDone() && !remove.HasErrors() ? singleSolid(remove.Shape()) : TopoDS_Shape();
  if (without.IsNull() || !left.empty() || !BRepCheck_Analyzer(without).IsValid())
    fail(op,
         no_solution,
         "faces are bent more tightly than the distance, and the faces around them cannot be "
         "extended to close the body without them",
         left.empty() ? fate.vanish : left);
  faces.through(remove);
  return without;
}

namespace
{
TopoDS_Shape buildOffset(BRepOffset_MakeOffset&           maker,
                         const TopoDS_Shape&              work,
                         double                           distance,
                         double                           tolerance,
                         OffsetJoin                       join,
                         const std::vector<TopoDS_Shape>& pushed,
                         double                           pushedBy,
                         Lineage&                         faces)
{
  // Faces with their own offset meet neighbouring faces by intersection.
  const auto joinType = pushed.empty() ? static_cast<GeomAbs_JoinType>(join) : GeomAbs_Intersection;
  try
  {
    maker.Initialize(work, distance, tolerance, BRepOffset_Skin, false, false, joinType);
    for (const auto& face : pushed)
      maker.SetOffsetOnFace(TopoDS::Face(face), pushedBy);
    maker.MakeOffsetShape(progress(true)->Start());
    checkCancelled("offset");
    if (!maker.IsDone())
      return {};

    TopoDS_Shape result = maker.Shape();
    // The builder can leave a small solid beside unclosed faces. Preserve the
    // entire offset when unwrapping a compound.
    while (!result.IsNull()
           && (result.ShapeType() == TopAbs_COMPOUND || result.ShapeType() == TopAbs_COMPSOLID)
           && result.NbChildren() == 1)
      result = TopoDS_Iterator(result).Value();
    if (result.IsNull() || result.ShapeType() != TopAbs_SOLID
        || !BRepCheck_Analyzer(result).IsValid())
      return {};
    const double after = estimatedVolume(result);
    if (!std::isfinite(after) || after <= 0.0)
      return {};
    if (pushed.empty())
    {
      const double before = estimatedVolume(work);
      if (!std::isfinite(before) || (after - before) * distance <= 0.0)
        return {};
    }
    if (intersectsItself(result))
      return {};
    faces.images(maker);
    faces.within(result);
    return result;
  }
  catch (const Standard_Failure& error)
  {
    checkCancelled("offset");
    const char* detail = error.what();
    if (detail && std::string(detail).find("offset normal retry") != std::string::npos)
      fail("offset", no_solution, std::string("offset construction refused: ") + detail);
    return {};
  }
}

} // namespace

bool joinsClose(const TopoDS_Shape&       split,
                const BRepOffset_Analyse& analysis,
                double                    distance,
                const ShapeSet&           fixed)
{
  if (!analysis.IsDone())
    return false;
  const auto closing = distance < 0 ? ChFiDS_Convex : ChFiDS_Concave;
  for (TopExp_Explorer edges(split, TopAbs_EDGE); edges.More(); edges.Next())
  {
    const auto edge = TopoDS::Edge(edges.Current());
    if (!fixed.IsEmpty())
    {
      if (BRep_Tool::Degenerated(edge))
        continue;
      if (!analysis.HasAncestor(edge))
        return false;
      const auto& sides = analysis.Ancestors(edge);
      if (sides.IsEmpty() || sides.Size() > 2)
        return false;
      if (sides.First().IsSame(sides.Last()) || fixed.Contains(sides.First())
          || fixed.Contains(sides.Last()))
        continue;
    }
    const auto& intervals = analysis.Type(edge);
    if (intervals.IsEmpty())
      return false;
    for (const auto& interval : intervals)
      if (interval.Type() != closing && interval.Type() != ChFiDS_Tangential)
        return false;
  }
  return true;
}

TopoDS_Shape offsetBody(const TopoDS_Shape&              work,
                        double                           distance,
                        double                           tolerance,
                        OffsetJoin                       join,
                        const std::vector<TopoDS_Shape>& pushed,
                        double                           pushedBy,
                        Lineage&                         faces)
{
  BRepOffset_MakeOffset maker;
  return buildOffset(maker, work, distance, tolerance, join, pushed, pushedBy, faces);
}

TopoDS_Shape uniformOffset(const char*         op,
                           const TopoDS_Shape& source,
                           double              distance,
                           double              tolerance,
                           OffsetJoin          join,
                           Lineage&            faces)
{
  const auto            split = dividedAtC0(source, faces);
  const auto            work  = withoutVanishing(op, split, distance, faces);
  BRepOffset_MakeOffset maker;
  auto result = buildOffset(maker, work, distance, tolerance, join, {}, 0.0, faces);
  if (!result.IsNull() || split.IsSame(source) || !work.IsSame(split))
    return result;
  // A parametric split can introduce a seam that the offset cannot reconnect.
  // The original supports can meet by intersection when no arc join needs a round face.
  try
  {
    if (join != OffsetJoin::Intersection
        && (join != OffsetJoin::Arc || !joinsClose(split, maker.GetAnalyse(), distance, {})))
      return {};
    FaceSet all;
    for (TopExp_Explorer it(source, TopAbs_FACE); it.More(); it.Next())
      all.Add(it.Current());
    Lineage     kept(source);
    std::string why;
    result = keptOffset(source, all, distance, tolerance, kept, why);
    checkCancelled(op);
    if (!result.IsNull())
      faces = std::move(kept);
    return result;
  }
  catch (const Standard_Failure&)
  {
    checkCancelled(op);
    return {};
  }
}

EvolutionData offsetSolid(OcctKernel&             kernel,
                          uint32_t                shapeId,
                          double                  distance,
                          double                  tolerance,
                          OffsetJoin              join,
                          const std::vector<int>& hashes,
                          int                     bound)
{
  const char* const  op    = "offsetSolid";
  const TopoDS_Shape solid = singleSolid(get(kernel, shapeId));
  if (solid.IsNull() || !std::isfinite(distance) || distance == 0.0 || !std::isfinite(tolerance)
      || tolerance <= 0.0 || join < OffsetJoin::Arc || join > OffsetJoin::Intersection)
    fail(op,
         invalid_input,
         "one solid, a distance that is not zero, a positive tolerance and a supported join are "
         "required");
  FaceHistory  history(op, hashes, bound);
  Lineage      faces(solid);
  TopoDS_Shape result = closedRingOffset(solid, distance, faces);
  if (result.IsNull())
    result = uniformOffset(op, solid, distance, tolerance, join, faces);
  if (result.IsNull())
    fail(op,
         no_solution,
         distance < 0 ? "the body has no inside left at this distance, or its offset crosses itself"
                      : "the offset of the body crosses itself or could not be built");
  // Apart from the kernel's own word: nothing of the result is nearer to the input than asked.
  std::vector<TopoDS_Shape> skin;
  for (TopExp_Explorer all(result, TopAbs_FACE); all.More(); all.Next())
    skin.push_back(all.Current()); // Arc joins need not descend from an input face.
  const double required = std::abs(distance) - clearanceSlack * tolerance;
  const auto   nearest  = clearance(skin, solid, {}, 0, required);
  if (!nearest.resolved || nearest.covered != nearest.expected || !std::isfinite(nearest.minimum))
    fail(op,
         no_solution,
         "the minimum clearance of the reconstructed offset could not be measured");
  if (!nearest.satisfies(required))
    fail(op,
         no_solution,
         "the offset comes nearer to the body than the distance; its reconstructed faces or joins "
         "do not preserve clearance");
  // As upstream's offsetWithHistory has it: an offset face is generated by the face it is of.
  faces.generated(history);
  for (TopExp_Explorer all(solid, TopAbs_FACE); all.More(); all.Next())
    if (history.tracks(all.Current()) && faces.of(all.Current()).empty())
      history.deleted(all.Current());
  return history.finish(store(kernel, result));
}

} // namespace BRepExt
