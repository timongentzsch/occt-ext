// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

// Sheet thickening shares offset's C0 division and cancellation, including its
// edge-tolerance loop. Dividing changes topology, not the support geometry.
#include <BRepToolsExt_Operations.hxx>
#include <BRepOffsetExt_Thicken.hxx>
#include <BRepOffsetExt_Focal.hxx>
#include <TopoDS.hxx>
#include <GeomAlgoExt_Cancel.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRep_Tool.hxx>
#include <NCollection_Array1.hxx>
#include <algorithm>
#include <GeomAlgoExt_ModelTolerance.hxx>
#include <GeomAPI_ExtremaCurveCurve.hxx>
#include <Geom_Line.hxx>
#include <Geom_OffsetCurve.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <TopExp.hxx>
#include <BRepOffset_MakeOffset.hxx>
#include <BRepOffsetAPI_MakeThickSolid.hxx>
#include <cmath>
#include <utility>

namespace BRepExt
{
namespace
{
// A parallel at radius r moves radially by d*z'/|C'| in the meridian (r,z).
// Since this is independent of the rotation angle, the trimmed v intervals suffice.
bool crossesRevolutionAxis(const TopoDS_Face&         face,
                           const BRepAdaptor_Surface& surface,
                           const gp_Ax1&              axis,
                           double                     distance)
{
  const gp_Vec               z(axis.Direction());
  const Handle(Geom_Line)    line     = new Geom_Line(axis);
  const auto                 meridian = BRep_Tool::Surface(face)->UIso(0);
  const double               wall = face.Orientation() == TopAbs_REVERSED ? -distance : distance;
  NCollection_Array1<double> spans(1, surface.NbVIntervals(GeomAbs_C1) + 1);
  surface.VIntervals(spans, GeomAbs_C1);
  for (int i = spans.Lower(); i < spans.Upper(); ++i)
  {
    checkCancelled("thicken");
    const double first = spans(i), last = spans(i + 1);
    gp_Vec       transverse;
    const auto   crosses = [&](double v) {
      gp_Pnt p;
      gp_Vec tangent;
      meridian->D1(v, p, tangent);
      const auto angular = z.Crossed(gp_Vec(axis.Location(), p));
      if (angular.SquareMagnitude() > transverse.SquareMagnitude())
        transverse = angular;
      const double radius = line->Lin().Distance(p), speed = tangent.Magnitude();
      if (radius == 0 || speed == 0)
        return false;
      const double shrink = -wall * (tangent.Dot(z) / speed);
      // The stationary parameter and its two radial lengths are computed in floating point.
      return shrink > 0
             && radius - shrink <= BRepExt::tolerance::rounding(std::max(radius, shrink));
    };
    const auto atExtrema = [&](const Handle(Geom_Curve)& curve) {
      GeomAPI_ExtremaCurveCurve extrema(curve,
                                        line,
                                        first,
                                        last,
                                        -Precision::Infinite(),
                                        Precision::Infinite());
      for (int j = 1; j <= extrema.NbExtrema(); ++j)
      {
        double v, axial;
        extrema.Parameters(j, v, axial);
        if (crosses(v))
          return true;
      }
      return false;
    };
    if (crosses(first) || crosses(last) || crosses((first + last) / 2) || atExtrema(meridian))
      return true;
    if (transverse.Magnitude() <= gp::Resolution())
      continue;
    // A signed-radius extremum away from the axis is stationary in distance
    // to it. Both parallels cover a meridian that changes sides at a pole.
    const gp_Dir normal(transverse);
    for (double side : {-distance, distance})
      if (atExtrema(new Geom_OffsetCurve(meridian, side, normal, true)))
        return true;
  }
  return false;
}

void checkSheetSweep(const TopoDS_Face& face, double thickness, bool checkSpline)
{
  const BRepAdaptor_Surface surface(face);
  const auto                type        = surface.GetType();
  const auto                crossesAxis = [&](const gp_Ax1& axis, double distance) {
    try
    {
      return crossesRevolutionAxis(face, surface, axis, distance);
    }
    catch (const Standard_Failure&)
    {
      checkCancelled("thicken");
      fail("thicken",
           no_solution,
           "the normal sweep of the revolved meridian could not be evaluated",
                          {face});
    }
  };
  bool crosses;
  switch (type)
  {
    case GeomAbs_Cylinder:
    case GeomAbs_Cone:
    case GeomAbs_Sphere:
    case GeomAbs_Torus: {
      const auto fate = classifyForOffset(face, thickness);
      crosses         = !fate.vanish.empty() || !fate.partial.empty();
      if (!crosses && type == GeomAbs_Torus)
      {
        const auto torus = surface.Torus();
        if (torus.MajorRadius() <= torus.MinorRadius())
          crosses = crossesAxis(torus.Axis(), torus.Direct() ? thickness : -thickness);
      }
      break;
    }
    case GeomAbs_SurfaceOfRevolution:
      crosses = crossesAxis(surface.AxeOfRevolution(), thickness);
      break;
    default:
      crosses = checkSpline && focalSweep(face, thickness) == FocalSweep::Crosses;
  }
  if (!crosses)
    return;
  std::vector<TopoDS_Shape> witnesses;
  if (type == GeomAbs_Cylinder)
  {
    ShapeSet edges;
    TopExp::MapShapes(face, TopAbs_EDGE, edges);
    for (const auto& edge : edges)
      if (BRepAdaptor_Curve(TopoDS::Edge(edge)).GetType() == GeomAbs_Circle)
        witnesses.push_back(edge);
  }
  if (witnesses.empty())
    witnesses.push_back(face);
  fail("thicken",
       no_solution,
       type == GeomAbs_Cylinder
         ? "the thickness reaches the cylinder's axis: its circular boundaries collapse"
         : "the thickness reaches a principal radius of curvature: the normal sweep folds",
       witnesses,
       FailureKind::Curvature);
}

// Check face ownership because BRepCheck can accept a solid plus loose faces.
// A repeated occurrence is allowed when a solid owns it.
bool solidWall(const TopoDS_Shape& shape)
{
  if (!TopExp_Explorer(shape, TopAbs_SOLID).More())
    return false;
  TopExp_Explorer loose(shape, TopAbs_FACE, TopAbs_SOLID);
  if (loose.More())
  {
    ShapeSet owned;
    for (TopExp_Explorer solids(shape, TopAbs_SOLID); solids.More(); solids.Next())
      TopExp::MapShapes(solids.Current(), TopAbs_FACE, owned);
    for (; loose.More(); loose.Next())
      if (!owned.Contains(loose.Current()))
        return false;
  }
  return BRepCheck_Analyzer(shape).IsValid();
}
} // namespace

EvolutionData thicken(OcctKernel&             kernel,
                      uint32_t                id,
                      double                  thickness,
                      double                  tolerance,
                      const std::vector<int>& hashes,
                      int                     bound)
{
  return thickenWithJoin(kernel, id, thickness, tolerance, OffsetJoin::Arc, hashes, bound);
}

EvolutionData thickenWithJoin(OcctKernel&             kernel,
                              uint32_t                id,
                              double                  thickness,
                              double                  tolerance,
                              OffsetJoin              join,
                              const std::vector<int>& hashes,
                              int                     bound)
{
  FaceHistory history("thicken", hashes, bound);
  const auto  side = thickenSide(kernel, id, thickness, tolerance, join);
  side.retained.modified(history);
  if (side.offset)
    side.offset->generated(history);
  return history.finish(store(kernel, side.shape));
}

ThickenedSide thickenSide(OcctKernel& kernel,
                          uint32_t    id,
                          double      thickness,
                          double      tolerance,
                          OffsetJoin  join)
{
  const char*        op    = "thicken";
  const TopoDS_Shape given = get(kernel, id);
  if (!std::isfinite(thickness) || thickness == 0 || !std::isfinite(tolerance) || tolerance <= 0)
    fail(op, invalid_input, "a finite nonzero thickness and positive tolerance are required");
  if (join != OffsetJoin::Arc && join != OffsetJoin::Intersection)
    fail(op, invalid_input, "sheet thickening requires an arc or intersection join");
  const auto joinType = static_cast<GeomAbs_JoinType>(join);
  const bool sheet    = !TopExp_Explorer(given, TopAbs_SOLID).More();
  if (sheet)
    for (TopExp_Explorer faces(given, TopAbs_FACE); faces.More(); faces.Next())
      checkSheetSweep(TopoDS::Face(faces.Current()),
                      thickness,
                      given.ShapeType() == TopAbs_FACE || given.ShapeType() == TopAbs_SHELL);
  BRepBuilderAPI_Copy copy(given, true, false);
  Lineage             divided(given);
  divided.through(copy);
  const TopoDS_Shape work = dividedAtC0(copy.Shape(), divided);
  if (work.ShapeType() == TopAbs_FACE || work.ShapeType() == TopAbs_SHELL)
  {
    BRepOffset_MakeOffset maker;
    maker.Initialize(work, thickness, tolerance, BRepOffset_Skin, false, false, joinType, true);
    maker.MakeOffsetShape(progress(true)->Start());
    checkCancelled(op);
    if (!maker.IsDone() || maker.Shape().IsNull())
      fail(op, no_solution, "the divided sheet could not be thickened");
    if (!solidWall(maker.Shape()))
      thickenFailure(kernel, id, thickness);
    Lineage changed(work), walls(work);
    changed.through(maker);
    walls.images(maker);
    changed.within(maker.Shape());
    walls.within(maker.Shape());
    Lineage offset = divided;
    offset.then(walls);
    divided.then(changed);
    return {maker.Shape(), std::move(divided), std::move(offset)};
  }
  NCollection_List<TopoDS_Shape> empty;
  BRepOffsetAPI_MakeThickSolid   maker;
  maker.MakeThickSolidByJoin(work,
                             empty,
                             thickness,
                             tolerance,
                             BRepOffset_Skin,
                             false,
                             false,
                             joinType,
                             false,
                             progress(true)->Start());
  checkCancelled(op);
  if (!maker.IsDone() || maker.Shape().IsNull())
    fail(op, no_solution, "the body could not be thickened");
  if (sheet && !solidWall(maker.Shape()))
    thickenFailure(kernel, id, thickness);
  Lineage changed(work);
  changed.throughBoth(maker);
  changed.within(maker.Shape());
  divided.then(changed);
  return {maker.Shape(), std::move(divided), std::nullopt};
}
} // namespace BRepExt
