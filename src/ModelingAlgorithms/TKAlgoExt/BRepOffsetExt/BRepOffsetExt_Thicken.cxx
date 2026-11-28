// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

// Sheet thickening shares offset's C0 division and cancellation, including its
// edge-tolerance loop. Dividing changes topology, not the support geometry.
#include <BRepToolsExt_Operations.hxx>
#include <BRepOffsetExt_Parts.hxx>
#include <BRepOffsetExt_Focal.hxx>
#include <TopoDS.hxx>
#include <GeomAlgoExt_Cancel.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <TopExp.hxx>
#include <BRepOffset_MakeOffset.hxx>
#include <BRepOffsetAPI_MakeThickSolid.hxx>
#include <cmath>

namespace BRepExt
{
namespace
{
// The cylinder's oriented normal changes its radius by exactly the signed wall.
// Beyond the axis OCCT can return a valid but inverted skin. Name the original rims.
void checkCylinderSweep(const TopoDS_Face& face, double thickness)
{
  const BRepAdaptor_Surface surface(face, false);
  if (surface.GetType() != GeomAbs_Cylinder)
    return;
  const gp_Cylinder cylinder = surface.Cylinder();
  const bool        outward  = cylinder.Direct() != (face.Orientation() == TopAbs_REVERSED);
  if (cylinder.Radius() + (outward ? thickness : -thickness) > 0)
    return;
  ShapeSet edges;
  TopExp::MapShapes(face, TopAbs_EDGE, edges);
  std::vector<TopoDS_Shape> rims;
  for (const auto& edge : edges)
    if (BRepAdaptor_Curve(TopoDS::Edge(edge)).GetType() == GeomAbs_Circle)
      rims.push_back(edge);
  if (rims.empty())
    rims.push_back(face);
  fail("thicken",
       no_solution,
       "the thickness reaches the cylinder's axis: its circular boundaries collapse",
       rims,
       FailureKind::Curvature);
}

// Fork dc0596466b checked face ownership because BRepCheck can accept a solid plus loose faces.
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
  const char*        op    = "thicken";
  const TopoDS_Shape given = get(kernel, id);
  if (!std::isfinite(thickness) || thickness == 0 || !std::isfinite(tolerance) || tolerance <= 0)
    fail(op, invalid_input, "a finite nonzero thickness and positive tolerance are required");
  if (join != OffsetJoin::Arc && join != OffsetJoin::Intersection)
    fail(op, invalid_input, "sheet thickening requires an arc or intersection join");
  // The open-cube construction in 203da1de4c gives distinct outward volumes for arc and intersection joins.
  const auto joinType = static_cast<GeomAbs_JoinType>(join);
  const bool sheet    = !TopExp_Explorer(given, TopAbs_SOLID).More();
  if (sheet)
    for (TopExp_Explorer faces(given, TopAbs_FACE); faces.More(); faces.Next())
    {
      const TopoDS_Face face = TopoDS::Face(faces.Current());
      checkCylinderSweep(face, thickness);
      if ((given.ShapeType() == TopAbs_FACE || given.ShapeType() == TopAbs_SHELL)
          && focalSweep(face, thickness) == FocalSweep::Crosses)
        fail(op,
             no_solution,
             "the thickness passes a principal radius of curvature: the normal sweep folds",
             {face},
             FailureKind::Curvature);
    }
  FaceHistory         history(op, hashes, bound);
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
      return thickenFailure(kernel, id, thickness);
    Lineage changed(work), walls(work);
    changed.through(maker);
    walls.images(maker);
    changed.within(maker.Shape());
    walls.within(maker.Shape());
    Lineage outer = divided, inner = divided;
    outer.then(changed);
    inner.then(walls);
    outer.modified(history);
    inner.generated(history);
    return history.finish(store(kernel, maker.Shape()));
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
    return thickenFailure(kernel, id, thickness);
  Lineage changed(work);
  changed.throughBoth(maker);
  changed.within(maker.Shape());
  divided.then(changed);
  divided.modified(history);
  return history.finish(store(kernel, maker.Shape()));
}
} // namespace BRepExt
