// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepAlgoExt_FillHoles.hxx>
#include <BRepAlgoExt_Geometry.hxx>
#include <BRepAlgoExt_PatchLoop.hxx>
#include <BRepOffsetExt_SewHistory.hxx>

#include <BRepAlgoAPI_Check.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepTools_ReShape.hxx>
#include <BRep_Tool.hxx>
#include <ShapeAnalysis_FreeBounds.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Iterator.hxx>

namespace BRepExt
{
namespace
{
bool isFreeWire(const TopoDS_Shape& wire, const Adjacency& owners)
{
  for (TopExp_Explorer e(wire, TopAbs_EDGE); e.More(); e.Next())
    if (owners.FindFromKey(e.Current()).Size() != 1
        || BRep_Tool::Degenerated(TopoDS::Edge(e.Current())))
      return false;
  return true;
}
} // namespace

EvolutionData patchSheetHoles(OcctKernel&                  kernel,
                              const std::vector<uint32_t>& sheets,
                              double                       tolerance)
try
{
  constexpr const char* op = "patchSheetHoles";
  if (sheets.empty() || !std::isfinite(tolerance) || tolerance <= 0.)
    fail(op, invalid_input, "select sheets and a positive finite tolerance");

  BRepBuilderAPI_Sewing     join(tolerance);
  ShapeSet                  faces;
  std::vector<TopoDS_Shape> sources;
  for (uint32_t id : sheets)
  {
    const auto& sheet = get(kernel, id);
    if (sheet.ShapeType() != TopAbs_FACE && sheet.ShapeType() != TopAbs_SHELL)
      fail(op, invalid_input, "each selected shape must be a face or shell");
    for (TopExp_Explorer f(sheet, TopAbs_FACE); f.More(); f.Next())
    {
      if (faces.Contains(f.Current()))
        fail(op, invalid_input, "a selected face occurs more than once");
      faces.Add(f.Current());
    }
    sources.push_back(sheet);
    join.Add(sheet);
  }
  join.Perform();
  const auto& sheet = join.SewedShape();
  if (sheet.IsNull() || (sheet.ShapeType() != TopAbs_FACE && sheet.ShapeType() != TopAbs_SHELL)
      || join.NbDeletedFaces() || join.NbMultipleEdges())
    fail(op, no_solution, "the selected sheets must form one connected manifold sheet");
  if (!join.NbFreeEdges())
    fail(op, invalid_input, "the selected sheets have no hole");
  occ::handle<BRepTools_History> history = new BRepTools_History;
  const auto                     types   = {TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX};
  for (const auto& removed : sewingHistory(join, sources, sheet, types, *history))
    history->Remove(removed);

  // A free inner trim bounds material missing from its own face: without it the face is whole.
  Adjacency owners;
  TopExp::MapShapesAndAncestors(sheet, TopAbs_EDGE, TopAbs_FACE, owners);
  BRepTools_ReShape reshape;
  for (TopExp_Explorer f(sheet, TopAbs_FACE); f.More(); f.Next())
  {
    const auto face = TopoDS::Face(f.Current().Oriented(TopAbs_FORWARD));
    for (TopoDS_Iterator w(face); w.More(); w.Next())
      if (w.Value().ShapeType() == TopAbs_WIRE && holeOf(w.Value(), face)
          && isFreeWire(w.Value(), owners))
        reshape.Remove(w.Value());
  }
  const TopoDS_Shape whole   = reshape.Apply(sheet);
  auto               trimmed = reshape.History();
  // ReShape stops at a removed wire. Its edges and vertices survive only if used elsewhere.
  ShapeSet remaining;
  TopExp::MapShapes(whole, remaining);
  for (auto type : {TopAbs_EDGE, TopAbs_VERTEX})
    for (TopExp_Explorer it(sheet, type); it.More(); it.Next())
      if (!remaining.Contains(it.Current()))
        trimmed->Remove(it.Current());
  history->Merge(trimmed);

  ShapeAnalysis_FreeBounds free(whole, false, true);
  if (TopExp_Explorer(free.GetOpenWires(), TopAbs_EDGE).More())
    fail(op, no_solution, "some free edges do not form a closed rim");
  BRepBuilderAPI_Sewing close(tolerance);
  close.Add(whole);
  std::vector<TopoDS_Shape>      added{whole};
  occ::handle<BRepTools_History> caps = new BRepTools_History;
  for (TopExp_Explorer w(free.GetClosedWires(), TopAbs_WIRE); w.More(); w.Next())
  {
    std::vector<PatchSide> sides;
    for (TopExp_Explorer e(w.Current(), TopAbs_EDGE); e.More(); e.Next())
      sides.push_back({TopoDS::Edge(e.Current()), {}, 0});
    // The angle bounds contact with a support, and a free rim has none.
    const auto cap = patchLoop(sides, tolerance, 1.);
    close.Add(cap);
    added.push_back(cap);
    for (const auto& side : sides)
      caps->AddGenerated(side.edge, cap);
  }
  close.Perform();
  const auto solid = closedSolid(op, close, no_solution, 0.);
  if (solid.IsNull() || close.NbDeletedFaces() || close.NbMultipleEdges())
    fail(op, no_solution, "the patches do not close one manifold solid");
  if (!BRepAlgoAPI_Check(solid, false, true).IsValid())
    fail(op, invalid_result, "filling the holes produced an invalid or self-intersecting solid");
  occ::handle<BRepTools_History> sewing = new BRepTools_History;
  for (const auto& removed : sewingHistory(close, added, solid, types, *sewing))
    sewing->Remove(removed);
  history->Merge(caps);
  history->Merge(sewing);
  auto out    = stored(kernel, solid);
  out.history = history;
  return out;
}
catch (const Standard_Failure& failure)
{
  fail("patchSheetHoles", no_solution, failure.what());
}
} // namespace BRepExt
