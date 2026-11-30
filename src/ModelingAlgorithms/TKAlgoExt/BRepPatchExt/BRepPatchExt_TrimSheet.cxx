// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepAlgoExt_Geometry.hxx>
#include <BRepOffsetExt_SewHistory.hxx>

#include <BOPTools_AlgoTools.hxx>
#include <BRepAlgoAPI_Check.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepGProp.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>
#include <ShapeAnalysis_FreeBounds.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Wire.hxx>

#include <algorithm>

namespace BRepExt
{
namespace
{
constexpr const char* op = "patchTrimToHole";

bool sameEdges(const ShapeSet& a, const ShapeSet& b)
{
  return a.Extent() == b.Extent() && std::all_of(a.begin(), a.end(), [&](const TopoDS_Shape& edge) {
           return b.Contains(edge);
         });
}

double length(const TopoDS_Shape& shape)
{
  GProp_GProps props;
  BRepGProp::LinearProperties(shape, props);
  return props.Mass();
}

// The closed chain of free edges of `sheet` that `edges` are, all of it and nothing else.
TopoDS_Wire freeRim(const OcctKernel&            kernel,
                    const TopoDS_Shape&          sheet,
                    const std::vector<uint32_t>& edges)
{
  ShapeSet selected;
  for (const auto& edge : subShapes(kernel, op, sheet, edges, TopAbs_EDGE))
    selected.Add(edge);
  ShapeAnalysis_FreeBounds free(sheet, false, true);
  for (TopExp_Explorer w(free.GetClosedWires(), TopAbs_WIRE); w.More(); w.Next())
  {
    ShapeSet rim;
    TopExp::MapShapes(w.Current(), TopAbs_EDGE, rim);
    if (sameEdges(selected, rim))
      return TopoDS::Wire(w.Current());
  }
  fail(op, invalid_input, "the selected edges must be one whole free rim of the base sheet");
}

// The part of the split sheet whose whole boundary is the rim: crossing the rim would leave it,
// and a part with another free edge would leave a gap beside the rim.
TopoDS_Shell boundedPiece(BRepAlgoAPI_Splitter& split, const TopoDS_Wire& rim, double tolerance)
{
  ShapeSet resultEdges, cut;
  TopExp::MapShapes(split.Shape(), TopAbs_EDGE, resultEdges);
  for (TopExp_Explorer e(rim, TopAbs_EDGE); e.More(); e.Next())
  {
    const auto& edge = e.Current();
    if (resultEdges.Contains(edge))
    {
      cut.Add(edge);
      continue;
    }
    double covered = 0.;
    for (const auto& image : split.Modified(edge))
      if (resultEdges.Contains(image))
      {
        cut.Add(image);
        covered += length(image);
      }
    if (!(std::abs(length(edge) - covered) <= tolerance))
      fail(op, no_solution, "the rim does not lie on the target sheet");
  }

  NCollection_List<TopoDS_Shape> remaining;
  for (TopExp_Explorer f(split.Shape(), TopAbs_FACE); f.More(); f.Next())
    remaining.Append(f.Current());
  TopoDS_Shell piece;
  while (!remaining.IsEmpty())
  {
    NCollection_List<TopoDS_Shape> block;
    BOPTools_AlgoTools::MakeConnexityBlock(remaining,
                                           cut,
                                           block,
                                           NCollection_BaseAllocator::CommonBaseAllocator());
    TopoDS_Shell shell;
    BRep_Builder().MakeShell(shell);
    for (const auto& face : block)
    {
      BRep_Builder().Add(shell, face);
      remaining.Remove(face);
    }
    Adjacency owners;
    TopExp::MapShapesAndAncestors(shell, TopAbs_EDGE, TopAbs_FACE, owners);
    ShapeSet boundary;
    for (int i = 1; i <= owners.Extent(); ++i)
      if (owners(i).Size() == 1 && !BRep_Tool::Degenerated(TopoDS::Edge(owners.FindKey(i))))
        boundary.Add(owners.FindKey(i));
    if (sameEdges(cut, boundary))
    {
      if (!piece.IsNull())
        fail(op, no_solution, "the rim bounds more than one part of the target sheet");
      piece = shell;
    }
  }
  if (piece.IsNull())
    fail(op, no_solution, "the rim bounds no part of the target sheet");
  return piece;
}
} // namespace

EvolutionData patchTrimToHole(OcctKernel&                  kernel,
                              uint32_t                     baseId,
                              const std::vector<uint32_t>& rimEdges,
                              uint32_t                     targetId,
                              double                       tolerance)
try
{
  const TopoDS_Shape base = get(kernel, baseId), target = get(kernel, targetId);
  if (base.IsSame(target) || !std::isfinite(tolerance) || tolerance <= 0.)
    fail(op, invalid_input, "two different sheets and a positive finite tolerance are required");
  for (const auto& sheet : {base, target})
    if (sheet.ShapeType() != TopAbs_FACE && sheet.ShapeType() != TopAbs_SHELL)
      fail(op, invalid_input, "the base and the target must be faces or shells");
  const auto rim = freeRim(kernel, base, rimEdges);

  BRepAlgoAPI_Splitter split;
  split.SetArguments({target});
  split.SetTools({rim});
  split.SetNonDestructive(true);
  split.SetFuzzyValue(tolerance);
  split.Build();
  if (!split.IsDone())
    fail(op, no_solution, "the target sheet could not be split at the rim");
  const auto            piece = boundedPiece(split, rim, tolerance);
  BRepBuilderAPI_Sewing sew(tolerance);
  sew.Add(base);
  sew.Add(piece);
  sew.Perform();
  auto result = sew.SewedShape();
  if (result.IsNull() || result.ShapeType() != TopAbs_SHELL || sew.NbMultipleEdges()
      || sew.NbDeletedFaces())
    fail(op, no_solution, "the base and the trimmed target do not join as one sheet");
  if (!sew.NbFreeEdges())
    result = closedSolid(op, sew, no_solution, 0.);
  if (!BRepAlgoAPI_Check(result, false, true).IsValid())
    fail(op, invalid_result, "the inserted sheet gives an invalid or self-intersecting result");

  occ::handle<BRepTools_History> history = new BRepTools_History({target}, split);
  BRepTools_History              sewing;
  for (const auto& removed : sewingHistory(sew,
                                           {base, split.Shape()},
                                           result,
                                           {TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX},
                                           sewing))
    sewing.Remove(removed);
  history->Merge(sewing);
  auto out    = stored(kernel, result);
  out.history = history;
  return out;
}
catch (const Standard_Failure& failure)
{
  fail(op, no_solution, failure.what());
}
} // namespace BRepExt
