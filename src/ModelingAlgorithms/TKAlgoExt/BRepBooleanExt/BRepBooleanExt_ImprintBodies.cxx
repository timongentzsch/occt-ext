// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepAlgoExt_Geometry.hxx>
#include <BRepBooleanExt_Completion.hxx>
#include <BRepToolsExt_History.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <BOPTools_AlgoTools.hxx>
#include <BRepAlgoAPI_Section.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>

#include <cmath>

namespace BRepExt
{
namespace
{
const char* const op = "imprintBodies";

void split(BRepAlgoAPI_Splitter&                 maker,
           const TopoDS_Shape&                   body,
           const NCollection_List<TopoDS_Shape>& edges,
           double                                fuzzy)
{
  NCollection_List<TopoDS_Shape> arguments;
  arguments.Append(body);
  maker.SetArguments(arguments);
  maker.SetTools(edges);
  maker.SetNonDestructive(true);
  if (fuzzy > 0)
    maker.SetFuzzyValue(fuzzy);
  maker.Build();
  if (!maker.IsDone() || !BRepCheck_Analyzer(maker.Shape()).IsValid())
    fail(op, no_solution, "a body could not be split along the section", {body});
}

//! `body` with its faces divided along `section` and, with `complete`, along what carries the
//! loose ends of the section on.
TopoDS_Shape imprinted(const TopoDS_Shape&                   body,
                       const NCollection_List<TopoDS_Shape>& section,
                       bool                                  complete,
                       double                                tolerance,
                       FaceHistory&                          history)
{
  BRepAlgoAPI_Splitter marked;
  split(marked, body, section, 0);
  ShapeSet inherited, delivered;
  TopExp::MapShapes(body, TopAbs_EDGE, inherited);
  // Splitting an existing edge only subdivides the old boundary.
  for (int i = inherited.Extent(); i > 0; --i)
    for (const auto& piece : marked.Modified(inherited(i)))
      inherited.Add(piece);
  for (TopExp_Explorer face(marked.Shape(), TopAbs_FACE); face.More(); face.Next())
    TopExp::MapShapes(face.Current(), TopAbs_EDGE, delivered);
  std::vector<TopoDS_Shape> edges;
  for (const auto& edge : delivered)
    if (!inherited.Contains(edge))
      edges.push_back(edge);
  if (edges.empty())
    fail(op, no_solution, "the section creates no new edge in a face of the body", {body});

  NCollection_List<TopoDS_Shape> runs;
  double                         fuzzy = 0;
  if (complete)
    runs = completionRuns(op, marked.Shape(), edges, tolerance, fuzzy);
  if (runs.IsEmpty())
  {
    history.collect(marked, body);
    return marked.Shape();
  }
  BRepAlgoAPI_Splitter completed;
  split(completed, marked.Shape(), runs, fuzzy);
  history.collectComposed(marked, completed, body);
  return completed.Shape();
}
} // namespace

BodyImprintResult imprintBodies(OcctKernel&             kernel,
                                uint32_t                targetId,
                                uint32_t                toolId,
                                ImprintCompletion       completeTarget,
                                bool                    imprintTool,
                                ImprintCompletion       completeTool,
                                double                  tolerance,
                                const std::vector<int>& hashes,
                                int                     bound)
{
  const auto& target = get(kernel, targetId);
  const auto& tool   = get(kernel, toolId);
  if (target.IsSame(tool) || BOPTools_AlgoTools::Dimension(target) < 2
      || BOPTools_AlgoTools::Dimension(tool) < 2)
    fail(op, invalid_input, "two different bodies, each a solid or a sheet, are required");
  const auto known = [](ImprintCompletion c) {
    return c == ImprintCompletion::None || c == ImprintCompletion::Extend;
  };
  if (!known(completeTarget) || (imprintTool && !known(completeTool)) || !std::isfinite(tolerance)
      || tolerance <= 0)
    fail(op, invalid_input, "a completion of None or Extend and a positive tolerance are required");

  NCollection_List<TopoDS_Shape> arguments, tools, section;
  arguments.Append(target);
  tools.Append(tool);
  BRepAlgoAPI_Section meet;
  meet.SetArguments(arguments);
  meet.SetTools(tools);
  meet.SetNonDestructive(true);
  meet.Build();
  if (meet.IsDone())
    for (TopExp_Explorer it(meet.Shape(), TopAbs_EDGE); it.More(); it.Next())
      section.Append(it.Current());
  if (section.IsEmpty())
    fail(op, no_solution, "the faces of the bodies do not cross along any edge");

  FaceHistory  targetHistory(op, hashes, bound), toolHistory(op, hashes, bound);
  const auto   targetShape = imprinted(target,
                                       section,
                                       completeTarget == ImprintCompletion::Extend,
                                       tolerance,
                                       targetHistory);
  TopoDS_Shape toolShape;
  if (imprintTool)
    toolShape =
      imprinted(tool, section, completeTool == ImprintCompletion::Extend, tolerance, toolHistory);

  BodyImprintResult result;
  result.target = targetHistory.finish(store(kernel, targetShape));
  try
  {
    if (imprintTool)
      result.tool = toolHistory.finish(store(kernel, toolShape));
  }
  catch (...)
  {
    release(kernel, result.target.resultId);
    throw;
  }
  return result;
}
} // namespace BRepExt
