// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepBooleanExt_Completion.hxx>
#include <BRepToolsExt_History.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <BOPTools_AlgoTools.hxx>
#include <BRepAlgoAPI_Section.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepCheck_Analyzer.hxx>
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
EvolutionData imprinted(OcctKernel&                           kernel,
                        const TopoDS_Shape&                   body,
                        const NCollection_List<TopoDS_Shape>& section,
                        bool                                  complete,
                        double                                tolerance,
                        const std::vector<int>&               hashes,
                        int                                   bound)
{
  FaceHistory          history(op, hashes, bound);
  BRepAlgoAPI_Splitter marked;
  split(marked, body, section, 0);
  NCollection_List<TopoDS_Shape> runs;
  double                         fuzzy = 0;
  if (complete)
  {
    // The section as the body has it now: only its ends are carried on, not what was loose before.
    std::vector<TopoDS_Shape> edges;
    for (const auto& edge : section)
    {
      const auto& pieces = marked.Modified(edge);
      if (pieces.IsEmpty() && !marked.IsDeleted(edge))
        edges.push_back(edge);
      for (const auto& piece : pieces)
        edges.push_back(piece);
    }
    runs = completionRuns(op, marked.Shape(), edges, tolerance, fuzzy);
  }
  if (runs.IsEmpty())
  {
    history.collect(marked, body);
    return history.finish(store(kernel, marked.Shape()));
  }
  BRepAlgoAPI_Splitter completed;
  split(completed, marked.Shape(), runs, fuzzy);
  history.collectComposed(marked, completed, body);
  return history.finish(store(kernel, completed.Shape()));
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

  BodyImprintResult result;
  result.target = imprinted(kernel,
                            target,
                            section,
                            completeTarget == ImprintCompletion::Extend,
                            tolerance,
                            hashes,
                            bound);
  if (!imprintTool)
    return result;
  try
  {
    result.tool = imprinted(kernel,
                            tool,
                            section,
                            completeTool == ImprintCompletion::Extend,
                            tolerance,
                            hashes,
                            bound);
  }
  catch (...)
  {
    release(kernel, result.target.resultId);
    throw;
  }
  return result;
}
} // namespace BRepExt
