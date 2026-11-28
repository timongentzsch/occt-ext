// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_History.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <BOPTools_AlgoTools.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopExp.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Shell.hxx>

namespace BRepExt
{
EvolutionData unjoinFaces(OcctKernel&                  kernel,
                          uint32_t                     body,
                          const std::vector<uint32_t>& faces,
                          bool                         groupAdjacent,
                          const std::vector<int>&      hashes,
                          int                          bound)
{
  const char*         op    = "unjoinFaces";
  const TopoDS_Shape& input = get(kernel, body);
  FaceHistory         history(op, hashes, bound);
  if (input.ShapeType() != TopAbs_SOLID && input.ShapeType() != TopAbs_SHELL
      && input.ShapeType() != TopAbs_FACE)
    fail(op, invalid_input, "expected a solid, shell or face");

  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> all;
  TopExp::MapShapes(input, TopAbs_FACE, all);
  if (all.IsEmpty())
    fail(op, invalid_input, "the body has no faces");
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> selected;
  if (!faces.empty())
    for (const auto& face : subShapes(kernel, op, input, faces, TopAbs_FACE))
      selected.Add(face);

  BRep_Builder    builder;
  TopoDS_Compound result, grouped, remainder;
  builder.MakeCompound(result);
  builder.MakeCompound(grouped);
  builder.MakeCompound(remainder);
  auto detach = [&](const TopoDS_Shape& sheet) {
    // Copy topology once per sheet so even coincident vertices belong to different pieces.
    BRepBuilderAPI_Copy copy(sheet, false, false);
    if (!copy.IsDone() || !invalidity(copy.Shape()).empty())
      fail(op, no_solution, "could not detach a valid sheet", {sheet});
    history.collect(copy, sheet);
    builder.Add(result, copy.Shape());
  };
  for (const auto& face : all)
  {
    if (!faces.empty() && !selected.Contains(face))
      builder.Add(remainder, face);
    else if (!faces.empty() && groupAdjacent)
      builder.Add(grouped, face);
    else
      detach(face);
  }
  for (const auto& set : {grouped, remainder})
  {
    NCollection_List<TopoDS_Shape> blocks;
    BOPTools_AlgoTools::MakeConnexityBlocks(set, TopAbs_EDGE, TopAbs_FACE, blocks);
    for (const auto& block : blocks)
    {
      TopoDS_Iterator facesOfBlock(block);
      if (block.NbChildren() == 1)
        detach(facesOfBlock.Value());
      else
      {
        TopoDS_Shell shell;
        builder.MakeShell(shell);
        for (; facesOfBlock.More(); facesOfBlock.Next())
          builder.Add(shell, facesOfBlock.Value());
        shell.Closed(BRep_Tool::IsClosed(shell));
        detach(shell);
      }
    }
  }
  return history.finish(store(kernel, result));
}
} // namespace BRepExt
