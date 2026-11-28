// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepOffsetExt_Thicken.hxx>
#include <BRepFilletExt_Untouched.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <GeomAlgoExt_Cancel.hxx>

#include <cmath>

namespace BRepExt
{

EvolutionData thickenSides(OcctKernel&             kernel,
                           uint32_t                sheet,
                           double                  front,
                           double                  back,
                           double                  tolerance,
                           const std::vector<int>& hashes,
                           int                     bound,
                           OffsetJoin              join)
{
  const char* const op    = "thickenSides";
  const auto&       input = get(kernel, sheet);
  if ((input.ShapeType() != TopAbs_FACE && input.ShapeType() != TopAbs_SHELL)
      || !std::isfinite(front) || !std::isfinite(back) || front < 0 || back < 0
      || (front == 0 && back == 0))
    fail(op,
         invalid_input,
         "a face or sheet and two nonnegative extents, at least one positive, are required");
  if (input.ShapeType() == TopAbs_SHELL && !BRepCheck_Analyzer(input, false).IsValid())
    fail(op, invalid_input, "the sheet must be a connected, valid shell");
  if (front == 0 || back == 0)
    return thickenWithJoin(kernel, sheet, front - back, tolerance, join, hashes, bound);

  FaceHistory history(op, hashes, bound);
  auto        positive = thickenSide(kernel, sheet, front, tolerance, join);
  auto        negative = thickenSide(kernel, sheet, -back, tolerance, join);
  if (!positive.offset || !negative.offset)
    fail(op, unsupported_geometry, "the sheet does not yield a single offset skin on both sides");
  Untouched<BRepAlgoAPI_Fuse> fuse(positive.shape, negative.shape);
  checkCancelled(op);
  if (!fuse.IsDone() || fuse.HasErrors())
    fail(op, no_solution, "the two walls could not be joined at the sheet");
  fuse.SimplifyResult();
  const TopoDS_Shape solid = singleSolid(fuse.Shape());
  if (solid.IsNull() || TopExp_Explorer(fuse.Shape(), TopAbs_FACE, TopAbs_SOLID).More()
      || !BRepCheck_Analyzer(solid).IsValid())
    fail(op, no_solution, "the two walls do not make one valid solid");

  Handle(BRepTools_History) images = new BRepTools_History;
  for (Lineage* side : {&*positive.offset, &*negative.offset})
  {
    side->through(fuse);
    side->within(solid);
    for (TopExp_Explorer f(input, TopAbs_FACE); f.More(); f.Next())
      for (const auto& skin : side->of(f.Current()))
        images->AddGenerated(f.Current(), skin);
  }
  // The original sheet is internal to the joined wall.
  for (TopExp_Explorer f(input, TopAbs_FACE); f.More(); f.Next())
    images->Remove(f.Current());
  history.collect(*images, input);
  auto made    = history.finish(store(kernel, solid));
  made.history = images;
  return made;
}

} // namespace BRepExt
