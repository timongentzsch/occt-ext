// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepOffsetExt_Solid.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepFilletExt_Untouched.hxx>

#include <BRepAlgoAPI_Cut.hxx>
#include <BRepCheck_Analyzer.hxx>

#include <cmath>

namespace BRepExt
{

EvolutionData hollowByOffset(OcctKernel&                  kernel,
                             uint32_t                     body,
                             const std::vector<uint32_t>& openFaces,
                             double                       distance,
                             double                       tolerance,
                             const std::vector<int>&      hashes,
                             int                          bound,
                             bool                         local)
{
  if (local || !openFaces.empty())
    return shell(kernel,
                 body,
                 openFaces,
                 -distance,
                 tolerance,
                 OffsetJoin::Intersection,
                 hashes,
                 bound,
                 local);

  const char* const  op    = "hollow";
  const TopoDS_Shape shape = singleSolid(get(kernel, body));
  if (shape.IsNull() || !std::isfinite(distance) || distance == 0.0 || !std::isfinite(tolerance)
      || tolerance <= 0.0)
    fail(op,
         invalid_input,
         "closed Hollow requires a solid, a nonzero wall and positive tolerance");
  const double required = std::abs(distance) - clearanceSlack * tolerance;
  if (required <= 0.)
    fail(op,
         no_solution,
         "the wall is no larger than the clearance allowance; increase the wall "
         "thickness or lower the offset tolerance");
  FaceHistory        history(op, hashes, bound);
  Lineage            walls(shape);
  const TopoDS_Shape offset =
    uniformOffset(op, shape, distance, tolerance, OffsetJoin::Intersection, walls);
  if (offset.IsNull())
    fail(op, no_solution, "the offset wall is empty or crosses itself; reduce the thickness");

  const TopoDS_Shape&        outside = distance > 0 ? offset : shape;
  const TopoDS_Shape&        inside  = distance > 0 ? shape : offset;
  Untouched<BRepAlgoAPI_Cut> cut(outside, inside);
  if (!cut.IsDone() || cut.HasErrors() || cut.Shape().IsNull()
      || !BRepCheck_Analyzer(cut.Shape()).IsValid())
  {
    fail(op, no_solution, "the inner cavity could not be subtracted");
  }
  for (TopExp_Explorer faces(outside, TopAbs_FACE); faces.More(); faces.Next())
  {
    if (cut.IsDeleted(faces.Current()) || !cut.Modified(faces.Current()).IsEmpty())
    {
      fail(op, no_solution, "the inner cavity crosses the outer skin", {faces.Current()});
    }
  }
  // A closed cavity adds a shell inside the outer skin.
  int before = 0, after = 0;
  for (TopExp_Explorer shells(outside, TopAbs_SHELL); shells.More(); shells.Next())
    before++;
  for (TopExp_Explorer shells(cut.Shape(), TopAbs_SHELL); shells.More(); shells.Next())
    after++;
  if (after <= before)
    fail(op, no_solution, "no enclosed cavity was created");
  walls.through(cut);
  walls.within(cut.Shape());
  // Whole trimmed-face clearance, independently of offset lineage construction.
  if (!clearance(walls.all(), shape, {}, 0, required).satisfies(required))
    fail(op, no_solution, "the wall comes out thinner than asked; the inside meets itself");
  walls.generated(history);
  return history.finish(store(kernel, cut.Shape()));
}

} // namespace BRepExt
