// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_History.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <BOPTools_AlgoTools.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Wire.hxx>

#include <cmath>

namespace BRepExt
{
namespace
{
const char* const op = "cutBodies";

TopoDS_Edge endRay(const TopoDS_Edge& edge, bool start, const gp_Vec& sweep, double reach)
{
  BRepAdaptor_Curve curve(edge);
  const bool        low = start != (edge.Orientation() == TopAbs_REVERSED);
  gp_Pnt            end;
  gp_Vec            tangent;
  curve.D1(low ? curve.FirstParameter() : curve.LastParameter(), end, tangent);
  if (low)
    tangent.Reverse();
  const gp_Vec projected = sweep.Crossed(tangent.Crossed(sweep));
  if (projected.Magnitude() <= Precision::Angular() * tangent.Magnitude())
    fail(op, unsupported_geometry, "the cutter end has no tangent across the sweep", {edge});
  const gp_Pnt far = end.Translated(projected.Normalized() * reach);
  return start ? BRepBuilderAPI_MakeEdge(far, end).Edge()
               : BRepBuilderAPI_MakeEdge(end, far).Edge();
}

TopoDS_Shape cuttingWall(const TopoDS_Shape& cutter,
                         const Bnd_Box&      bounds,
                         Vec3                direction,
                         CutExtension        extension)
{
  const double norm = std::hypot(direction.x, direction.y, direction.z);
  if (!std::isfinite(norm) || norm <= 0.)
    fail(op, invalid_input, "a curve cutter needs a finite nonzero direction");
  const gp_Vec sweep(direction.x / norm, direction.y / norm, direction.z / norm);
  TopoDS_Wire  wire = cutter.ShapeType() == TopAbs_EDGE
                        ? BRepBuilderAPI_MakeWire(TopoDS::Edge(cutter)).Wire()
                        : TopoDS::Wire(cutter);
  Bnd_Box      all  = bounds;
  BRepBndLib::Add(wire, all);
  if (all.IsVoid() || all.IsOpen())
    fail(op, invalid_input, "the cutter and target must be bounded");
  const double reach = 2 * std::sqrt(all.SquareExtent());
  if (extension == CutExtension::Tangent && !BRep_Tool::IsClosed(wire))
  {
    BRepTools_WireExplorer it(wire);
    if (!it.More())
      fail(op, invalid_input, "empty cutter wire");
    const TopoDS_Edge first = it.Current();
    TopoDS_Edge       last  = first;
    for (; it.More(); it.Next())
      last = it.Current();
    BRepBuilderAPI_MakeWire extended;
    extended.Add(endRay(first, true, sweep, reach));
    extended.Add(wire);
    extended.Add(endRay(last, false, sweep, reach));
    if (!extended.IsDone())
      fail(op, no_solution, "could not connect the cutter extensions");
    wire = extended.Wire();
  }
  gp_Trsf shift;
  shift.SetTranslation(-sweep * reach);
  BRepPrimAPI_MakePrism prism(wire.Moved(TopLoc_Location(shift)), sweep * (2 * reach));
  if (!prism.IsDone())
    fail(op, no_solution, "could not sweep the cutter");
  return prism.Shape();
}
} // namespace

EvolutionData cutBodies(OcctKernel&                  kernel,
                        uint32_t                     targetId,
                        const std::vector<uint32_t>& cutters,
                        Vec3                         direction,
                        CutExtension                 extension,
                        double                       fuzzy,
                        const std::vector<int>&      hashes,
                        int                          bound)
{
  const auto& target    = get(kernel, targetId);
  const int   dimension = BOPTools_AlgoTools::Dimension(target);
  if (dimension < 2 || cutters.empty() || !std::isfinite(fuzzy) || fuzzy < 0
      || (extension != CutExtension::Trimmed && extension != CutExtension::Tangent))
    fail(op,
         invalid_input,
         "expected a solid or sheet, cutters, a valid extension and a nonnegative fuzzy tolerance");
  FaceHistory    history(op, hashes, bound);
  BooleanRequest request;
  request.operation = op;
  request.select    = Select::Slice;
  request.sources   = {target};
  request.fuzzy     = fuzzy;
  Bnd_Box bounds;
  BRepBndLib::Add(target, bounds);
  if (bounds.IsVoid() || bounds.IsOpen())
    fail(op, invalid_input, "the target must be bounded");
  for (uint32_t id : cutters)
  {
    const auto& cutter = get(kernel, id);
    if (cutter.ShapeType() == TopAbs_EDGE || cutter.ShapeType() == TopAbs_WIRE)
      request.tools.push_back(cuttingWall(cutter, bounds, direction, extension));
    else
    {
      const int cutterDimension = BOPTools_AlgoTools::Dimension(cutter);
      if (cutterDimension == 3)
      {
        // A solid partitions a target at its boundary, including any cavity shells.
        for (TopExp_Explorer shell(cutter, TopAbs_SHELL); shell.More(); shell.Next())
          request.tools.push_back(shell.Current());
      }
      else if (cutterDimension == 2)
        request.tools.push_back(cutter);
      else
        fail(op, invalid_input, "expected an edge, wire, sheet or solid cutter");
    }
  }

  int originalPieces;
  if (dimension == 3)
  {
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> solids;
    TopExp::MapShapes(target, TopAbs_SOLID, solids);
    originalPieces = solids.Extent();
  }
  else
  {
    NCollection_List<TopoDS_Shape> sheets;
    BOPTools_AlgoTools::MakeConnexityBlocks(target, TopAbs_EDGE, TopAbs_FACE, sheets);
    originalPieces = sheets.Extent();
  }
  auto result = booleanCells(request);
  if (result.shape.NbChildren() <= originalPieces)
    fail(op, no_solution, "the cutters do not divide the target");
  history.collect(result, target);
  return history.finish(store(kernel, result.shape));
}
} // namespace BRepExt
