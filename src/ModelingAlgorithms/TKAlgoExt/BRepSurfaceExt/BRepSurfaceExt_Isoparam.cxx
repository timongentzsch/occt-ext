// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_History.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepTools.hxx>
#include <BRep_Tool.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <GeomConvert.hxx>
#include <ShapeBuild_ReShape.hxx>
#include <ShapeExtend_CompositeSurface.hxx>
#include <ShapeFix.hxx>
#include <ShapeFix_ComposeShell.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>
#include <cmath>

namespace BRepExt
{
namespace
{
constexpr const char* op = "isoparamFamily";

EvolutionData subdivide(OcctKernel&                kernel,
                        const TopoDS_Shape&        owner,
                        const TopoDS_Shape&        selected,
                        bool                       alongU,
                        const std::vector<double>& parameters,
                        double                     tolerance,
                        const std::vector<int>&    hashes,
                        int                        bound)
{
  if (owner.ShapeType() != TopAbs_FACE && owner.ShapeType() != TopAbs_SHELL
      && owner.ShapeType() != TopAbs_SOLID)
    fail(op, invalid_input, "subdivision requires a face, shell or solid owner");
  FaceHistory history(op, hashes, bound);
  // Composing a shell may update the p-curves and tolerances of edges.
  BRepBuilderAPI_Copy copy(owner, true, false);
  auto                face = TopoDS::Face(copy.ModifiedShape(selected).Oriented(TopAbs_FORWARD));
  TopLoc_Location     location;
  auto                support = BRep_Tool::Surface(face, location);
  while (auto trim = occ::down_cast<Geom_RectangularTrimmedSurface>(support))
    support = trim->BasisSurface();
  double u0, u1, v0, v1;
  BRepTools::UVBounds(face, u0, u1, v0, v1);
  if (Precision::IsInfinite(u0) || Precision::IsInfinite(u1) || Precision::IsInfinite(v0)
      || Precision::IsInfinite(v1))
    fail(op, unsupported_geometry, "subdivision requires finite face bounds");
  auto spline = occ::down_cast<Geom_BSplineSurface>(support);
  if (!occ::down_cast<Geom_Plane>(support).IsNull())
    spline = GeomConvert::SurfaceToBSplineSurface(
      new Geom_RectangularTrimmedSurface(support, u0, u1, v0, v1));
  else if (spline.IsNull() || spline->IsUPeriodic() || spline->IsVPeriodic())
    fail(op, unsupported_geometry, "subdivision requires a plane or a nonperiodic B-spline");

  const int                  count = int(parameters.size());
  NCollection_Array1<double> us(1, alongU ? count + 2 : 2), vs(1, alongU ? 2 : count + 2);
  us.ChangeFirst() = u0;
  us.ChangeLast()  = u1;
  vs.ChangeFirst() = v0;
  vs.ChangeLast()  = v1;
  auto& joints     = alongU ? us : vs;
  for (int i = 0; i < count; ++i)
    joints(i + 2) = joints.First() + parameters[i] * (joints.Last() - joints.First());
  for (int i = 2; i <= joints.Upper(); ++i)
    if (joints(i) - joints(i - 1) < Precision::PConfusion())
      fail(op, invalid_input, "the cut parameters coincide within kernel resolution");

  // Segment without parametric snapping. Bound any remaining knot roundoff in model space.
  double uTol, vTol;
  spline->Resolution(tolerance, uTol, vTol);
  Handle(NCollection_HArray2<Handle(Geom_Surface)>) grid =
    new NCollection_HArray2<Handle(Geom_Surface)>(1, us.Upper() - 1, 1, vs.Upper() - 1);
  for (int i = 1; i < us.Upper(); ++i)
    for (int j = 1; j < vs.Upper(); ++j)
    {
      auto part = occ::down_cast<Geom_BSplineSurface>(spline->Copy());
      try
      {
        part->Segment(us(i), us(i + 1), vs(j), vs(j + 1), 0., 0.);
      }
      catch (const Standard_Failure&)
      {
        fail(op, no_solution, "a region could not be segmented into its own spline");
      }
      double a, b, c, d;
      part->Bounds(a, b, c, d);
      if (std::abs(a - us(i)) > uTol || std::abs(b - us(i + 1)) > uTol || std::abs(c - vs(j)) > vTol
          || std::abs(d - vs(j + 1)) > vTol)
        fail(op, no_solution, "a spline boundary moved beyond the requested spatial tolerance");
      grid->SetValue(i, j, part);
    }
  Handle(ShapeExtend_CompositeSurface) patches = new ShapeExtend_CompositeSurface;
  if (!patches->Init(grid, us, vs))
    fail(op, no_solution, "the segmented splines do not form a connected parameter grid");

  Handle(ShapeBuild_ReShape) context = new ShapeBuild_ReShape;
  ShapeFix_ComposeShell      compose;
  compose.Init(patches, location, face, tolerance);
  compose.SetContext(context);
  compose.SetMaxTolerance(tolerance);
  if (!compose.Perform() || compose.Status(ShapeExtend_FAIL))
    fail(op, no_solution, "could not split the selected face along its parameter lines");
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> pieces;
  TopExp::MapShapes(compose.Result(), TopAbs_FACE, pieces);
  if (size_t(pieces.Extent()) <= parameters.size())
    fail(op, no_solution, "one or more parameter lines did not divide the face");
  context->Replace(face, compose.Result());
  const auto result = context->Apply(copy.Shape());
  // The composer leaves the edges it splits without their same-range flag.
  if (result.IsNull() || !ShapeFix::SameParameter(result, false)
      || !BRepCheck_Analyzer(result).IsValid()
      || (owner.ShapeType() != TopAbs_FACE && result.ShapeType() != owner.ShapeType()))
    fail(op, no_solution, "subdividing the face did not produce a valid owner");
  for (TopExp_Explorer it(owner, TopAbs_FACE); it.More(); it.Next())
    if (history.tracks(it.Current()))
    {
      NCollection_List<TopoDS_Shape> successors;
      for (TopExp_Explorer part(context->Apply(copy.ModifiedShape(it.Current())), TopAbs_FACE);
           part.More();
           part.Next())
        successors.Append(part.Current());
      history.modified(it.Current(), successors);
    }
  return history.finish(store(kernel, result));
}
} // namespace

EvolutionData isoparamFamily(OcctKernel&             kernel,
                             uint32_t                body,
                             uint32_t                face,
                             bool                    alongU,
                             double                  centre,
                             int                     count,
                             IsoparamOutput          output,
                             double                  tolerance,
                             const std::vector<int>& hashes,
                             int                     bound,
                             double                  spacing)
{
  if (count < 1 || !std::isfinite(centre) || centre < 0. || centre > 1. || !std::isfinite(spacing)
      || spacing < 0. || !std::isfinite(tolerance) || tolerance <= 0. || bound <= 0
      || output < IsoparamOutput::Curves || output > IsoparamOutput::Subdivide)
    fail(op,
         invalid_input,
         "a positive count, valid normalized positions, output and tolerance are required");
  const double step      = spacing == 0. ? 1. / (1. + count) : spacing;
  const double halfWidth = .5 * (count - 1) * step;
  if (centre - halfWidth < 0. || centre + halfWidth > 1.
      || (output != IsoparamOutput::Curves
          && (centre - halfWidth <= 0. || centre + halfWidth >= 1.)))
    fail(op, invalid_input, "the family must lie inside the face parameter range");
  const auto&         owner  = get(kernel, body);
  const auto          member = subShapes(kernel, op, owner, {face}, TopAbs_FACE).front();
  std::vector<double> parameters;
  parameters.reserve(count);
  for (int i = 0; i < count; ++i)
    parameters.push_back(centre + (i - .5 * (count - 1)) * step);
  if (output == IsoparamOutput::Curves)
    return isoparam(kernel, face, alongU, parameters, tolerance);
  if (output == IsoparamOutput::Edges)
    return isoparamEdges(kernel, body, face, alongU, parameters, false, tolerance, hashes, bound);
  return subdivide(kernel, owner, member, alongU, parameters, tolerance, hashes, bound);
}
} // namespace BRepExt
