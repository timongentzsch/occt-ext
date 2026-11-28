// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <GeomAlgoExt_ModelTolerance.hxx>
#include <BRepAlgoExt_Geometry.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <Approx_Curve3d.hxx>
#include <BSplCLib.hxx>
#include <math_Matrix.hxx>
#include <BRepAdaptor_CompCurve.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <Geom_BSplineCurve.hxx>
#include <NCollection_Array1.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Wire.hxx>
#include <cmath>

namespace BRepExt
{
namespace
{
Handle(Geom_BSplineCurve) fixedFit(const Handle(Adaptor3d_Curve)& source, int count, int degree)
{
  const bool periodic =
    source->Value(source->FirstParameter()).Distance(source->Value(source->LastParameter()))
    <= BRepExt::tolerance::exactLength;
  const int                  spans = periodic ? count : count - degree;
  NCollection_Array1<double> knots(1, spans + 1);
  NCollection_Array1<int>    mults(1, spans + 1);
  for (int i = 0; i <= spans; ++i)
  {
    knots(i + 1) = double(i) / spans;
    mults(i + 1) = !periodic && (i == 0 || i == spans) ? degree + 1 : 1;
  }
  NCollection_Array1<double> flat(1, BSplCLib::KnotSequenceLength(mults, degree, periodic));
  BSplCLib::KnotSequence(knots, mults, degree, periodic, flat);
  NCollection_Array1<double> sites(1, count);
  if (periodic)
  {
    const double shift = degree % 2 == 0 ? 0.5 : 0.0;
    for (int i = 0; i < count; ++i)
      sites(i + 1) = (i + shift) / count;
  }
  else
    BSplCLib::BuildSchoenbergPoints(degree, flat, sites);

  std::vector<std::vector<double>> matrix(count, std::vector<double>(count + 3));
  math_Matrix                      basis(1, 1, 1, degree + 1);
  for (int row = 0; row < count; ++row)
  {
    const double u = sites(row + 1);
    int          first;
    if (BSplCLib::EvalBsplineBasis(0, degree + 1, flat, u, first, basis) != 0)
      fail("rebuildCurve", no_solution, "spline collocation is singular");
    // The extended knots of a periodic spline wrap the last basis functions onto its first poles.
    for (int k = 0; k <= degree; ++k)
      matrix[row][(first - 1 + k) % count] = basis(1, k + 1);
    const gp_Pnt p = source->Value(source->FirstParameter()
                                   + u * (source->LastParameter() - source->FirstParameter()));
    for (int axis = 0; axis < 3; ++axis)
      matrix[row][count + axis] = p.Coord(axis + 1);
  }
  if (!solveForThree(matrix, count))
    fail("rebuildCurve", no_solution, "spline collocation is singular");
  NCollection_Array1<gp_Pnt> poles(1, count);
  for (int i = 0; i < count; ++i)
    poles(i + 1) = gp_Pnt(matrix[i][count], matrix[i][count + 1], matrix[i][count + 2]);
  return new Geom_BSplineCurve(poles, knots, mults, degree, periodic);
}
} // namespace

EvolutionData rebuildCurve(OcctKernel&  kernel,
                           uint32_t     wireId,
                           CurveRebuild mode,
                           double       tolerance,
                           bool         keepCorners,
                           int          degree,
                           int          count)
{
  const char* op    = "rebuildCurve";
  const auto& shape = get(kernel, wireId);
  if (shape.ShapeType() != TopAbs_WIRE || mode < CurveRebuild::Tolerance
      || mode > CurveRebuild::Count || !std::isfinite(tolerance) || tolerance <= 0 || degree < 1
      || degree > 9 || count <= degree || count > 256)
    fail(op,
         invalid_input,
         "rebuild requires a wire, positive tolerance, degree 1-9 and degree+1 "
         "to 256 points");
  std::vector<TopoDS_Wire> pieces;
  if (mode == CurveRebuild::Tolerance && keepCorners)
    for (BRepTools_WireExplorer it(TopoDS::Wire(shape)); it.More(); it.Next())
      pieces.push_back(BRepBuilderAPI_MakeWire(it.Current()).Wire());
  else
    pieces.push_back(TopoDS::Wire(shape));
  BRepBuilderAPI_MakeWire output;
  for (const auto& wire : pieces)
  {
    Handle(Adaptor3d_Curve)   curve = new BRepAdaptor_CompCurve(wire, true);
    Handle(Geom_BSplineCurve) spline;
    if (mode == CurveRebuild::Tolerance)
    {
      Approx_Curve3d fit(curve, tolerance, GeomAbs_C1, 256, degree);
      if (!fit.IsDone() || fit.MaxError() > tolerance)
        fail(op, no_solution, "refit could not meet the requested tolerance");
      spline = fit.Curve();
    }
    else
      spline = fixedFit(curve, count, degree);
    output.Add(BRepBuilderAPI_MakeEdge(spline).Edge());
  }
  if (!output.IsDone() || !BRepCheck_Analyzer(output.Wire()).IsValid())
    fail(op, no_solution, "rebuild produced an invalid wire");
  return stored(kernel, output.Wire());
}
} // namespace BRepExt
