// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Operations.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BSplCLib.hxx>
#include <Geom_BSplineCurve.hxx>
#include <TopoDS_Edge.hxx>
#include <NCollection_Array1.hxx>
#include <math_Gauss.hxx>
#include <math_Matrix.hxx>
#include <math_Vector.hxx>
#include <cmath>

namespace BRepExt
{
EvolutionData interpolateClosed(OcctKernel& kernel, const std::vector<double>& coordinates)
{
  const char* op = "interpolateClosed";
  if (coordinates.size() < 9 || coordinates.size() % 3 != 0)
    fail(op, invalid_input, "at least three points are required");
  for (double v : coordinates)
    if (!std::isfinite(v))
      fail(op, invalid_input, "points must be finite");
  const int           n = static_cast<int>(coordinates.size() / 3);
  std::vector<gp_Pnt> points;
  for (int i = 0; i < n; ++i)
    points.emplace_back(coordinates[3 * i], coordinates[3 * i + 1], coordinates[3 * i + 2]);
  NCollection_Array1<double> knots(1, n + 1);
  NCollection_Array1<int>    mults(1, n + 1);
  knots(1) = 0;
  mults.Init(1);
  for (int i = 0; i < n; ++i)
  {
    const double span = points[i].Distance(points[(i + 1) % n]);
    if (!std::isfinite(span) || span < 1e-12)
      fail(op, invalid_input, "successive points must be distinct");
    knots(i + 2) = knots(i + 1) + span;
    if (!std::isfinite(knots(i + 2)) || knots(i + 2) <= knots(i + 1))
      fail(op, invalid_input, "chord-length knots are not representable");
  }
  NCollection_Array1<double> flat(1, BSplCLib::KnotSequenceLength(mults, 3, true));
  BSplCLib::KnotSequence(knots, mults, 3, true, flat);
  math_Matrix matrix(1, n, 1, n, 0.0), basis(1, 1, 1, 4);
  for (int i = 1; i <= n; ++i)
  {
    int first;
    if (BSplCLib::EvalBsplineBasis(0, 4, flat, knots(i), first, basis) != 0)
      fail(op, no_solution, "periodic interpolation system is singular");
    for (int k = 0; k < 4; ++k)
      matrix(i, (first - 1 + k) % n + 1) += basis(1, k + 1);
  }
  math_Gauss solve(matrix, 1e-14);
  if (!solve.IsDone())
    fail(op, no_solution, "periodic interpolation system is singular");
  NCollection_Array1<gp_Pnt> poles(1, n);
  for (int axis = 1; axis <= 3; ++axis)
  {
    math_Vector right(1, n), solution(1, n);
    for (int i = 0; i < n; ++i)
      right(i + 1) = points[i].Coord(axis);
    solve.Solve(right, solution);
    for (int i = 0; i < n; ++i)
    {
      const double value = solution(i + 1);
      if (!std::isfinite(value))
        fail(op, no_solution, "interpolation poles are not finite");
      poles(i + 1).SetCoord(axis, value);
    }
  }
  Handle(Geom_BSplineCurve) curve = new Geom_BSplineCurve(poles, knots, mults, 3, true);
  for (int i = 0; i < n; ++i)
    if (curve->Value(knots(i + 1)).Distance(points[i]) > 1e-10 * (1 + knots(n + 1)))
      fail(op, no_solution, "periodic interpolation residual exceeds tolerance");
  return stored(kernel, BRepBuilderAPI_MakeEdge(curve).Edge());
}
} // namespace BRepExt
