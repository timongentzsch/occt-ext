// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepSurfaceExt_Tools.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <algorithm>
#include <cmath>

namespace BRepExt
{
namespace
{
void splitSpans(Geom_BSplineSurface& surface, bool u, SurfaceSubdivision rule)
{
  const auto& knots    = u ? surface.UKnots() : surface.VKnots();
  int         first    = u ? surface.FirstUKnotIndex() : surface.FirstVKnotIndex();
  int         last     = u ? surface.LastUKnotIndex() : surface.LastVKnotIndex();
  const int   oldCount = knots.Length();
  if (rule == SurfaceSubdivision::Increment)
  {
    int widest = first;
    for (int i = first + 1; i < last; ++i)
      if (knots(i + 1) - knots(i) > knots(widest + 1) - knots(widest))
        widest = i;
    first = widest;
    last  = widest + 1;
  }
  NCollection_Array1<double> midpoints(1, last - first);
  NCollection_Array1<int>    multiplicities(1, last - first);
  multiplicities.Init(1);
  for (int i = first; i < last; ++i)
    midpoints(i - first + 1) = .5 * knots(i) + .5 * knots(i + 1);
  if (u)
    surface.InsertUKnots(midpoints, multiplicities, 0., false);
  else
    surface.InsertVKnots(midpoints, multiplicities, 0., false);
  if ((u ? surface.NbUKnots() : surface.NbVKnots()) != oldCount + midpoints.Length())
    fail("subdivideSurface", no_solution, "a knot interval is too narrow to bisect");
}
} // namespace

EvolutionData subdivideSurface(OcctKernel&        kernel,
                               uint32_t           id,
                               SurfaceSubdivision rule,
                               double             tolerance)
{
  const char* op = "subdivideSurface";
  if ((rule != SurfaceSubdivision::Increment && rule != SurfaceSubdivision::Double)
      || !std::isfinite(tolerance) || tolerance <= 0.)
    fail(op, invalid_input, "a subdivision rule and a positive finite tolerance are required");
  const auto face   = surfacing::faceOf(kernel, op, id);
  const auto spline = surfacing::editable(op, face, false);
  const auto degree = [rule](int current) {
    return rule == SurfaceSubdivision::Double ? 2 * current : current + 1;
  };
  const int u = degree(spline->UDegree()), v = degree(spline->VDegree());
  if (std::max(u, v) > Geom_BSplineSurface::MaxDegree())
    fail(op, unsupported_geometry, "the subdivided degree exceeds the kernel maximum");
  spline->IncreaseDegree(u, v);
  splitSpans(*spline, true, rule);
  splitSpans(*spline, false, rule);
  return stored(kernel, surfacing::makeFace(op, spline, tolerance, face.Orientation()));
}
} // namespace BRepExt
