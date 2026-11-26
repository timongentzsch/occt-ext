// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepOffsetExt_CreasedSurface.hxx>

#include <BRepTools.hxx>
#include <GeomAlgoExt_Cancel.hxx>
#include <GeomConvert_ApproxSurface.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Precision.hxx>

#include <algorithm>
#include <cmath>
#include <vector>

namespace BRepExt
{
namespace
{
using Spline = occ::handle<Geom_BSplineSurface>;

//! Include every full-multiplicity knot, including those just outside a trim that may extend.
std::vector<double> splitParameters(const Spline& spline, bool inU)
{
  const auto&         knots  = inU ? spline->UKnots() : spline->VKnots();
  const auto&         mults  = inU ? spline->UMultiplicities() : spline->VMultiplicities();
  const int           degree = inU ? spline->UDegree() : spline->VDegree();
  const int           first  = inU ? spline->FirstUKnotIndex() : spline->FirstVKnotIndex();
  const int           last   = inU ? spline->LastUKnotIndex() : spline->LastVKnotIndex();
  std::vector<double> parameters{knots(first)};
  for (int i = first + 1; i < last; ++i)
    if (mults(i) == degree)
      parameters.push_back(knots(i));
  parameters.push_back(knots(last));
  return parameters;
}

//! Strips run in U. Once they agree in degree and V basis, their shared rows can be compared
//! coefficient by coefficient. The convex hull bounds the gap along the entire seam.
Spline joinStrips(std::vector<Spline>& strips, double distance, double tolerance, double fitError)
{
  int du = 0, dv = 0;
  for (const auto& strip : strips)
  {
    du = std::max(du, strip->UDegree());
    dv = std::max(dv, strip->VDegree());
  }
  for (const auto& strip : strips)
    strip->IncreaseDegree(du, dv);
  const auto& first = strips.front();
  for (size_t i = 1; i < strips.size(); ++i)
    first->InsertVKnots(strips[i]->VKnots(), strips[i]->VMultiplicities(), 0.0, false);
  int       nu = first->NbUPoles(), nk = first->NbUKnots();
  const int nv = first->NbVPoles();
  for (size_t i = 1; i < strips.size(); ++i)
  {
    const auto& strip = strips[i];
    strip->InsertVKnots(first->VKnots(), first->VMultiplicities(), 0.0, false);
    if (strip->NbVPoles() != nv || strip->NbVKnots() != first->NbVKnots())
      return {};
    for (int j = 1; j <= first->NbVKnots(); ++j)
      if (strip->VKnot(j) != first->VKnot(j) || strip->VMultiplicity(j) != first->VMultiplicity(j))
        return {};
    nu += strip->NbUPoles() - 1;
    nk += strip->NbUKnots() - 1;
  }
  NCollection_Array2<gp_Pnt> poles(1, nu, 1, nv);
  NCollection_Array1<double> knots(1, nk);
  NCollection_Array1<int>    mults(1, nk);
  int                        row = 1, knot = 1;
  double                     gap = 0.0;
  for (const auto& strip : strips)
  {
    if (strip != first)
      for (int j = 1; j <= nv; ++j)
      {
        const gp_Pnt& incoming = strip->Pole(1, j);
        gap                    = std::max(gap, poles(row, j).Distance(incoming));
        poles(row, j).ChangeCoord() += (incoming.XYZ() - poles(row, j).XYZ()) * 0.5;
      }
    for (int i = strip == first ? 1 : 2; i <= strip->NbUPoles(); ++i)
      for (int j = 1; j <= nv; ++j)
        poles(row + i - 1, j) = strip->Pole(i, j);
    for (int i = strip == first ? 1 : 2; i <= strip->NbUKnots(); ++i)
    {
      knots(knot + i - 1) = strip->UKnot(i);
      mults(knot + i - 1) =
        i == strip->NbUKnots() && strip != strips.back() ? du : strip->UMultiplicity(i);
    }
    row += strip->NbUPoles() - 1;
    knot += strip->NbUKnots() - 1;
  }
  // For one-sided unit normals separated by a chord g on a radius r, the chord midpoint
  // is g²/(4r) off either tangent plane. Include the approximation on both end rows.
  const double chord = gap + 2.0 * fitError;
  if (chord * chord > 4.0 * std::abs(distance) * (tolerance - 2.0 * fitError))
    return {};
  return new Geom_BSplineSurface(poles,
                                 knots,
                                 first->VKnots(),
                                 mults,
                                 first->VMultiplicities(),
                                 du,
                                 dv);
}
} // namespace

occ::handle<Geom_BSplineSurface> offsetAcrossKnots(const TopoDS_Face&               face,
                                                   const occ::handle<Geom_Surface>& basis,
                                                   double                           distance,
                                                   double                           tolerance)
{
  auto carrier = basis;
  while (const auto trim = occ::down_cast<Geom_RectangularTrimmedSurface>(carrier))
    carrier = trim->BasisSurface();
  const auto source = occ::down_cast<Geom_BSplineSurface>(carrier);
  if (source.IsNull() || source->IsUPeriodic() || source->IsVPeriodic())
    return {};
  const auto u = splitParameters(source, true), v = splitParameters(source, false);
  if ((u.size() == 2) == (v.size() == 2))
    return {};
  const bool  acrossV = v.size() > 2;
  const auto& breaks  = acrossV ? v : u;
  double      u0, u1, v0, v1;
  BRepTools::UVBounds(face, u0, u1, v0, v1);
  const double lo = acrossV ? std::max(u0, u.front()) : std::max(v0, v.front());
  const double hi = acrossV ? std::min(u1, u.back()) : std::min(v1, v.back());
  if (!(lo < hi))
    return {};
  std::vector<Spline> strips;
  const double        fitError = 0.001 * tolerance;
  for (size_t i = 1; i < breaks.size(); ++i)
  {
    checkCancelled("offsetFaces");
    const auto piece = occ::down_cast<Geom_BSplineSurface>(source->Copy());
    if (acrossV)
      piece->Segment(lo, hi, breaks[i - 1], breaks[i]);
    else
      piece->Segment(breaks[i - 1], breaks[i], lo, hi);
    const occ::handle<Geom_OffsetSurface> side = new Geom_OffsetSurface(piece, distance, true);
    GeomConvert_ApproxSurface fit(side, fitError, GeomAbs_C0, GeomAbs_C0, 9, 9, 1000, 0);
    if (!fit.IsDone() || !fit.HasResult() || !(fit.MaxError() <= fitError))
      return {};
    const auto strip = fit.Surface();
    if (strip->IsURational() || strip->IsVRational())
      return {};
    if (acrossV)
      strip->ExchangeUV();
    strips.push_back(strip);
  }
  auto joined = joinStrips(strips, distance, tolerance, fitError);
  if (acrossV && !joined.IsNull())
    joined->ExchangeUV();
  return joined;
}
} // namespace BRepExt
