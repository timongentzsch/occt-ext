// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once

#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>

namespace GeomAlgoExt
{
//! The exact tensor sum of two polynomial section curves with a common origin.
inline occ::handle<Geom_BSplineSurface> translationSurface(const Geom_BSplineCurve& along,
                                                           const Geom_BSplineCurve& across,
                                                           const gp_Pnt&            origin)
{
  NCollection_Array2<gp_Pnt> poles(1, along.NbPoles(), 1, across.NbPoles());
  for (int i = 1; i <= along.NbPoles(); ++i)
    for (int j = 1; j <= across.NbPoles(); ++j)
      poles(i, j) = gp_Pnt(along.Pole(i).XYZ() + across.Pole(j).XYZ() - origin.XYZ());
  return new Geom_BSplineSurface(poles,
                                 along.Knots(),
                                 across.Knots(),
                                 along.Multiplicities(),
                                 across.Multiplicities(),
                                 along.Degree(),
                                 across.Degree());
}
} // namespace GeomAlgoExt
