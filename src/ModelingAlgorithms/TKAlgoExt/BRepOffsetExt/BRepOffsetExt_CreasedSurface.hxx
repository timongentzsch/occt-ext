// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once

#include <Geom_BSplineSurface.hxx>
#include <TopoDS_Face.hxx>

namespace BRepExt
{
//! Join one-sided offsets across small tangent breaks in one spline direction. The result uses
//! the source parameters. A null handle leaves the original reconstruction available.
Standard_EXPORT occ::handle<Geom_BSplineSurface> offsetAcrossKnots(
  const TopoDS_Face&               face,
  const occ::handle<Geom_Surface>& basis,
  double                           distance,
  double                           tolerance);
} // namespace BRepExt
