// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#pragma once

#include <GeomAdaptor_Curve.hxx>
#include <ShapeAnalysis_Curve.hxx>

namespace BRepExt::surfacing
{
inline bool isNormalSection(const occ::handle<Geom_Curve>& section,
                            const gp_Dir&                  ruling,
                            double                         tolerance)
{
  const auto type   = GeomAdaptor_Curve(section).GetType();
  auto       normal = ruling.XYZ();
  return type != GeomAbs_OffsetCurve && type != GeomAbs_OtherCurve
         && ShapeAnalysis_Curve::IsPlanar(section, normal, tolerance);
}
} // namespace BRepExt::surfacing
