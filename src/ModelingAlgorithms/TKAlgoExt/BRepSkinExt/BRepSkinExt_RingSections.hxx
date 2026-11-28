// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#pragma once

#include <Geom_BSplineCurve.hxx>
#include <optional>
#include <vector>

namespace BRepExt
{
struct RingSections
{
  std::vector<occ::handle<Geom_BSplineCurve>> profiles;
  std::vector<double>                         places;
};

//! Parametrize smooth closed rings in parallel planes by three corresponding landmarks.
//! Each ring comes in its own parameter (a conic as the conic, by its angle), in which the
//! correspondence between the landmarks runs.
//! The returned polynomial profiles share one knot vector and the original seam closes exactly.
//! An empty result leaves circular, degenerate and unresolved families to compatible wires.
std::optional<RingSections> matchRingSections(const std::vector<occ::handle<Geom_Curve>>& curves,
                                              const std::vector<gp_XYZ>&                  centres,
                                              double tolerance);
} // namespace BRepExt
