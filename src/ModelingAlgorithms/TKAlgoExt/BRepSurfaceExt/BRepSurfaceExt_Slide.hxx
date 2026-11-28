// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once

#include <BRepToolsExt_Operations.hxx>
#include <gp_Ax2.hxx>

namespace BRepExt
{
enum class PoleDirection
{
  PositiveU,
  NegativeU,
  PositiveV,
  NegativeV,
  Normal
};
enum class PoleScope
{
  None,
  All,
  Selected
};
enum class PoleMirror
{
  None,
  X,
  Y,
  Z
};

//! Signed model-space distance along the original control hull or its Greville normal.
//! Proportional moves use the last selected pole and separable linear radii in pole intervals.
//! The mirror axis is the reflection plane's normal in the supplied construction frame.
struct SurfacePoleSlide
{
  PoleDirection direction     = PoleDirection::PositiveU;
  double        distance      = 0.;
  PoleScope     scope         = PoleScope::None;
  double        linearRadiusU = 0., linearRadiusV = 0.;
  PoleMirror    mirror = PoleMirror::None;
  gp_Ax2        constructionPlane;
};
} // namespace BRepExt
