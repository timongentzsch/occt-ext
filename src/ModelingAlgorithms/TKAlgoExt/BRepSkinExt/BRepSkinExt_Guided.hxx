// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once

#include <TopoDS_Face.hxx>
#include <cstdint>
#include <vector>

class OcctKernel;

namespace BRepExt
{
//! Keep profiles whole. Optionally clip guides to the outer profiles before fitting.
TopoDS_Face guidedFace(OcctKernel&                  kernel,
                       const std::vector<uint32_t>& profiles,
                       const std::vector<uint32_t>& guides,
                       double                       tolerance,
                       bool                         trimGuides);
} // namespace BRepExt
