// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once

#include <BRepOffsetExt_Parts.hxx>
#include <optional>

namespace BRepExt
{
// Native images can be followed through a second operation before face hashes are published.
struct ThickenedSide
{
  TopoDS_Shape           shape;
  Lineage                retained;
  std::optional<Lineage> offset;
};

ThickenedSide thickenSide(OcctKernel&,
                          uint32_t sheet,
                          double   distance,
                          double   tolerance,
                          OffsetJoin);
} // namespace BRepExt
