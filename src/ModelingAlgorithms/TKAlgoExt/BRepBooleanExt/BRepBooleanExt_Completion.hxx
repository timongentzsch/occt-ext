// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once

#include <NCollection_List.hxx>
#include <TopoDS_Shape.hxx>

#include <vector>

namespace BRepExt
{
//! Internal to completeEdges and imprintBodies: the edges that carry the loose ends of `edges`
//! of `shape` on across their faces to the first edge they meet, one for each loose end.
//! `fuzzy` is set to what a split of `shape` along them needs. Failures carry `op`.
NCollection_List<TopoDS_Shape> completionRuns(const char*                      op,
                                              const TopoDS_Shape&              shape,
                                              const std::vector<TopoDS_Shape>& edges,
                                              double                           tolerance,
                                              double&                          fuzzy);
} // namespace BRepExt
