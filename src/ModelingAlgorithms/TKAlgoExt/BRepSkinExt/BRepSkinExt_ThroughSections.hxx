// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#pragma once

#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <vector>

namespace BRepExt
{
//! The shape construction shared by loft operations, before publication in a host store.
TopoDS_Shape throughWires(const std::vector<TopoDS_Wire>& wires,
                          const TopoDS_Vertex&            startVertex,
                          const TopoDS_Vertex&            endVertex,
                          bool                            solid,
                          bool                            ruled,
                          bool                            requireLoop = false);
} // namespace BRepExt
