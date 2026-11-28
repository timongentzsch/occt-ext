// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once

#include <TopoDS_Shape.hxx>
#include <gp_Pln.hxx>
#include <vector>

namespace BRepExt
{
class FaceHistory;

//! Draft checked faces of a shape before registering the result in a host session.
TopoDS_Shape draftShapeFaces(const TopoDS_Shape&              shape,
                             const std::vector<TopoDS_Shape>& faces,
                             double                           angle,
                             const gp_Dir&                    pull,
                             const gp_Pln&                    neutral,
                             FaceHistory&                     history);
} // namespace BRepExt
