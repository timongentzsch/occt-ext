// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once

#include <BRepTools_History.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Vec.hxx>

namespace BRepExt
{
//! Extrude a planar face bounded by one wire of straight or circular edges along its normal.
//! The vector sets the pull direction and length. A positive angle in radians narrows the
//! section along the oriented face normal. On success, history maps the profile, edges and
//! vertices to the stationary cap, the generated cap and the walls.
Standard_EXPORT TopoDS_Shape draftExtrude(const TopoDS_Shape&             profile,
                                          const gp_Vec&                   vector,
                                          double                          angle,
                                          occ::handle<BRepTools_History>& history);
} // namespace BRepExt
