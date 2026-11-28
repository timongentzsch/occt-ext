// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once

#include <TopoDS_Solid.hxx>
#include <gp_Vec.hxx>

namespace BRepExt
{
//! The volume occupied by a bounded solid moving along the given vector, including both ends.
//! Faces may lie on planes, circular cylinders, cones and spheres and may have inner wires.
//! Planar spline carriers and ring tori moving along or perpendicular to their axis are supported.
//! Straight prisms can extend along their original extrusion direction, including skew prisms
//! with curved profiles and holes.
//! A zero displacement returns the input solid. Throws BRepExt::Failure on a failed construction.
Standard_EXPORT TopoDS_Solid sweepTranslation(const TopoDS_Solid& solid,
                                              const gp_Vec&       displacement);
} // namespace BRepExt
