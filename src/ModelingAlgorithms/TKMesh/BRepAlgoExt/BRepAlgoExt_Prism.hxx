// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once
#include <Standard_Macro.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Vec.hxx>
#include <vector>

class BRepAdaptor_Surface;
class gp_Dir;

namespace BRepExt
{
//! Whether the carrier of a plane, cylinder or linear extrusion is invariant under translation
//! along the direction, within the given angular tolerance.
Standard_EXPORT bool isPrismWall(const BRepAdaptor_Surface& surface,
                                 const gp_Dir&              direction,
                                 double                     angularTolerance);

// A sufficient, conservative cap-collapse test for a right prism. Only used
// after native construction failed; it cannot change a successful native blend.
Standard_EXPORT bool blendConsumesPrismCap(const TopoDS_Shape&,
                                           const std::vector<TopoDS_Shape>&,
                                           double);
Standard_EXPORT bool blendExceedsConvexRadius(const TopoDS_Shape&,
                                              const std::vector<TopoDS_Shape>&,
                                              double,
                                              const std::vector<TopoDS_Shape>* supports = nullptr);
// The way into `face` from the place `t` of its edge, across the edge and along the surface.
Standard_EXPORT bool supportInward(const TopoDS_Face& face,
                                   const TopoDS_Edge& edge,
                                   double             t,
                                   const gp_Vec&      tangent,
                                   gp_Vec&            inward);
} // namespace BRepExt
