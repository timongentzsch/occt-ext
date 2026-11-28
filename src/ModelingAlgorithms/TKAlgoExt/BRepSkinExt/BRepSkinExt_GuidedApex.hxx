// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once
#include <Geom_BSplineCurve.hxx>
#include <TopoDS_Wire.hxx>
#include <vector>

class BRepBuilderAPI_Sewing;

namespace BRepExt
{
//! Add the ruled walls of a simple polygon whose sections translate and scale to an apex.
//! The guide curves are private copies and may be reparametrized and oriented.
void addGuidedApex(BRepBuilderAPI_Sewing&                             sewing,
                   const TopoDS_Wire&                                 polygon,
                   const gp_Pnt&                                      apex,
                   const std::vector<occ::handle<Geom_BSplineCurve>>& guides,
                   bool                                               capBase,
                   double                                             tolerance);
} // namespace BRepExt
