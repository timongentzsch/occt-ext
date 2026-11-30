// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once

#include <BRepPatchExt_Fairness.hxx>
#include <BRepPatchExt_Fill.hxx>
#include <BRepTopAdaptor_FClass2d.hxx>
#include <NCollection_KDTree.hxx>
#include <ShapeAnalysis_Surface.hxx>
#include <gp_Pln.hxx>

namespace BRepExt::fairness
{
struct Cell
{
  gp_Pnt p;
  gp_Vec n;
  double area = 0, mean = 0;
};

struct EdgeSamples
{
  std::vector<double> parameters;
  std::vector<gp_Pnt> points;
};

EdgeSamples sample(const TopoDS_Edge& edge, int intervals);

struct Grid
{
  Grid(const TopoDS_Face& f, int density);
  int                                neighbor(int i, int direction) const;
  gp_Pnt2d                           uv(int i) const;
  gp_Pnt2d                           foot(const gp_Pnt& p) const;
  double                             distance(const gp_Pnt& p) const;
  const TopoDS_Face&                 face;
  occ::handle<Geom_Surface>          surface;
  occ::handle<ShapeAnalysis_Surface> project;
  BRepTopAdaptor_FClass2d            trim;
  int                                n;
  bool                               wrapU, wrapV;
  double                             u0, v0, du, dv, area = 0, rms = 0;
  std::vector<Cell>                  cells;
  std::vector<gp_Pnt>                rim;
  NCollection_KDTree<gp_Pnt, 3>      seeds, boundary;
  std::vector<int>                   seedCells;
};

using patch_fill::Frame;
Frame rimFrame(const TopoDS_Face& face);
int   stripeCount(const Grid&, const Frame&);
void  fields(const Grid& grid, const Frame& frame, FillFairness& out);
void  sections(const Grid&            grid,
               const Frame&           frame,
               const FairnessRequest& request,
               FillFairness&          out);
void  boundaryReadings(const Grid&            grid,
                       const Frame&           frame,
                       const FairnessRequest& request,
                       FillFairness&          out);
void  symmetry(const Grid& grid, const FairnessRequest& request, FillFairness& out);
} // namespace BRepExt::fairness
