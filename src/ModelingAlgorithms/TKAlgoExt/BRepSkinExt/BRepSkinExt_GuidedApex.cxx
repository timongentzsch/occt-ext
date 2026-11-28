// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepSkinExt_GuidedApex.hxx>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Tool.hxx>
#include <BSplCLib.hxx>
#include <GeomAlgoExt_Cancel.hxx>
#include <GeomAlgoExt_CubicThrough.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <GeomFill.hxx>
#include <TopoDS.hxx>
#include <gp_Pln.hxx>
#include <cmath>

namespace BRepExt
{
void addGuidedApex(BRepBuilderAPI_Sewing&                             sewing,
                   const TopoDS_Wire&                                 polygon,
                   const gp_Pnt&                                      apex,
                   const std::vector<occ::handle<Geom_BSplineCurve>>& guides,
                   bool                                               capBase,
                   double                                             tolerance)
{
  constexpr char op[] = "skinGordon";
  if (!BRep_Tool::IsClosed(polygon))
    fail(op, invalid_input, "a guided apex needs a closed polygonal base");
  BRepBuilderAPI_MakeFace cap(TopoDS::Wire(BRepBuilderAPI_Copy(polygon).Shape()), true);
  if (!cap.IsDone() || !BRepCheck_Analyzer(cap.Face()).IsValid())
    fail(op, invalid_input, "the guided apex base must be one simple planar polygon");

  std::vector<gp_Pnt> corners;
  for (BRepTools_WireExplorer it(polygon); it.More(); it.Next())
  {
    if (BRepAdaptor_Curve(it.Current()).GetType() != GeomAbs_Line)
      fail(op, unsupported_geometry, "the guided apex base has a curved edge");
    corners.push_back(BRep_Tool::Pnt(it.CurrentVertex()));
  }
  if (corners.size() < 3 || guides.size() != corners.size())
    fail(op, invalid_input, "the guided apex needs one guide per polygon corner");
  const gp_Pnt base   = corners.front();
  auto         normal = BRepAdaptor_Surface(cap.Face(), false).Plane().Axis().Direction();
  const double height = gp_Vec(base, apex).Dot(normal);
  if (std::abs(height) <= tolerance)
    fail(op, invalid_input, "the apex lies in the base plane");
  if (height < 0.)
    normal.Reverse();

  // Each guide must run from a unique corner to the tip. Match by position so the
  // caller may reverse the base, reverse any guide, or supply guides in any order.
  std::vector<occ::handle<Geom_BSplineCurve>> ordered(corners.size());
  for (const auto& guide : guides)
  {
    if (guide->IsRational())
      fail(op, unsupported_geometry, "a guided apex requires polynomial guides");
    if (guide->StartPoint().Distance(apex) <= tolerance)
      guide->Reverse();
    if (guide->EndPoint().Distance(apex) > tolerance)
      fail(op, invalid_input, "a guide does not end at the apex");
    size_t corner = corners.size();
    for (size_t i = 0; i < corners.size(); ++i)
      if (guide->StartPoint().Distance(corners[i]) <= tolerance)
      {
        if (corner != corners.size())
          fail(op, invalid_input, "a guide endpoint matches more than one corner");
        corner = i;
      }
    if (corner == corners.size() || !ordered[corner].IsNull())
      fail(op, invalid_input, "each guide must start at a different polygon corner");
    guide->Segment(guide->FirstParameter(), guide->LastParameter());
    auto knots = guide->Knots();
    BSplCLib::Reparametrize(0., 1., knots);
    guide->SetKnots(knots);
    ordered[corner] = guide;
  }
  GeomAlgoExt::unify(ordered);
  const auto& first = ordered.front();
  for (const auto& guide : ordered)
  {
    if (guide->NbPoles() != first->NbPoles() || guide->NbKnots() != first->NbKnots())
      fail(op, no_solution, "the guides have incompatible spline bases");
    for (int k = 1; k <= first->NbKnots(); ++k)
      if (guide->Knot(k) != first->Knot(k) || guide->Multiplicity(k) != first->Multiplicity(k))
        fail(op, no_solution, "the guides have incompatible spline bases");
  }

  size_t far = 1;
  for (size_t i = 2; i < corners.size(); ++i)
    if (base.SquareDistance(corners[i]) > base.SquareDistance(corners[far]))
      far = i;
  const gp_Vec chord(base, corners[far]);
  if (chord.Magnitude() <= tolerance)
    fail(op, invalid_input, "the guided apex base is too small to resolve");

  // In a common polynomial B-spline basis, section corners share the same basis
  // weights. Positive scale poles keep every section simple up to the tip. Strictly
  // increasing height poles give disjoint section planes. Moving any guide pole by
  // at most tolerance bounds the entire guide displacement by the same tolerance.
  double lastHeight = 0.;
  for (int j = 1; j <= first->NbPoles(); ++j)
  {
    checkCancelled(op);
    const bool   end    = j == first->NbPoles();
    const gp_Pnt anchor = j == 1 ? base : end ? apex : first->Pole(j);
    const double z      = gp_Vec(base, anchor).Dot(normal);
    const double scale =
      j == 1 ? 1.
      : end  ? 0.
             : gp_Vec(anchor, ordered[far]->Pole(j)).Dot(chord) / chord.SquareMagnitude();
    if (!std::isfinite(z) || !std::isfinite(scale) || (j > 1 && z <= lastHeight)
        || (!end && scale <= 0.))
      fail(op,
           unsupported_geometry,
           "the guided sections cannot be certified to progress to the apex");
    for (size_t i = 0; i < corners.size(); ++i)
    {
      const auto pole = anchor.Translated(gp_Vec(base, corners[i]) * scale);
      if (ordered[i]->Pole(j).Distance(pole) > tolerance)
        fail(op,
             unsupported_geometry,
             "the guides do not bound translated and scaled copies of the base");
      ordered[i]->SetPole(j, pole);
    }
    lastHeight = z;
  }
  for (size_t i = 0; i < ordered.size(); ++i)
  {
    const auto side = GeomFill::Surface(ordered[i], ordered[(i + 1) % ordered.size()]);
    if (side.IsNull())
      fail(op, no_solution, "a ruled wall could not be constructed between the guides");
    BRepBuilderAPI_MakeFace face(side, Precision::Confusion());
    if (!face.IsDone())
      fail(op, no_solution, "a ruled apex wall could not be made into a face");
    sewing.Add(face.Face());
  }
  if (capBase)
    sewing.Add(cap.Face());
}
} // namespace BRepExt
