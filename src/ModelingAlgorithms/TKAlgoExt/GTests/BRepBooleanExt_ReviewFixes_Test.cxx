// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <gtest/gtest.h>

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <gp_Circ.hxx>

namespace
{
using namespace BRepExt;
using namespace BRepExtTest;

TEST(BRepBooleanExt, BoundaryCompletesCoincidentProjectionsToOppositeEdges)
{
  const auto face = BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), -5., 7., -3., 4.).Face();
  const auto target = store(session(), face);
  for (double end : {2., 3.})
  {
    std::vector<uint32_t> curves;
    // Test both a reversed duplicate and a partial overlap at a different height.
    for (const auto edge : {BRepBuilderAPI_MakeEdge(gp_Pnt(-2, 1, 2), gp_Pnt(2, 1, 2)).Edge(),
                            BRepBuilderAPI_MakeEdge(gp_Pnt(end, 1, 3), gp_Pnt(-2, 1, 3)).Edge()})
      curves.push_back(store(session(), BRepBuilderAPI_MakeWire(edge).Wire()));
    const auto out = imprintCurves(session(), target, curves, ImprintMethod::Normal, {}, false,
                                   false, ImprintCompletion::Boundary, {}, failureHashBound);
    const auto& result = get(session(), out.resultId);
    const auto trace = edgesWhere(result, [](const double* b) {
      return near(b[1], 1.) && near(b[4], 1.);
    });
    ASSERT_FALSE(trace.empty());
    double lo = 7., hi = -5., total = 0.;
    for (const auto& edge : trace)
    {
      for (TopExp_Explorer v(edge, TopAbs_VERTEX); v.More(); v.Next())
      {
        const double x = BRep_Tool::Pnt(TopoDS::Vertex(v.Current())).X();
        lo = std::min(lo, x);
        hi = std::max(hi, x);
      }
      total += length(edge);
    }
    EXPECT_NEAR(lo, -5., 1.e-6);
    EXPECT_NEAR(hi, 7., 1.e-6);
    EXPECT_NEAR(total, 12., 1.e-6);
    EXPECT_EQ(facesWhere(result, [](const double*) { return true; }).size(), 2u);
  }
}

TEST(BRepBooleanExt, ClosedProjectionNeedsNoBoundaryExtensionOnASolid)
{
  const auto target = store(session(), BRepPrimAPI_MakeBox(10., 10., 4.).Shape());
  const auto circle = BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2({5, 5, 5}, gp::DZ()), 2.)).Edge();
  const auto curve = store(session(), BRepBuilderAPI_MakeWire(circle).Wire());
  const auto out = imprintCurves(session(), target, {curve}, ImprintMethod::Normal, {}, false,
                                 false, ImprintCompletion::Boundary, {}, failureHashBound);
  const auto& result = get(session(), out.resultId);
  const auto faces = facesWhere(result, [](const double*) { return true; });
  ASSERT_EQ(faces.size(), 7u);
  EXPECT_TRUE(std::any_of(faces.begin(), faces.end(), [](const TopoDS_Face& face) {
    return std::abs(area(face) - 4. * M_PI) < 1.e-5;
  }));
}
} // namespace
