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

#include <TopExp.hxx>
#include <gp_Cylinder.hxx>

namespace
{
using namespace BRepExt;
using namespace BRepExtTest;

TEST(BRepBooleanExt, BoundaryCompletesCoincidentProjectionsToOppositeEdges)
{
  const auto face   = BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), -5., 7., -3., 4.).Face();
  const auto target = store(session(), face);
  for (double end : {2., 3.})
  {
    std::vector<uint32_t> curves;
    // Test both a reversed duplicate and a partial overlap at a different height.
    for (const auto edge : {BRepBuilderAPI_MakeEdge(gp_Pnt(-2, 1, 2), gp_Pnt(2, 1, 2)).Edge(),
                            BRepBuilderAPI_MakeEdge(gp_Pnt(end, 1, 3), gp_Pnt(-2, 1, 3)).Edge()})
      curves.push_back(store(session(), BRepBuilderAPI_MakeWire(edge).Wire()));
    const auto  out    = imprintCurves(session(),
                                       target,
                                       curves,
                                       ImprintMethod::Normal,
                                       {},
                                       false,
                                       false,
                                       ImprintCompletion::Boundary,
                                       {},
                                       failureHashBound);
    const auto& result = get(session(), out.resultId);
    const auto  trace =
      edgesWhere(result, [](const double* b) { return near(b[1], 1.) && near(b[4], 1.); });
    ASSERT_FALSE(trace.empty());
    double lo = 7., hi = -5., total = 0.;
    for (const auto& edge : trace)
    {
      for (TopExp_Explorer v(edge, TopAbs_VERTEX); v.More(); v.Next())
      {
        const double x = BRep_Tool::Pnt(TopoDS::Vertex(v.Current())).X();
        lo             = std::min(lo, x);
        hi             = std::max(hi, x);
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
  const auto  target = store(session(), BRepPrimAPI_MakeBox(10., 10., 4.).Shape());
  const auto  circle = BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2({5, 5, 5}, gp::DZ()), 2.)).Edge();
  const auto  curve  = store(session(), BRepBuilderAPI_MakeWire(circle).Wire());
  const auto  out    = imprintCurves(session(),
                                     target,
                                     {curve},
                                     ImprintMethod::Normal,
                                     {},
                                     false,
                                     false,
                                     ImprintCompletion::Boundary,
                                     {},
                                     failureHashBound);
  const auto& result = get(session(), out.resultId);
  const auto  faces  = facesWhere(result, [](const double*) { return true; });
  ASSERT_EQ(faces.size(), 7u);
  EXPECT_TRUE(std::any_of(faces.begin(), faces.end(), [](const TopoDS_Face& face) {
    return std::abs(area(face) - 4. * M_PI) < 1.e-5;
  }));
}

TEST(BRepBooleanExt, BodyImprintRefusesExistingBoundaries)
{
  BRepPrimAPI_MakeBox box(8., 6., 4.);
  const auto          target   = store(session(), box.BottomFace());
  const auto          adjacent = store(session(), box.FrontFace());
  // This independent face splits an existing boundary into three edges without adding a mark.
  const gp_Pln wall(gp_Ax3(gp::Origin(), -gp::DY(), gp::DX()));
  const auto   partial = store(session(), BRepBuilderAPI_MakeFace(wall, 2., 5., 0., 3.).Face());
  for (auto tool : {adjacent, partial})
    for (auto mode : {ImprintCompletion::None, ImprintCompletion::Extend})
    {
      try
      {
        imprintBodies(session(), target, tool, mode, false, mode, 1.e-6, {}, failureHashBound);
        ADD_FAILURE() << "the section only follows an existing boundary";
      }
      catch (const Failure& failure)
      {
        EXPECT_EQ(failure.reason, no_solution);
      }
    }
}

TEST(BRepBooleanExt, BodyImprintRequiresANewMarkOnEachRequestedBody)
{
  const auto target =
    store(session(), BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), -5., 5., -4., 4.).Face());
  const gp_Pln wall(gp_Ax3(gp::Origin(), -gp::DY(), gp::DX()));
  const auto   tool    = store(session(), BRepBuilderAPI_MakeFace(wall, -2., 3., 0., 4.).Face());
  const auto   imprint = [&](bool both) {
    return imprintBodies(session(),
                         target,
                         tool,
                         ImprintCompletion::None,
                         both,
                         ImprintCompletion::None,
                         1.e-6,
                         {},
                         failureHashBound);
  };
  const auto& sheet = get(session(), imprint(false).target.resultId);
  const auto  mark  = edgesWhere(sheet, [](const double* b) {
    return near(b[0], -2.) && near(b[3], 3.) && near(b[1], 0.) && near(b[4], 0.);
  });
  ASSERT_EQ(mark.size(), 1u);
  EXPECT_NEAR(length(mark.front()), 5., 1.e-7);
  const auto count = storedShapeCount();
  try
  {
    imprint(true);
    FAIL() << "the section already bounds the tool";
  }
  catch (const Failure& failure)
  {
    EXPECT_EQ(failure.reason, no_solution);
  }
  EXPECT_EQ(storedShapeCount(), count);
}

TEST(BRepBooleanExt, BodyImprintKeepsTheLooseArcInACylindricalFace)
{
  const auto half = BRepBuilderAPI_MakeFace(gp_Cylinder(gp::XOY(), 2.), 0., M_PI, -2., 4.).Face();
  const auto plane =
    BRepBuilderAPI_MakeFace(gp_Pln(gp_Ax3({0, 0, .5}, gp::DZ(), gp::DX())), -1., 1., 0., 5.).Face();
  const auto result = imprintBodies(session(),
                                    store(session(), half),
                                    store(session(), plane),
                                    ImprintCompletion::None,
                                    false,
                                    ImprintCompletion::None,
                                    1.e-6,
                                    {},
                                    failureHashBound);
  const auto arcs   = edgesWhere(get(session(), result.target.resultId),
                                 [](const double* b) { return near(b[2], .5) && near(b[5], .5); });
  ASSERT_EQ(arcs.size(), 1u);
  const gp_Pnt a = BRep_Tool::Pnt(TopExp::FirstVertex(arcs.front()));
  const gp_Pnt b = BRep_Tool::Pnt(TopExp::LastVertex(arcs.front()));
  EXPECT_NEAR(std::min(a.X(), b.X()), -1., 1.e-7);
  EXPECT_NEAR(std::max(a.X(), b.X()), 1., 1.e-7);
  EXPECT_NEAR(a.Y(), std::sqrt(3.), 1.e-7);
  EXPECT_NEAR(b.Y(), std::sqrt(3.), 1.e-7);
  EXPECT_NEAR(length(arcs.front()), 2. * M_PI / 3., 1.e-7);
}
} // namespace
