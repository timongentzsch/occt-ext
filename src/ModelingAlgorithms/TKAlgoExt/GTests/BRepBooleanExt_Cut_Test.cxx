// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"

#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_History.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <TopoDS_Iterator.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>
#include <gtest/gtest.h>

#include <algorithm>

using namespace BRepExtTest;
using BRepExt::CutExtension;

namespace
{
void checkPieces(const BRepExt::EvolutionData& result, bool solid, std::vector<double> expected)
{
  const auto& shape = BRepExt::get(session(), result.resultId);
  ASSERT_EQ(shape.ShapeType(), TopAbs_COMPOUND);
  std::vector<double> measured;
  for (TopoDS_Iterator it(shape); it.More(); it.Next())
  {
    EXPECT_EQ(TopExp_Explorer(it.Value(), TopAbs_SOLID).More(), solid);
    measured.push_back(solid ? volume(it.Value()) : area(it.Value()));
  }
  std::sort(measured.begin(), measured.end());
  std::sort(expected.begin(), expected.end());
  ASSERT_EQ(measured.size(), expected.size());
  for (size_t i = 0; i < expected.size(); ++i)
    EXPECT_NEAR(measured[i], expected[i], 1e-6);
}
} // namespace

TEST(BRepBooleanExt, CutBodiesExtendsShortCurveAcrossASolid)
{
  const auto box    = BRepPrimAPI_MakeBox(20, 30, 10).Shape();
  const auto target = BRepExt::store(session(), box);
  const auto edge =
    BRepExt::store(session(), BRepBuilderAPI_MakeEdge({6, 9, 14}, {11, 9, 14}).Edge());
  const auto           top = facesWhere(box, [](const double* b) { return near(b[2], 10); }).at(0);
  BRepExt::FaceHistory ids("test", {}, BRepExt::failureHashBound);
  for (double dz : {1., -3.})
  {
    const auto cut = BRepExt::cutBodies(session(),
                                        target,
                                        {edge},
                                        {0, 0, dz},
                                        CutExtension::Tangent,
                                        0,
                                        {ids.hash(top)},
                                        BRepExt::failureHashBound);
    checkPieces(cut, true, {1800, 4200});
    ASSERT_EQ(cut.modified.size(), 4u);
    EXPECT_EQ(cut.modified[0], ids.hash(top));
    EXPECT_EQ(cut.modified[1], 2);
  }
  EXPECT_THROW(
    BRepExt::cutBodies(session(), target, {edge}, {0, 0, 1}, CutExtension::Trimmed, 0, {}, 10000),
    BRepExt::Failure);
}

TEST(BRepBooleanExt, CutBodiesExtendsProjectedTangentsOfAReversedObliqueCutter)
{
  const auto sheet  = BRepBuilderAPI_MakeFace(gp_Pln({0, 0, 2}, gp::DZ()), -4, 8, -3, 7).Face();
  const auto edge   = BRepBuilderAPI_MakeEdge({0, 1, 19}, {1, 1, 59}).Edge();
  const auto wire   = BRepBuilderAPI_MakeWire(TopoDS::Edge(edge.Reversed())).Wire();
  const auto result = BRepExt::cutBodies(session(),
                                         BRepExt::store(session(), sheet),
                                         {BRepExt::store(session(), wire)},
                                         {0, 0, 1},
                                         CutExtension::Tangent,
                                         0,
                                         {},
                                         10000);
  checkPieces(result, false, {48, 72});
}

TEST(BRepBooleanExt, CutBodiesExtendsArcTangentsAndKeepsClosedCurves)
{
  const auto sheet =
    BRepExt::store(session(), BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), -5, 5, -6, 6).Face());
  const gp_Circ circle(gp_Ax2({0, 0, 4}, gp::DZ()), 2);
  for (bool closed : {false, true})
  {
    const auto   edge   = closed ? BRepBuilderAPI_MakeEdge(circle).Edge()
                                 : BRepBuilderAPI_MakeEdge(circle, 0, M_PI).Edge();
    const auto   out    = BRepExt::cutBodies(session(),
                                             sheet,
                                             {BRepExt::store(session(), edge)},
                                             {0, 0, 1},
                                             CutExtension::Tangent,
                                             0,
                                             {},
                                             10000);
    const double inside = closed ? 4 * M_PI : 24 + 2 * M_PI;
    checkPieces(out, false, {inside, 120 - inside});
  }
}

TEST(BRepBooleanExt, CutBodiesCombinesBodyAndCurveCutters)
{
  const auto box  = BRepExt::store(session(), BRepPrimAPI_MakeBox(10, 8, 6).Shape());
  const auto slab = BRepExt::store(session(), BRepPrimAPI_MakeBox({4, -1, -1}, 8, 10, 8).Shape());
  const auto edge = BRepExt::store(session(), BRepBuilderAPI_MakeEdge({5, 2, 0}, {6, 2, 0}).Edge());
  const auto result = BRepExt::cutBodies(session(),
                                         box,
                                         {slab, edge},
                                         {0, 0, 1},
                                         CutExtension::Tangent,
                                         0,
                                         {},
                                         10000);
  checkPieces(result, true, {48, 72, 144, 216});
}

TEST(BRepBooleanExt, CutBodiesPreservesFaceTrimsAndRejectsMissingCurveDirection)
{
  const auto box = BRepExt::store(session(), BRepPrimAPI_MakeBox(4, 5, 6).Shape());
  const auto small =
    BRepExt::store(session(),
                   BRepBuilderAPI_MakeFace(gp_Pln({0, 0, 2}, gp::DZ()), 1, 2, 1, 2).Face());
  const auto wide =
    BRepExt::store(session(),
                   BRepBuilderAPI_MakeFace(gp_Pln({0, 0, 2}, gp::DZ()), -1, 6, -1, 7).Face());
  EXPECT_THROW(BRepExt::cutBodies(session(), box, {small}, {}, CutExtension::Tangent, 0, {}, 10000),
               BRepExt::Failure);
  checkPieces(BRepExt::cutBodies(session(), box, {wide}, {}, CutExtension::Tangent, 0, {}, 10000),
              true,
              {40, 80});
  const auto edge = BRepExt::store(session(), BRepBuilderAPI_MakeEdge({1, 2, 3}, {1, 2, 4}).Edge());
  for (BRepExt::Vec3 direction : {BRepExt::Vec3{}, BRepExt::Vec3{0, 0, 1}})
  {
    try
    {
      BRepExt::cutBodies(session(), box, {edge}, direction, CutExtension::Tangent, 0, {}, 10000);
      FAIL() << "a swept tangent needs two independent directions";
    }
    catch (const BRepExt::Failure& e)
    {
      EXPECT_EQ(e.reason,
                direction.z == 0 ? BRepExt::invalid_input : BRepExt::unsupported_geometry);
    }
  }
}
