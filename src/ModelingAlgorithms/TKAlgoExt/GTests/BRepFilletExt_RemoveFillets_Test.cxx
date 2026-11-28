// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"

#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <TopExp.hxx>
#include <TopoDS_Shell.hxx>
#include <gp_Cylinder.hxx>

#include <gtest/gtest.h>

#include <limits>

using namespace BRepExtTest;
using BRepExt::FilletConvexity;

namespace
{
// L section with a convex round on the long arm and a larger concave round at the elbow.
TopoDS_Shape roundedL(double height, double outer, double inner)
{
  BRepBuilderAPI_MakePolygon section(gp_Pnt(0, 0, 0), gp_Pnt(12, 0, 0));
  const auto                 convex = section.LastVertex();
  section.Add(gp_Pnt(12, 5, 0));
  section.Add(gp_Pnt(6, 5, 0));
  const auto concave = section.LastVertex();
  section.Add(gp_Pnt(6, 10, 0));
  section.Add(gp_Pnt(0, 10, 0));
  section.Close();
  BRepPrimAPI_MakePrism    prism(BRepBuilderAPI_MakeFace(section.Wire()), gp_Vec(0, 0, height));
  BRepFilletAPI_MakeFillet round(prism.Shape());
  round.Add(outer, TopoDS::Edge(prism.Generated(convex).First()));
  if (inner > 0)
    round.Add(inner, TopoDS::Edge(prism.Generated(concave).First()));
  round.Build();
  return round.Shape();
}

void expectRefusal(uint32_t body, FilletConvexity convexity, double ceiling, const char* reason)
{
  try
  {
    BRepExt::removeFillets(session(), body, {}, BRepExt::failureHashBound, convexity, ceiling);
    FAIL() << "expected " << reason;
  }
  catch (const BRepExt::Failure& failure)
  {
    EXPECT_EQ(failure.reason, reason);
  }
}
} // namespace

TEST(BRepFilletExt, RemoveFilletsSelectsRadiusAndSenseIndependently)
{
  constexpr double height = 7., outer = .75, inner = 1.5;
  const auto       input = roundedL(height, outer, inner);
  const auto       body  = BRepExt::store(session(), input);
  std::vector<int> hashes;
  for (TopExp_Explorer f(input, TopAbs_FACE); f.More(); f.Next())
    if (BRepAdaptor_Surface(TopoDS::Face(f.Current())).GetType() == GeomAbs_Cylinder)
      hashes.push_back(BRepExt::failureHash(f.Current()));
  ASSERT_EQ(hashes.size(), 2u);

  struct Case
  {
    FilletConvexity sense;
    double          ceiling;
    bool            keepOuter, keepInner;
  };

  for (const Case c : {Case{FilletConvexity::Any, outer, false, true},
                       Case{FilletConvexity::Convex, 0, false, true},
                       Case{FilletConvexity::Concave, 0, true, false},
                       Case{FilletConvexity::Any, 0, false, false}})
  {
    const auto  made   = BRepExt::removeFillets(session(),
                                                body,
                                                hashes,
                                                BRepExt::failureHashBound,
                                                c.sense,
                                                c.ceiling);
    const auto& result = BRepExt::get(session(), made.resultId);
    // Each circular quarter replaces a square minus a quarter disk at the original corner.
    const double remaining =
      (c.keepInner ? inner * inner : 0.) - (c.keepOuter ? outer * outer : 0.);
    EXPECT_NEAR(volume(result), height * (90 + (1 - M_PI / 4) * remaining), 1e-7);
    EXPECT_EQ(made.deleted.size(), 2u - c.keepInner - c.keepOuter);
    EXPECT_TRUE(BRepExt::invalidity(result).empty());
  }
  expectRefusal(body, FilletConvexity::Any, .5, BRepExt::nothing_removed);
  expectRefusal(body, FilletConvexity::Concave, 1., BRepExt::nothing_removed);
  expectRefusal(body, FilletConvexity::Any, -1., BRepExt::invalid_input);
  expectRefusal(body,
                FilletConvexity::Any,
                std::numeric_limits<double>::quiet_NaN(),
                BRepExt::invalid_input);
  expectRefusal(body, static_cast<FilletConvexity>(99), 0., BRepExt::invalid_input);
}

TEST(BRepFilletExt, RemoveFilletsUsesTheMinorRadiusAndIncludesSphericalCorners)
{
  for (bool circular : {false, true})
  {
    constexpr double         r     = 1.25;
    const auto               sharp = circular ? BRepPrimAPI_MakeCylinder(5., 8.).Shape()
                                              : BRepPrimAPI_MakeBox(10., 12., 8.).Shape();
    BRepFilletAPI_MakeFillet round(sharp);
    for (const auto& edge : edgesWhere(sharp, [&](const double* b) {
           return !circular || (near(b[2], 8.) && near(b[5], 8.));
         }))
      round.Add(r, edge);
    round.Build();
    ASSERT_TRUE(round.IsDone());
    const auto body = BRepExt::store(session(), round.Shape());
    expectRefusal(body, FilletConvexity::Concave, 0., BRepExt::nothing_removed);
    expectRefusal(body, FilletConvexity::Any, r - .01, BRepExt::nothing_removed);
    const auto  made   = BRepExt::removeFillets(session(),
                                                body,
                                                {},
                                                BRepExt::failureHashBound,
                                                FilletConvexity::Convex,
                                                r + .01);
    const auto& result = BRepExt::get(session(), made.resultId);
    EXPECT_NEAR(volume(result), circular ? 200 * M_PI : 960., 1e-6);
    EXPECT_NEAR(area(result), circular ? 130 * M_PI : 592., 1e-6);
    EXPECT_TRUE(BRepExt::invalidity(result).empty());
  }
}

TEST(BRepFilletExt, RemoveFilletsUsesTheOrientationOfAnOpenSheet)
{
  const double height = 6.;
  const auto   input  = roundedL(height, .9, 0.);
  BRep_Builder builder;
  TopoDS_Shell sheet;
  builder.MakeShell(sheet);
  for (const auto& side :
       facesWhere(input, [&](const double* b) { return b[5] - b[2] > height / 2; }))
    builder.Add(sheet, side);
  for (bool reversed : {false, true})
  {
    const auto body = BRepExt::store(session(), reversed ? sheet.Reversed() : sheet);
    expectRefusal(body,
                  reversed ? FilletConvexity::Convex : FilletConvexity::Concave,
                  0.,
                  BRepExt::nothing_removed);
    const auto made =
      BRepExt::removeFillets(session(),
                             body,
                             {},
                             BRepExt::failureHashBound,
                             reversed ? FilletConvexity::Concave : FilletConvexity::Convex);
    const auto& result = BRepExt::get(session(), made.resultId);
    EXPECT_FALSE(TopExp_Explorer(result, TopAbs_SOLID).More());
    EXPECT_NEAR(area(result), 44. * height, 1e-7);
    EXPECT_TRUE(BRepExt::invalidity(result).empty());
  }
}

TEST(BRepFilletExt, RemoveFilletsDistinguishesAnUnfilteredConicFromACircularRound)
{
  const auto box   = BRepPrimAPI_MakeBox(9., 8., 6.).Shape();
  const auto edges = edgesWhere(box, [](const double* b) {
    return near(b[0], 0.) && near(b[3], 0.) && near(b[1], 0.) && near(b[4], 0.);
  });
  ASSERT_EQ(edges.size(), 1u);
  const auto made = BRepExt::blendRange(session(),
                                        BRepExt::store(session(), box),
                                        BRepExt::store(session(), edges.front()),
                                        1.5,
                                        0.,
                                        BRepExt::blending::Law::Conic,
                                        .3,
                                        0,
                                        0.,
                                        0.,
                                        1.,
                                        {},
                                        BRepExt::failureHashBound);
  expectRefusal(made.resultId, FilletConvexity::Any, 2., BRepExt::unsupported_geometry);
  const auto removed =
    BRepExt::removeFillets(session(), made.resultId, {}, BRepExt::failureHashBound);
  const auto& restored = BRepExt::get(session(), removed.resultId);
  EXPECT_NEAR(volume(restored), 432., 1e-7);
  EXPECT_NEAR(area(restored), 348., 1e-7);
}
