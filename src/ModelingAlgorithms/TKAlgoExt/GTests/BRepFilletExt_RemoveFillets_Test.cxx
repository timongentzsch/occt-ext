// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"

#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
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
                       Case{FilletConvexity::Any, outer - 5e-8, false, true},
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
  expectRefusal(body, FilletConvexity::Any, outer - 1e-6, BRepExt::nothing_removed);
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

TEST(BRepFilletExt, RemoveFilletsReadsARimRoundWhoseTorusPassesInsideItsAxis)
{
  // Around a rounded upright corner the rim's torus has major radius corner - rim, which is
  // below its minor radius in the last two members.
  constexpr double width = 12., depth = 9., height = 6.;
  for (const auto [corner, rim] : {std::pair{2.5, .6}, std::pair{1., .8}, std::pair{1.5, 1.2}})
  {
    const auto               box = BRepPrimAPI_MakeBox(width, depth, height).Shape();
    BRepFilletAPI_MakeFillet uprights(box);
    for (const auto& edge :
         edgesWhere(box, [&](const double* b) { return near(b[5] - b[2], height); }))
      uprights.Add(corner, edge);
    uprights.Build();
    ASSERT_TRUE(uprights.IsDone());
    BRepFilletAPI_MakeFillet top(uprights.Shape());
    const auto rimEdges = edgesWhere(uprights.Shape(), [&](const double* b) {
      return near(b[2], height) && near(b[5], height) && near(b[1], 0.) && near(b[4], 0.);
    });
    ASSERT_EQ(rimEdges.size(), 1u);
    top.Add(rim, rimEdges.front());
    top.Build();
    ASSERT_TRUE(top.IsDone());
    const auto body = BRepExt::store(session(), top.Shape());
    expectRefusal(body, FilletConvexity::Concave, 0., BRepExt::nothing_removed);
    // Each upright quarter round replaces a square corner of the footprint.
    const double sharp = width * depth * height;
    for (const double ceiling : {(rim + corner) / 2, 0.})
    {
      const auto  made   = BRepExt::removeFillets(session(),
                                                  body,
                                                  {},
                                                  BRepExt::failureHashBound,
                                                  FilletConvexity::Convex,
                                                  ceiling);
      const auto& result = BRepExt::get(session(), made.resultId);
      EXPECT_NEAR(volume(result),
                  sharp - (ceiling > 0. ? (4 - M_PI) * corner * corner * height : 0.),
                  1e-6);
      EXPECT_TRUE(BRepExt::invalidity(result).empty());
    }
  }
}

TEST(BRepFilletExt, RemoveFilletsRefusesToFilterAnElbowWithoutARollingSection)
{
  struct Rod
  {
    double major, minor, turn, before, after;
  };

  for (const Rod rod : {Rod{6., 1., M_PI / 2, 7., 5.}, Rod{9., 2.5, 1.1, 4., 8.}})
  {
    // A bent rod: the torus meets a straight cylinder tangentially on each minor circle.
    const gp_Pnt end(rod.major * std::cos(rod.turn), rod.major * std::sin(rod.turn), 0.);
    const auto   elbow =
      BRepPrimAPI_MakeTorus(gp_Ax2(gp_Pnt(), gp::DZ(), gp::DX()), rod.major, rod.minor, rod.turn)
        .Shape();
    const auto before =
      BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(rod.major, 0., 0.), -gp::DY()), rod.minor, rod.before)
        .Shape();
    const auto after =
      BRepPrimAPI_MakeCylinder(gp_Ax2(end, gp_Dir(-std::sin(rod.turn), std::cos(rod.turn), 0.)),
                               rod.minor,
                               rod.after)
        .Shape();
    const auto body =
      BRepExt::store(session(),
                     BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(elbow, before).Shape(), after).Shape());
    // Its sections between the cylinders are major circles of every radius across the rod.
    expectRefusal(body, FilletConvexity::Convex, 0., BRepExt::unsupported_geometry);
    expectRefusal(body, FilletConvexity::Any, 2 * rod.minor, BRepExt::unsupported_geometry);
    // Unfiltered, the cylinders extend to a mitre: each axis gains major * tan(turn / 2).
    const auto made = BRepExt::removeFillets(session(), body, {}, BRepExt::failureHashBound);
    EXPECT_NEAR(volume(BRepExt::get(session(), made.resultId)),
                M_PI * rod.minor * rod.minor
                  * (rod.before + rod.after + 2 * rod.major * std::tan(rod.turn / 2)),
                1e-6);
  }
}
