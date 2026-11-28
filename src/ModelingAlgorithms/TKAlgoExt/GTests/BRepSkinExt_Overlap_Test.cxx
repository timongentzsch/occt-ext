// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <Geom_BezierCurve.hxx>
#include <gtest/gtest.h>

using namespace BRepExtTest;

TEST(BRepSkinExt, LoftOverlapClipsOnlyTheRequestedFamily)
{
  for (const double scale : {0.6, 2.})
  {
    const auto p = [&](double x, double y) {
      return gp_Pnt(3 + scale * x, -5 + .6 * scale * y, 4 + .8 * scale * y);
    };
    const auto line = [&](double a, double b, double c, double d) {
      return BRepExt::store(session(), BRepBuilderAPI_MakeEdge(p(a, b), p(c, d)).Edge());
    };
    const std::vector<uint32_t> profiles{line(-3, 0, 15, 0), line(-3, 6, 15, 6)};
    const std::vector<uint32_t> guides{line(0, -2, 0, 11), line(10, -2, 10, 11)};
    for (const auto flags : {std::pair{true, true}, std::pair{true, false}, std::pair{false, true}})
    {
      const auto [clipG, clipP] = flags;
      const auto  made  = BRepExt::skinTrimmed(session(), profiles, guides, 1e-6, clipG, clipP);
      const auto& shape = BRepExt::get(session(), made.resultId);
      EXPECT_NEAR(area(shape), scale * scale * (clipG ? 6. : 13.) * (clipP ? 10. : 18.), 1e-5);
      for (double x : {clipP ? 0. : -3., clipP ? 10. : 15.})
        for (double y : {clipG ? 0. : -2., clipG ? 6. : 11.})
          EXPECT_NEAR(
            BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(p(x, y)).Vertex(), shape).Value(),
            0.,
            1e-6);
    }
    try
    {
      BRepExt::skinTrimmed(session(), profiles, guides, 1e-6, false, false);
      FAIL() << "two unbounded families accepted";
    }
    catch (const BRepExt::Failure& f)
    {
      EXPECT_EQ(f.reason, BRepExt::unsupported_geometry);
    }
    const auto full =
      BRepExt::skinTrimmed(session(), profiles, {line(4, 6, 4, 0)}, 1e-6, false, false);
    EXPECT_NEAR(area(BRepExt::get(session(), full.resultId)), 18. * 6. * scale * scale, 1e-5);
  }
}

TEST(BRepSkinExt, LoftOverlapTrimsAReversedCurvedGuideAtTheOuterProfiles)
{
  // The parabola through the two sections is z = y(8-y)/16. Its ends overhang both.
  NCollection_Array1<gp_Pnt> poles(1, 3);
  poles(1)         = gp_Pnt(3, 12, -3);
  poles(2)         = gp_Pnt(3, 4, 5);
  poles(3)         = gp_Pnt(3, -4, -3);
  const auto guide = BRepBuilderAPI_MakeEdge(new Geom_BezierCurve(poles)).Edge();
  const auto a     = BRepBuilderAPI_MakeEdge(gp_Pnt(-2, 0, 0), gp_Pnt(10, 0, 0)).Edge();
  const auto b     = BRepBuilderAPI_MakeEdge(gp_Pnt(-1, 8, 0), gp_Pnt(12, 8, 0)).Edge();
  const auto made =
    BRepExt::skinTrimmed(session(),
                         {BRepExt::store(session(), a), BRepExt::store(session(), b)},
                         {BRepExt::store(session(), guide)},
                         1e-5,
                         true,
                         false);
  const auto& face = BRepExt::get(session(), made.resultId);
  const auto  gap  = [&](const gp_Pnt& p) {
    return BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(p).Vertex(), face).Value();
  };
  for (int y = 0; y <= 8; ++y)
    EXPECT_LE(gap(gp_Pnt(3, y, y * (8. - y) / 16.)), 1e-5);
  for (const auto& p : {gp_Pnt(-2, 0, 0), gp_Pnt(10, 0, 0), gp_Pnt(-1, 8, 0), gp_Pnt(12, 8, 0)})
    EXPECT_LE(gap(p), 1e-5);
  EXPECT_GT(gap(poles(1)), 3.9);
  EXPECT_GT(gap(poles(3)), 3.9);
}
