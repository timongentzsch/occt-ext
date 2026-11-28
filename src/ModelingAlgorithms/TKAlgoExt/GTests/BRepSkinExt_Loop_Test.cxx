// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <gtest/gtest.h>

using namespace BRepExtTest;

TEST(BRepSkinExt, LoopedPolylinesAndClosedPolygonsRejoinWithTwoDerivatives)
{
  for (bool closed : {false, true})
  {
    std::vector<BRepExt::LoftRange> profiles;
    std::vector<gp_Pnt>             witnesses;
    const int                       count = closed ? 5 : 4;
    for (int i = 0; i < count; ++i)
    {
      const double t     = 2 * M_PI * i / count;
      const auto   point = [&](double r, double z) {
        return gp_Pnt(r * std::cos(t), r * std::sin(t), z);
      };
      std::vector<gp_Pnt>        corners{point(10, -1), point(11, 1.5), point(9, 1.5)};
      BRepBuilderAPI_MakePolygon contour;
      for (const auto& p : corners)
      {
        contour.Add(p);
        witnesses.push_back(p);
      }
      if (closed)
        contour.Close();
      profiles.push_back({BRepExt::store(session(), contour.Wire())});
    }
    BRepExt::LoftOptions options;
    options.loop       = true;
    const auto  made   = BRepExt::skinSections(session(), profiles, options, 1e-6);
    const auto& result = BRepExt::get(session(), made.resultId);
    ASSERT_EQ(result.ShapeType(), TopAbs_SHELL);
    EXPECT_EQ(BRep_Tool::IsClosed(result), closed);
    for (const auto& p : witnesses)
      EXPECT_NEAR(BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(p).Vertex(), result).Value(),
                  0.,
                  1e-6);
    int countFaces = 0;
    for (TopExp_Explorer it(result, TopAbs_FACE); it.More(); it.Next())
    {
      ++countFaces;
      auto   surface = BRep_Tool::Surface(TopoDS::Face(it.Current()));
      double u0, u1, v0, v1;
      surface->Bounds(u0, u1, v0, v1);
      for (double f : {.17, .53, .91})
      {
        const double u = u0 + f * (u1 - u0);
        EXPECT_LT(surface->Value(u, v0).Distance(surface->Value(u, v1)), 1e-7);
        for (int k : {1, 2})
          EXPECT_LT((surface->DN(u, v0, 0, k) - surface->DN(u, v1, 0, k)).Magnitude(), 1e-6);
      }
    }
    EXPECT_EQ(countFaces, closed ? 3 : 2);
    profiles.push_back(profiles.front());
    EXPECT_THROW(BRepExt::skinSections(session(), profiles, options, 1e-6), BRepExt::Failure);
  }
}
