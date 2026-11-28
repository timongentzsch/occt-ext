// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"

#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <gtest/gtest.h>

using namespace BRepExtTest;

TEST(BRepFilletExt, PlanarChamferStopsAtTheEdgeOrTraversesTheSlopingBody)
{
  struct Prism
  {
    double width, depth, height, slope, first, second;
  };

  for (const auto& p : {Prism{3.2, 9., 5.4, -.47, 4.7, 2.1}, Prism{4.6, 12., 6.1, .68, 6.3, 3.4}})
  {
    BRepBuilderAPI_MakePolygon base(gp_Pnt(0, 0, 0), gp_Pnt(p.width, 0, p.slope * p.width));
    const auto                 firstSide = base.Edge();
    base.Add(gp_Pnt(p.width, p.depth, p.slope * p.width));
    base.Add(gp_Pnt(0, p.depth, 0));
    base.Close();
    BRepPrimAPI_MakePrism prism(BRepBuilderAPI_MakeFace(base.Wire()), gp_Vec(0, 0, p.height));
    gp_Trsf               pose;
    pose.SetRotation(gp_Ax1(gp_Pnt(), gp_Dir(2., -1., 3.)), .73);
    pose.SetTranslationPart(gp_Vec(12., -9., 4.));
    BRepBuilderAPI_Transform moved(prism.Shape(), pose, true);
    const auto               id = BRepExt::store(session(), moved.Shape());
    const auto               edge =
      BRepExt::store(session(), moved.ModifiedShape(prism.Generated(base.FirstVertex()).First()));
    const auto ref =
      BRepExt::store(session(), moved.ModifiedShape(prism.Generated(firstSide).First()));
    // Integrate the part of y <= second*(1-x/first) over 0 <= x <= width < first.
    const double w = p.width, section = p.second * (w - w * w / (2 * p.first));
    const double moment = p.second * (w * w / 2 - w * w * w / (3 * p.first));
    for (bool propagate : {false, true})
    {
      const auto  made   = BRepExt::chamfer(session(),
                                            id,
                                            {edge},
                                            p.first,
                                            p.second,
                                            ref,
                                            {},
                                            BRepExt::failureHashBound,
                                            0.,
                                            propagate);
      const auto& result = BRepExt::get(session(), made.resultId);
      // The normal end planes shorten the available height by |slope|*x.
      const double removed = p.height * section - (propagate ? 0. : std::abs(p.slope) * moment);
      EXPECT_NEAR(volume(result), w * p.depth * p.height - removed, 1e-7);
      EXPECT_TRUE(BRepExt::invalidity(result).empty());
    }
  }
}

TEST(BRepFilletExt, TwoPlanarChamfersMayConsumeOppositeShortFaces)
{
  const double width = 3., depth = 14., height = 5.5;
  const auto   box   = BRepPrimAPI_MakeBox(width, depth, height).Shape();
  const auto   edges = edgesWhere(box, [&](const double* b) {
    return near(b[5] - b[2], height)
           && ((near(b[0], 0.) && near(b[1], 0.)) || (near(b[0], width) && near(b[1], depth)));
  });
  ASSERT_EQ(edges.size(), 2u);
  std::vector<uint32_t> selection;
  for (const auto& edge : edges)
    selection.push_back(BRepExt::store(session(), edge));
  const auto body = BRepExt::store(session(), box);
  for (double d : {3.6, 5.2})
  {
    const auto  made   = BRepExt::chamfer(session(),
                                          body,
                                          selection,
                                          d,
                                          d,
                                          0,
                                          {},
                                          BRepExt::failureHashBound,
                                          0.,
                                          true);
    const auto& result = BRepExt::get(session(), made.resultId);
    // Either bevel removes a trapezoid of parallel sides d and d-width.
    EXPECT_NEAR(volume(result), height * width * (depth - 2 * d + width), 1e-7);
    EXPECT_TRUE(BRepExt::invalidity(result).empty());
  }
}
