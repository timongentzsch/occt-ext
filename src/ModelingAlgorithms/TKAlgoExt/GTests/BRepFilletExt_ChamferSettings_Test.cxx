// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"

#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRep_Tool.hxx>

#include <gtest/gtest.h>

using namespace BRepExtTest;

TEST(BRepFilletExt, OffsetChamferPlacesBothContactsOnTheChosenSupports)
{
  const double side = 11., height = 7., first = 1.3, second = .6;
  for (const double opening : {1.09, 1.93})
  {
    const gp_Pnt corner(0, 0, 0), along(side, 0, 0),
      other(side * std::cos(opening), side * std::sin(opening), 0);
    BRepBuilderAPI_MakePolygon triangle(corner, along);
    const auto                 xSide = triangle.Edge();
    triangle.Add(other);
    triangle.Close();
    const auto            obliqueSide = triangle.Edge();
    BRepPrimAPI_MakePrism prism(BRepBuilderAPI_MakeFace(triangle.Wire()), gp_Vec(0, 0, height));
    const auto            body = BRepExt::store(session(), prism.Shape());
    const auto edge = BRepExt::store(session(), prism.Generated(triangle.FirstVertex()).First());
    for (bool swap : {false, true})
    {
      const auto ref =
        BRepExt::store(session(), prism.Generated(swap ? obliqueSide : xSide).First());
      for (double angle : {0., .43})
      {
        SCOPED_TRACE(::testing::Message()
                     << opening << ", reversed reference " << swap << ", angle " << angle);
        const auto   made  = BRepExt::chamfer(session(),
                                              body,
                                              {edge},
                                              first,
                                              second,
                                              ref,
                                              {},
                                              BRepExt::failureHashBound,
                                              angle,
                                              true);
        const auto&  shape = BRepExt::get(session(), made.resultId);
        const double opposite =
          angle ? first * std::sin(angle) / std::sin(opening + angle) : second;
        const double xLeg = swap ? opposite : first, otherLeg = swap ? first : opposite;
        const gp_Pnt xContact(xLeg, 0, 0),
          otherContact(otherLeg * std::cos(opening), otherLeg * std::sin(opening), 0);
        for (const auto& contact : {xContact, otherContact})
        {
          // Both corners of each vertical contact must survive as vertices of the result.
          for (double z : {0., height})
          {
            const auto expected = contact.Translated(gp_Vec(0, 0, z));
            bool       found    = false;
            for (TopExp_Explorer v(shape, TopAbs_VERTEX); v.More(); v.Next())
              found |= BRep_Tool::Pnt(TopoDS::Vertex(v.Current())).Distance(expected) < 1e-7;
            EXPECT_TRUE(found);
          }
        }
        EXPECT_TRUE(BRepExt::invalidity(shape).empty());
        EXPECT_NEAR(volume(shape),
                    .5 * height * std::sin(opening) * (side * side - first * opposite),
                    1e-7);
      }
    }
  }
}
