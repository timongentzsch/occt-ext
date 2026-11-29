// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <gtest/gtest.h>

#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepPrimAPI_MakePrism.hxx>

namespace
{
using namespace BRepExt;
using namespace BRepExtTest;

TEST(BRepFilletExt, IsolatedChamferCannotCutAcrossAGap)
{
  BRepBuilderAPI_MakePolygon footprint;
  for (const gp_Pnt p : {gp_Pnt(0, 0, 0), {1, 0, 0}, {1, 6, 0}, {2, 6, 0}, {2, 0, 0},
                         {3, 0, 0}, {3, 8, 0}, {0, 8, 0}})
    footprint.Add(p);
  footprint.Close();
  BRepPrimAPI_MakePrism prism(BRepBuilderAPI_MakeFace(footprint.Wire()), gp_Vec(0, 0, 4));
  const auto body = store(session(), prism.Shape());
  const auto edge = store(session(), prism.Generated(footprint.FirstVertex()).First());
  const auto cut = [&](double d) {
    return chamfer(session(), body, {edge}, d, d, 0, {}, failureHashBound, 0., false);
  };
  EXPECT_NEAR(volume(get(session(), cut(.5).resultId)), 71.5, 1.e-7);
  try
  {
    cut(2.5);
    FAIL() << "the setback reaches the second arm";
  }
  catch (const Failure& failure)
  {
    EXPECT_EQ(failure.reason, no_solution);
  }
}
} // namespace
