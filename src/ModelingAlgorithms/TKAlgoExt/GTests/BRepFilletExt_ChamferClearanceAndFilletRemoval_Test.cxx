// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <gtest/gtest.h>

#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepPrimAPI_MakePrism.hxx>

#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>

#include <BRepAlgoAPI_Cut.hxx>
#include <BRepPrimAPI_MakeBox.hxx>

namespace
{
using namespace BRepExt;
using namespace BRepExtTest;

TEST(BRepFilletExt, IsolatedChamferCannotCutAcrossAGap)
{
  BRepBuilderAPI_MakePolygon footprint;
  for (const gp_Pnt p : {gp_Pnt(0, 0, 0),
                         {1, 0, 0},
                         {1, 6, 0},
                         {2, 6, 0},
                         {2, 0, 0},
                         {3, 0, 0},
                         {3, 8, 0},
                         {0, 8, 0}})
    footprint.Add(p);
  footprint.Close();
  BRepPrimAPI_MakePrism prism(BRepBuilderAPI_MakeFace(footprint.Wire()), gp_Vec(0, 0, 4));
  const auto            body = store(session(), prism.Shape());
  const auto            edge = store(session(), prism.Generated(footprint.FirstVertex()).First());
  const auto            cut  = [&](double d) {
    return chamfer(session(), body, {edge}, d, d, 0, {}, failureHashBound, 0., false);
  };
  EXPECT_NEAR(volume(get(session(), cut(.5).resultId)), 71.5, 1.e-7);
  for (double d : {2.5, 8.5})
  {
    try
    {
      cut(d);
      ADD_FAILURE() << "the setback " << d << " reaches the second arm";
    }
    catch (const Failure& failure)
    {
      EXPECT_EQ(failure.reason, no_solution);
    }
  }
}

TEST(BRepFilletExt, DefaultFilletRemovalKeepsABentRod)
{
  const double major = 5., minor = 1.;
  const auto   bend =
    BRepPrimAPI_MakeTorus(gp_Ax2(gp::Origin(), gp::DZ(), gp::DX()), major, minor, M_PI / 2).Shape();
  const auto inlet  = BRepPrimAPI_MakeCylinder(gp_Ax2({major, 0, 0}, -gp::DY()), minor, 3.).Shape();
  const auto outlet = BRepPrimAPI_MakeCylinder(gp_Ax2({0, major, 0}, -gp::DX()), minor, 8.).Shape();
  const auto rod    = BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(inlet, bend).Shape(), outlet).Shape();
  const auto body   = store(session(), rod);
  try
  {
    const auto result = removeFillets(session(), body, {}, failureHashBound);
    FAIL() << "nominal bend volume changed from " << volume(rod) << " to "
           << volume(get(session(), result.resultId));
  }
  catch (const Failure& failure)
  {
    EXPECT_EQ(failure.reason, nothing_removed);
  }
}

TEST(BRepFilletExt, IsolatedChamferRefusesASetbackThatReachesACurvedBore)
{
  const auto block    = BRepPrimAPI_MakeBox(8., 8., 4.).Shape();
  const auto bore     = BRepPrimAPI_MakeCylinder(gp_Ax2({1.5, 1.5, -1.}, gp::DZ()), .5, 6.).Shape();
  const auto body     = BRepAlgoAPI_Cut(block, bore).Shape();
  const auto selected = edgesWhere(body, [](const double* b) {
    return near(b[3], 0.) && near(b[4], 0.) && near(b[5], 4.);
  });
  ASSERT_EQ(selected.size(), 1u);
  const auto id = store(session(), body), edge = store(session(), selected.front());
  const auto cut = [&](double d) {
    return chamfer(session(), id, {edge}, d, d, 0, {}, failureHashBound, 0., false);
  };
  EXPECT_NEAR(volume(get(session(), cut(1.).resultId)), volume(body) - 2., 1.e-7);
  try
  {
    cut(3.5);
    FAIL() << "the bevel cuts into the bore";
  }
  catch (const Failure& failure)
  {
    EXPECT_EQ(failure.reason, no_solution);
  }
}
} // namespace
