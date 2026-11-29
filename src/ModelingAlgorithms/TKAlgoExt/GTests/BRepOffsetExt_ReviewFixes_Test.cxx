// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <GeomConvert.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>

#include <gtest/gtest.h>

using namespace BRepExt;
using namespace BRepExtTest;

TEST(BRepOffsetExt, ReviewRadialTargetsShareOneToleranceForEccentricityAndRadius)
{
  const double tolerance = 0.001, radius = 10, shift = 0.00075;
  for (const bool sphere : {true, false})
    for (const double delta : {0.00075, -0.00075, 0.0001})
    {
      BRepPrimAPI_MakeSphere   ball(radius), targetBall(gp_Pnt(shift, 0, 0), radius + delta);
      BRepPrimAPI_MakeCylinder tube(radius, 7),
        targetTube(gp_Ax2(gp_Pnt(shift, 0, 3), gp::DZ()), radius + delta, 5);
      const auto body   = store(session(), sphere ? ball.Shape() : tube.Shape());
      const auto face   = store(session(), sphere ? ball.Face() : tube.Face());
      const auto target = store(session(), sphere ? targetBall.Face() : targetTube.Face());
      for (const bool match : {false, true})
      {
        SCOPED_TRACE(::testing::Message()
                     << "sphere=" << sphere << " delta=" << delta << " match=" << match);
        const auto made =
          match ? matchFace(session(), body, face, target, tolerance, {}, failureHashBound)
                : pushFaceTo(session(), body, face, target, tolerance, {}, failureHashBound);
        const auto& result = get(session(), made.resultId);
        Bnd_Box     bounds;
        BRepBndLib::AddOptimal(result, bounds, false, false);
        EXPECT_NEAR(bounds.CornerMax().X(), shift + (radius + delta), tolerance);
        EXPECT_NEAR(bounds.CornerMin().X(), shift - (radius + delta), tolerance);
        if (shift + std::abs(delta) <= tolerance)
          EXPECT_TRUE(result.IsSame(get(session(), body)));
      }
    }
}

TEST(BRepOffsetExt, ReviewPushToRequiresParallelSupportsOverTheWholeFace)
{
  // Half the OCCT angular resolution still gives a 5e-6 gap ten million units away.
  constexpr double    extent = 1.e7, slope = 5.e-13, tolerance = 1.e-6;
  BRepPrimAPI_MakeBox box(extent, 8., 5.);
  const auto          plane =
    BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 5), gp_Dir(slope, 0, 1)), -1., 1., -1., 1.).Face();
  BRepPrimAPI_MakeCylinder tube(10., extent);
  BRepPrimAPI_MakeCylinder tilted(gp_Ax2(gp::Origin(), gp_Dir(slope, 0, 1)), 10., 8.);
  for (const bool planar : {true, false})
  {
    const auto body   = store(session(), planar ? box.Shape() : tube.Shape());
    const auto moving = store(session(), planar ? box.TopFace() : tube.Face());
    const auto target = store(session(), planar ? plane : tilted.Face());
    EXPECT_THROW(pushFaceTo(session(), body, moving, target, tolerance, {}, failureHashBound),
                 Failure);
  }
}

TEST(BRepOffsetExt, ReviewCoincidentObliquePlanesKeepTheMovingFace)
{
  const gp_Pln plane(gp_Pnt(3, -2, 7), gp_Dir(1, 2, 3));
  const auto   face      = BRepBuilderAPI_MakeFace(plane, -3., 3., -4., 4.).Face();
  const auto   reference = BRepBuilderAPI_MakeFace(plane, 10., 12., 20., 22.).Face();
  const auto   body      = store(session(), face);
  const auto   made =
    pushFaceTo(session(), body, body, store(session(), reference), 1e-7, {}, failureHashBound);
  EXPECT_TRUE(get(session(), made.resultId).IsSame(face));
}

TEST(BRepOffsetExt, ReviewClosedHollowRequiresPositiveClearance)
{
  const auto   body      = store(session(), BRepPrimAPI_MakeBox(8, 12, 5).Shape());
  const double tolerance = 0.001;
  for (const double sign : {-1., 1.})
  {
    for (const double wall : {0.05, 100 * tolerance})
    {
      SCOPED_TRACE(sign * wall);
      EXPECT_THROW(
        hollowByOffset(session(), body, {}, sign * wall, tolerance, {}, failureHashBound),
        Failure);
    }
    const double d    = sign * 0.101;
    const auto   made = hollowByOffset(session(), body, {}, d, tolerance, {}, failureHashBound);
    EXPECT_NEAR(volume(get(session(), made.resultId)),
                std::abs((8 + 2 * d) * (12 + 2 * d) * (5 + 2 * d) - 8 * 12 * 5),
                1e-7);
  }
}

TEST(BRepOffsetExt, ReviewOutwardLocalHollowWithOpeningIsRefused)
{
  BRepPrimAPI_MakeBox box(8, 12, 5);
  const auto          body = store(session(), box.Shape()), lid = store(session(), box.TopFace());
  EXPECT_THROW(hollowByOffset(session(), body, {lid}, 1., 1e-6, {}, failureHashBound, true),
               Failure);
}

TEST(BRepOffsetExt, ReviewMatchRefusesTrimmedPeriodicSplineSupports)
{
  BRepPrimAPI_MakeBox box(8, 12, 5);
  const auto body = store(session(), box.Shape()), moving = store(session(), box.TopFace());
  Handle(Geom_CylindricalSurface) cylinder = new Geom_CylindricalSurface(gp_Ax3(), 12);
  const auto                      spline   = GeomConvert::SurfaceToBSplineSurface(
    new Geom_RectangularTrimmedSurface(cylinder, 0., 15., false));
  ASSERT_TRUE(spline->IsUPeriodic());
  for (const bool swapUV : {false, true})
  {
    if (swapUV)
      spline->ExchangeUV();
    const auto target = BRepBuilderAPI_MakeFace(spline, 1., 2., 1., 2., 1e-7).Face();
    try
    {
      matchFace(session(), body, moving, store(session(), target), 1e-6, {}, failureHashBound);
      FAIL() << "periodic spline support accepted";
    }
    catch (const Failure& failure)
    {
      EXPECT_EQ(failure.operation, "matchFace");
      EXPECT_EQ(failure.reason, unsupported_geometry);
    }
  }
}

TEST(BRepOffsetExt, ReviewMatchValidatesGrowOnSupportReplacement)
{
  BRepPrimAPI_MakeBox box(8, 12, 5);
  const auto body = store(session(), box.Shape()), moving = store(session(), box.TopFace());
  const auto target =
    BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 7), gp_Dir(-0.1, 0, 1)), -1., 1., -1., 1.).Face();
  EXPECT_THROW(matchFace(session(),
                         body,
                         moving,
                         store(session(), target),
                         1e-6,
                         {},
                         failureHashBound,
                         static_cast<FaceGrow>(42)),
               Failure);
}

TEST(BRepOffsetExt, ReviewMatchWithFixedGrowStopsAtTheShelf)
{
  const auto step = BRepAlgoAPI_Cut(BRepPrimAPI_MakeBox(8, 12, 6).Shape(),
                                    BRepPrimAPI_MakeBox(gp_Pnt(-1, -1, 4), 5, 14, 3).Shape())
                      .Shape();
  const auto shelf =
    facesWhere(step, [](const double* b) { return near(b[2], 4) && near(b[5], 4); });
  ASSERT_EQ(shelf.size(), 1u);
  const auto target =
    BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 8), gp::DZ()), -1., 1., -1., 1.).Face();
  const auto made = matchFace(session(),
                              store(session(), step),
                              store(session(), shelf.front()),
                              store(session(), target),
                              1e-6,
                              {},
                              failureHashBound,
                              FaceGrow::Fixed);
  EXPECT_NEAR(volume(get(session(), made.resultId)), 8 * 12 * 6, 1e-7);
}
