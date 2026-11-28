// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <gtest/gtest.h>

using namespace BRepExt;
using namespace BRepExtTest;

TEST(BRepOffsetExt, PushFaceDraftsTheWallsAboutTheSpecifiedNeutralPlane)
{
  for (const auto size : {gp_XYZ(12, 17, 8), gp_XYZ(23, 9, 11)})
  {
    const double x = size.X(), y = size.Y(), z = size.Z();
    const auto   box = BRepPrimAPI_MakeBox(x, y, z).Shape();
    const auto   top =
      facesWhere(box, [z](const double* b) { return near(b[2], z) && near(b[5], z); });
    ASSERT_EQ(top.size(), 1u);
    const auto body = store(session(), box), cap = store(session(), top.front());
    for (const double d : {-1.25, 0., 2.5})
      for (const double angle : {-0.08, 0.1})
      {
        SCOPED_TRACE(::testing::Message() << x << " by " << y << " d=" << d << " angle=" << angle);
        PushFaceOptions options;
        options.adjacentAngle = angle;
        options.neutralOffset = d > 0 ? 0. : d;
        const double end = z + d, pivot = z + options.neutralOffset;
        // The target trim lies outside the source footprint and its orientation is reversed.
        const auto target =
          BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(60, 80, end), gp_Dir(0, 0, -1)), -1., 1., -1., 1.)
            .Face();
        const auto made = d > 0
                            ? pushFace(session(), body, cap, d, 1e-6, {}, failureHashBound, options)
                            : pushFaceTo(session(),
                                         body,
                                         cap,
                                         store(session(), target),
                                         1e-6,
                                         {},
                                         failureHashBound,
                                         options);
        const auto& solid   = get(session(), made.resultId);
        const auto  section = [&](double h) {
          const double change = 2 * (pivot - h) * std::tan(angle);
          return (x + change) * (y + change);
        };
        EXPECT_NEAR(volume(solid),
                    end * (section(0) + 4 * section(end / 2) + section(end)) / 6,
                    1e-6);
        const auto lid =
          facesWhere(solid, [end](const double* b) { return near(b[2], end) && near(b[5], end); });
        ASSERT_EQ(lid.size(), 1u);
        EXPECT_NEAR(area(lid.front()), section(end), 1e-7);
        ASSERT_FALSE(made.history.IsNull());
        const auto& images = made.history->Modified(top.front());
        ASSERT_EQ(images.Size(), 1);
        EXPECT_TRUE(images.First().IsSame(lid.front()));
      }
  }
}

TEST(BRepOffsetExt, PushFaceDraftsACylindricalWallIntoAFrustum)
{
  const double r = 6., h = 9., below = 3.;
  const auto   cylinder = BRepPrimAPI_MakeCylinder(r, h).Shape();
  const auto   top =
    facesWhere(cylinder, [h](const double* b) { return near(b[2], h) && near(b[5], h); });
  ASSERT_EQ(top.size(), 1u);
  const auto body = store(session(), cylinder), cap = store(session(), top.front());
  for (const double d : {-2., 0., 1.5})
    for (const double angle : {-0.05, 0.12})
    {
      SCOPED_TRACE(::testing::Message() << "d=" << d << " angle=" << angle);
      PushFaceOptions options;
      options.adjacentAngle = angle;
      options.neutralOffset = -below;
      const auto   made = pushFace(session(), body, cap, d, 1e-6, {}, failureHashBound, options);
      const double end = h + d, pivot = h - below;
      const double low = r + pivot * std::tan(angle), high = r - (end - pivot) * std::tan(angle);
      EXPECT_NEAR(volume(get(session(), made.resultId)),
                  M_PI * end * (low * low + low * high + high * high) / 3,
                  1e-6);
    }
}

TEST(BRepOffsetExt, PushFaceRefusesToDraftALeaningWall)
{
  const double h       = 9.;
  const auto   frustum = BRepPrimAPI_MakeCone(6., 4., h).Shape();
  const auto   top =
    facesWhere(frustum, [h](const double* b) { return near(b[2], h) && near(b[5], h); });
  ASSERT_EQ(top.size(), 1u);
  const auto      body = store(session(), frustum), cap = store(session(), top.front());
  PushFaceOptions options;
  options.adjacentAngle = 0.1;
  EXPECT_THROW(pushFace(session(), body, cap, 1., 1e-6, {}, failureHashBound, options), Failure);
  EXPECT_NEAR(
    volume(get(session(), pushFace(session(), body, cap, 1., 1e-6, {}, failureHashBound).resultId)),
    M_PI * (h + 1) * (36 + 6 * (4 - 2. / 9) + (4 - 2. / 9) * (4 - 2. / 9)) / 3,
    1e-6);
}

TEST(BRepOffsetExt, PushFaceToMatchesCoaxialCylindersAndConcentricSpheres)
{
  for (const double r : {4., 9.})
    for (const double dr : {-0.75, 1.5})
    {
      const double target = r + dr, h = 13.;
      auto         cylinder = BRepPrimAPI_MakeCylinder(r, h).Shape();
      const auto   sides =
        facesWhere(cylinder, [h](const double* b) { return near(b[2], 0) && near(b[5], h); });
      ASSERT_EQ(sides.size(), 1u);
      // The reference axis runs in the opposite direction and is displaced along itself.
      BRepPrimAPI_MakeCylinder ref(gp_Ax2(gp_Pnt(0, 0, 31), gp_Dir(0, 0, -1)), target, 2.);
      const auto               cyl = pushFaceTo(session(),
                                                store(session(), cylinder),
                                                store(session(), sides[0]),
                                                store(session(), ref.Face()),
                                                1e-6,
                                                {},
                                                failureHashBound);
      EXPECT_NEAR(volume(get(session(), cyl.resultId)), M_PI * target * target * h, 1e-6);
      auto       sphere = BRepPrimAPI_MakeSphere(gp_Pnt(3, 7, -2), r).Shape();
      auto       other  = BRepPrimAPI_MakeSphere(gp_Pnt(3, 7, -2), target).Shape();
      const auto ball = pushFaceTo(session(),
                                   store(session(), sphere),
                                   store(session(), TopExp_Explorer(sphere, TopAbs_FACE).Current()),
                                   store(session(), TopExp_Explorer(other, TopAbs_FACE).Current()),
                                   1e-6,
                                   {},
                                   failureHashBound);
      EXPECT_NEAR(volume(get(session(), ball.resultId)),
                  4 * M_PI * target * target * target / 3,
                  1e-6);
    }
}

TEST(BRepOffsetExt, PushFaceToAcceptsCoincidenceAndRefusesANonparallelReference)
{
  const auto box = BRepPrimAPI_MakeBox(8, 11, 6).Shape();
  const auto lid = facesWhere(box, [](const double* b) { return near(b[2], 6) && near(b[5], 6); });
  ASSERT_EQ(lid.size(), 1u);
  const auto body = store(session(), box), moving = store(session(), lid[0]);
  const auto reference = [&](gp_Dir n) {
    return store(session(),
                 BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 6), n), -2., 2., -2., 2.).Face());
  };
  const auto same =
    pushFaceTo(session(), body, moving, reference(gp_Dir(0, 0, -1)), 1e-6, {}, failureHashBound);
  EXPECT_TRUE(box.IsSame(get(session(), same.resultId)));
  EXPECT_THROW(
    pushFaceTo(session(), body, moving, reference(gp_Dir(0, 1, 3)), 1e-6, {}, failureHashBound),
    Failure);
  EXPECT_THROW(pushFaceTo(session(), body, moving, moving, 1e-6, {}, failureHashBound), Failure);
}
