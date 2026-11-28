// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <gtest/gtest.h>

using namespace BRepExtTest;
using namespace BRepExt;

TEST(BRepOffsetExt, HollowByOffsetBuildsEitherWallAndKeepsTheOpeningPlane)
{
  for (const gp_XYZ size : {gp_XYZ(13, 19, 9), gp_XYZ(31, 8, 16)})
  {
    const double       x = size.X(), y = size.Y(), z = size.Z();
    const TopoDS_Shape box  = BRepPrimAPI_MakeBox(x, y, z).Shape();
    const uint32_t     body = store(session(), box);
    const auto         lid =
      facesWhere(box, [z](const double* b) { return near(b[2], z) && near(b[5], z); });
    ASSERT_EQ(lid.size(), 1u);
    const uint32_t top = store(session(), lid.front());
    for (const double d : {-1.25, 0.75})
      for (const bool open : {false, true})
      {
        SCOPED_TRACE(::testing::Message()
                     << x << " by " << y << " by " << z << ", d=" << d << ", open=" << open);
        std::vector<uint32_t> openings;
        if (open)
          openings.push_back(top);
        const auto  made = hollowByOffset(session(), body, openings, d, 1e-6, {}, failureHashBound);
        const auto& wall = get(session(), made.resultId);
        const double shifted = (x + 2 * d) * (y + 2 * d) * (z + (open ? d : 2 * d));
        EXPECT_NEAR(volume(wall), std::abs(shifted - x * y * z), 1e-7);
        EXPECT_TRUE(invalidity(wall).empty());
        Bnd_Box bounds;
        BRepBndLib::AddOptimal(wall, bounds, false, false);
        EXPECT_NEAR(bounds.CornerMin().Z(), -std::max(0., d), 1e-7);
        EXPECT_NEAR(bounds.CornerMax().Z(), z + (open ? 0. : std::max(0., d)), 1e-7);
      }
  }
}

TEST(BRepOffsetExt, ClosedHollowByOffsetUsesTheSignedCylinderRadiusAndHeight)
{
  const double radius = 7., height = 17.;
  const auto   body = store(session(), BRepPrimAPI_MakeCylinder(radius, height).Shape());
  for (const double d : {-1.5, 2.25})
  {
    const auto   made = hollowByOffset(session(), body, {}, d, 1e-6, {}, failureHashBound);
    const double outerMinusInner =
      (radius + d) * (radius + d) * (height + 2 * d) - radius * radius * height;
    EXPECT_NEAR(volume(get(session(), made.resultId)), M_PI * std::abs(outerMinusInner), 1e-7);
  }
}

TEST(BRepOffsetExt, HollowByOffsetReportsInvalidWallAndForeignOpening)
{
  const auto box     = store(session(), BRepPrimAPI_MakeBox(9, 11, 15).Shape());
  const auto other   = BRepPrimAPI_MakeBox(9, 11, 15).Shape();
  const auto foreign = store(session(), TopExp_Explorer(other, TopAbs_FACE).Current());
  EXPECT_THROW(hollowByOffset(session(), box, {}, 0., 1e-6, {}, failureHashBound), Failure);
  EXPECT_THROW(hollowByOffset(session(), box, {foreign}, 1., 1e-6, {}, failureHashBound), Failure);
  EXPECT_THROW(hollowByOffset(session(), box, {}, 1., 1e-6, {}, failureHashBound, true), Failure);
}
