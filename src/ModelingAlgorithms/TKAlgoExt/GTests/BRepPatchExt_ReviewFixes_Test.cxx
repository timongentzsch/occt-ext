// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <gtest/gtest.h>

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>

namespace
{
using namespace BRepExt;
using namespace BRepExtTest;

TEST(BRepPatchExt, PlanarPatchUsesRequestedSupportAngle)
{
  const gp_Pnt corners[] = {{0, 0, 0}, {5, 0, 0}, {5, 3, 0}, {0, 3, 0}};
  std::vector<uint32_t> rim;
  for (int i = 0; i < 4; ++i)
    rim.push_back(store(session(), BRepBuilderAPI_MakeEdge(corners[i], corners[(i + 1) % 4]).Edge()));
  const double angle = 0.5 * M_PI / 180.;
  const gp_Pln support(gp::Origin(), gp_Dir(0., -std::sin(angle), std::cos(angle)));
  const auto face = store(session(), BRepBuilderAPI_MakeFace(support, -8., 8., -8., 8.).Face());
  const auto fill = [&](double degrees) {
    return patch(session(), rim, {face, 0, 0, 0}, {1, 0, 0, 0}, {}, {}, 1.e-5, degrees,
                 .1, PatchMethod::Planar);
  };
  EXPECT_THROW(fill(.25), Failure);
  const auto result = TopoDS::Face(get(session(), fill(1.).evolution.resultId));
  ASSERT_EQ(BRepAdaptor_Surface(result).GetType(), GeomAbs_Plane);
  EXPECT_NEAR(area(result), 15., 1.e-8);
}
} // namespace
