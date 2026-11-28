// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <Geom_BezierSurface.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <gtest/gtest.h>

using namespace BRepExtTest;
using namespace BRepExt;

TEST(BRepOffsetExt, ThickenSidesPlacesBothSkinsRelativeToTheOrientedFace)
{
  const auto box = BRepPrimAPI_MakeBox(gp_Pnt(3, -2, 4), 13, 17, 5).Shape();
  const auto lid = facesWhere(box, [](const double* b) { return near(b[2], 9) && near(b[5], 9); });
  ASSERT_EQ(lid.size(), 1u);
  for (const bool reversed : {false, true})
  {
    const auto face =
      store(session(), lid[0].Oriented(reversed ? TopAbs_REVERSED : TopAbs_FORWARD));
    for (const auto extents : {std::pair{2.5, 1.25}, std::pair{0., 1.25}, std::pair{2.5, 0.}})
    {
      const auto [front, back] = extents;
      const auto  made = thickenSides(session(), face, front, back, 1e-6, {}, failureHashBound);
      const auto& wall = get(session(), made.resultId);
      Bnd_Box     bounds;
      BRepBndLib::AddOptimal(wall, bounds, false, false);
      EXPECT_NEAR(bounds.CornerMin().Z(), 9 - (reversed ? front : back), 1e-8);
      EXPECT_NEAR(bounds.CornerMax().Z(), 9 + (reversed ? back : front), 1e-8);
      EXPECT_NEAR(volume(wall), 13 * 17 * (front + back), 1e-7);
      EXPECT_NEAR(area(wall), 2 * (13 * 17 + (13 + 17) * (front + back)), 1e-7);
    }
  }
  EXPECT_NEAR(volume(box), 13 * 17 * 5, 1e-7);
}

TEST(BRepOffsetExt, ThickenSidesOnACylinderTracesTheTwoAnnularBoundaries)
{
  const double r = 8, h = 11, front = 1.75, back = 2.25;
  const auto   cylinder = BRepPrimAPI_MakeCylinder(r, h).Shape();
  const auto   sides =
    facesWhere(cylinder, [h](const double* b) { return near(b[2], 0) && near(b[5], h); });
  ASSERT_EQ(sides.size(), 1u);
  const int   hash = static_cast<int>(TopTools_ShapeMapHasher{}(sides.front()) % failureHashBound);
  const auto  id   = store(session(), sides.front());
  const auto  made = thickenSides(session(), id, front, back, 1e-6, {hash}, failureHashBound);
  const auto& wall = get(session(), made.resultId);
  EXPECT_TRUE(invalidity(wall).empty());
  EXPECT_NEAR(volume(wall), M_PI * h * ((r + front) * (r + front) - (r - back) * (r - back)), 1e-7);
  ASSERT_FALSE(made.history.IsNull());
  EXPECT_TRUE(made.history->IsRemoved(sides.front()));
  ASSERT_EQ(made.history->Generated(sides.front()).Size(), 2);
  EXPECT_EQ(made.deleted, std::vector<int>{hash});
  ASSERT_EQ(made.generated.size(), 4u);
  std::vector<double> radii;
  for (const auto& skin : made.history->Generated(sides.front()))
  {
    BRepAdaptor_Surface support(TopoDS::Face(skin));
    ASSERT_EQ(support.GetType(), GeomAbs_Cylinder);
    radii.push_back(support.Cylinder().Radius());
  }
  std::sort(radii.begin(), radii.end());
  EXPECT_NEAR(radii[0], r - back, 1e-8);
  EXPECT_NEAR(radii[1], r + front, 1e-8);
  EXPECT_THROW(thickenSides(session(), id, front, r, 1e-6, {}, failureHashBound), Failure);
}

TEST(BRepOffsetExt, ThickenSidesJoinsTheWallsOfDoublyCurvedSheets)
{
  const double front = 1.25, back = 0.75;
  // A patch of a sphere between two latitudes over a quarter turn: a spherical shell's share.
  const double R = 9, south = -M_PI / 6, north = M_PI / 4, turn = M_PI / 2;
  TopoDS_Face  patch;
  for (TopExp_Explorer f(BRepPrimAPI_MakeSphere(R, south, north, turn).Shape(), TopAbs_FACE);
       f.More();
       f.Next())
    if (BRepAdaptor_Surface(TopoDS::Face(f.Current())).GetType() == GeomAbs_Sphere)
      patch = TopoDS::Face(f.Current());
  ASSERT_FALSE(patch.IsNull());
  const auto shell =
    thickenSides(session(), store(session(), patch), front, back, 1e-6, {}, failureHashBound);
  EXPECT_TRUE(invalidity(get(session(), shell.resultId)).empty());
  EXPECT_NEAR(volume(get(session(), shell.resultId)),
              turn * (std::sin(north) - std::sin(south))
                * (std::pow(R + front, 3) - std::pow(R - back, 3)) / 3,
              1e-6);

  // A polynomial sheet: the two one-sided walls meet only on the sheet, so their volumes add.
  NCollection_Array2<gp_Pnt> poles(1, 4, 1, 3);
  for (int i = 1; i <= 4; ++i)
    for (int j = 1; j <= 3; ++j)
      poles(i, j) = gp_Pnt(6. * i, 7. * j, 2 * std::sin(1.1 * i) + 1.5 * std::cos(0.7 * j));
  const auto sheet =
    store(session(), BRepBuilderAPI_MakeFace(new Geom_BezierSurface(poles), 1e-7).Face());
  double sides = 0;
  for (const double t : {front, -back})
    sides +=
      volume(get(session(), thicken(session(), sheet, t, 1e-6, {}, failureHashBound).resultId));
  const auto wall = thickenSides(session(), sheet, front, back, 1e-6, {}, failureHashBound);
  EXPECT_TRUE(invalidity(get(session(), wall.resultId)).empty());
  EXPECT_NEAR(volume(get(session(), wall.resultId)), sides, 1e-6);
}

TEST(BRepOffsetExt, ThickenSidesRetainsTheCornerJoinOfAFoldedSheet)
{
  const double x = 9, y = 13, z = 8, front = 1.5, back = 0.75;
  const auto   box   = BRepPrimAPI_MakeBox(x, y, z).Shape();
  const auto   faces = facesWhere(box, [x, z](const double* b) {
    return (near(b[0], x) && near(b[3], x)) || (near(b[2], z) && near(b[5], z));
  });
  ASSERT_EQ(faces.size(), 2u);
  TopoDS_Shell sheet;
  BRep_Builder builder;
  builder.MakeShell(sheet);
  for (const auto& face : faces)
    builder.Add(sheet, face);
  const auto id = store(session(), sheet);
  for (OffsetJoin join : {OffsetJoin::Arc, OffsetJoin::Intersection})
  {
    const auto   made = thickenSides(session(), id, front, back, 1e-6, {}, failureHashBound, join);
    const double corner = join == OffsetJoin::Arc ? M_PI / 4 : 1.;
    EXPECT_NEAR(volume(get(session(), made.resultId)),
                y * ((x + z) * (front + back) + corner * front * front - back * back),
                1e-6);
  }
  TopoDS_Shell disconnected;
  builder.MakeShell(disconnected);
  builder.Add(disconnected, faces[0]);
  gp_Trsf shift;
  shift.SetTranslation(gp_Vec(50, 0, 0));
  builder.Add(disconnected, faces[0].Moved(TopLoc_Location(shift)));
  const auto separate = store(session(), disconnected);
  EXPECT_THROW(thickenSides(session(), separate, front, 0., 1e-6, {}, failureHashBound), Failure);
  EXPECT_THROW(thickenSides(session(), id, 0., 0., 1e-6, {}, failureHashBound), Failure);
  EXPECT_THROW(thickenSides(session(), id, -1., 2., 1e-6, {}, failureHashBound), Failure);
}
