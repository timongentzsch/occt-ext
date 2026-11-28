// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <Geom_BezierSurface.hxx>

#include <gtest/gtest.h>

using namespace BRepExt;
using namespace BRepExtTest;

namespace
{
// A box from the origin and its top face, stored.
struct Lidded
{
  TopoDS_Shape box;
  uint32_t     body, lid;

  Lidded(double x, double y, double z)
      : box(BRepPrimAPI_MakeBox(x, y, z).Shape()),
        body(store(session(), box))
  {
    const auto top =
      facesWhere(box, [z](const double* b) { return near(b[2], z) && near(b[5], z); });
    EXPECT_EQ(top.size(), 1u);
    lid = store(session(), top.front());
  }
};
} // namespace

TEST(BRepOffsetExt, MatchFaceToATiltedPlaneEndsThePrismOnThatPlane)
{
  const double rise = 1.5, sx = 0.07, sy = -0.11;
  for (const auto size : {gp_XYZ(12, 17, 8), gp_XYZ(23, 9, 11)})
    for (const bool facingDown : {false, true})
    {
      const double x = size.X(), y = size.Y(), z = size.Z();
      SCOPED_TRACE(::testing::Message() << x << " by " << y << " down=" << facingDown);
      const Lidded given(x, y, z);
      // The plane z = z0 + rise + sx X + sy Y; its small face lies far outside the footprint.
      const gp_Dir normal(facingDown ? sx : -sx, facingDown ? sy : -sy, facingDown ? -1 : 1);
      const auto   reference =
        BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, z + rise), normal), 40., 42., -50., -48.)
          .Face();
      const auto  made  = matchFace(session(),
                                    given.body,
                                    given.lid,
                                    store(session(), reference),
                                    1e-6,
                                    {},
                                    failureHashBound);
      const auto& solid = get(session(), made.resultId);
      EXPECT_TRUE(invalidity(solid).empty());
      EXPECT_NEAR(volume(solid), x * y * (z + rise + sx * x / 2 + sy * y / 2), 1e-6);
      const auto lid = facesWhere(solid, [z](const double* b) { return b[2] > z / 2; });
      ASSERT_EQ(lid.size(), 1u);
      EXPECT_NEAR(area(lid.front()), x * y * std::sqrt(1 + sx * sx + sy * sy), 1e-6);
    }
}

TEST(BRepOffsetExt, MatchFaceToAPlaneCutsACylinderAtItsCentreHeight)
{
  const double r = 5, h = 12, rise = 2, slope = 0.2, tolerance = 1e-6;
  const auto   cylinder = BRepPrimAPI_MakeCylinder(r, h).Shape();
  const auto   top =
    facesWhere(cylinder, [h](const double* b) { return near(b[2], h) && near(b[5], h); });
  ASSERT_EQ(top.size(), 1u);
  const auto reference =
    BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, h + rise), gp_Dir(-slope, 0, 1)), 40, 42, 0, 2)
      .Face();
  const auto  made  = matchFace(session(),
                                store(session(), cylinder),
                                store(session(), top.front()),
                                store(session(), reference),
                                tolerance,
                                {},
                                failureHashBound);
  const auto& solid = get(session(), made.resultId);
  EXPECT_TRUE(invalidity(solid).empty());
  // A plane's mean height over a disc is its height at the centre. The elliptical rim is fitted
  // to the tolerance, so the lid may differ by the rim's length times it and the body by the
  // wall's area times it.
  const double rim = 2 * M_PI * r * std::sqrt(1 + slope * slope);
  EXPECT_NEAR(volume(solid), M_PI * r * r * (h + rise), rim * (h + rise + slope * r) * tolerance);
  const auto lid = facesWhere(solid, [h](const double* b) { return b[2] > h / 2; });
  ASSERT_EQ(lid.size(), 1u);
  EXPECT_NEAR(area(lid.front()), M_PI * r * r * std::sqrt(1 + slope * slope), rim * tolerance);
}

TEST(BRepOffsetExt, MatchFaceToASplineSurfaceFillsThePrismUnderIt)
{
  for (const auto size : {gp_XYZ(14, 9, 6), gp_XYZ(7, 20, 4)})
    for (const bool reversed : {false, true})
    {
      const double x = size.X(), y = size.Y(), z = size.Z();
      SCOPED_TRACE(::testing::Message() << x << " by " << y << " reversed=" << reversed);
      const Lidded               given(x, y, z);
      NCollection_Array2<gp_Pnt> poles(1, 4, 1, 3);
      double                     sum = 0;
      for (int i = 1; i <= 4; ++i)
        for (int j = 1; j <= 3; ++j)
        {
          const double height = z + 1 + 0.8 * std::sin(1.1 * i) + 0.5 * std::cos(0.7 * j);
          poles(i, j)         = gp_Pnt(x * (i - 1) / 3, y * (j - 1) / 2, height);
          sum += height;
        }
      Handle(Geom_BezierSurface) graph = new Geom_BezierSurface(poles);
      if (reversed)
        graph->UReverse();
      const auto  reference = BRepBuilderAPI_MakeFace(graph, 1e-7).Face();
      const auto  made      = matchFace(session(),
                                        given.body,
                                        given.lid,
                                        store(session(), reference),
                                        1e-6,
                                        {},
                                        failureHashBound);
      const auto& solid     = get(session(), made.resultId);
      EXPECT_TRUE(invalidity(solid).empty());
      // Evenly spaced poles make the patch a graph over the footprint, and the integral of a
      // tensor-product Bernstein graph is the mean pole height times the footprint.
      EXPECT_NEAR(volume(solid), x * y * sum / 12, 1e-5);
      const auto lid = facesWhere(solid, [z](const double* b) { return b[2] > z / 2; });
      ASSERT_EQ(lid.size(), 1u);
      for (TopExp_Explorer corner(lid.front(), TopAbs_VERTEX); corner.More(); corner.Next())
        EXPECT_LT(BRepExtrema_DistShapeShape(corner.Current(), reference).Value(), 1e-7);
    }
}

// Faces that their body holds reversed: a box's bottom and a drilled hole.
TEST(BRepOffsetExt, MatchFaceKeepsTheMaterialSideOfAReversedFace)
{
  const double x = 12, y = 17, z = 8, drop = 1, sx = 0.1, sy = -0.05;
  const auto   box = BRepPrimAPI_MakeBox(x, y, z).Shape();
  const auto   bottom =
    facesWhere(box, [](const double* b) { return near(b[2], 0) && near(b[5], 0); });
  ASSERT_EQ(bottom.size(), 1u);
  ASSERT_EQ(bottom.front().Orientation(), TopAbs_REVERSED);
  const auto body = store(session(), box), moving = store(session(), bottom.front());
  for (const double facing : {1., -1.})
  {
    // The plane z = -drop - sx X - sy Y, seen from either side.
    const gp_Dir normal(facing * sx, facing * sy, facing);
    const auto   reference =
      BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, -drop), normal), 40., 42., -50., -48.).Face();
    const auto made =
      matchFace(session(), body, moving, store(session(), reference), 1e-6, {}, failureHashBound);
    EXPECT_TRUE(invalidity(get(session(), made.resultId)).empty());
    EXPECT_NEAR(volume(get(session(), made.resultId)),
                x * y * (z + drop + sx * x / 2 + sy * y / 2),
                1e-6);
  }

  const double r = 3, depth = 5;
  const auto   drilled =
    BRepAlgoAPI_Cut(
      BRepPrimAPI_MakeBox(20, 14, depth).Shape(),
      BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(9, 7, -1), gp_Dir(0, 0, 1)), r, depth + 2).Shape())
      .Shape();
  TopoDS_Face hole;
  for (TopExp_Explorer f(drilled, TopAbs_FACE); f.More(); f.Next())
    if (BRepAdaptor_Surface(TopoDS::Face(f.Current())).GetType() == GeomAbs_Cylinder)
      hole = TopoDS::Face(f.Current());
  ASSERT_FALSE(hole.IsNull());
  ASSERT_EQ(hole.Orientation(), TopAbs_REVERSED);
  const auto plate = store(session(), drilled), bore = store(session(), hole);
  for (const double target : {4.5, 2.})
  {
    // Coaxial, the other way up and elsewhere along the axis.
    BRepPrimAPI_MakeCylinder other(gp_Ax2(gp_Pnt(9, 7, 40), gp_Dir(0, 0, -1)), target, 2.);
    const auto               made =
      matchFace(session(), plate, bore, store(session(), other.Face()), 1e-6, {}, failureHashBound);
    EXPECT_NEAR(volume(get(session(), made.resultId)),
                20 * 14 * depth - M_PI * target * target * depth,
                1e-6);
  }
}

TEST(BRepOffsetExt, MatchFaceToAParallelPlaneIsThePushWithItsGrowAndOtherSupportsAreRefused)
{
  const double x = 8, y = 11, z = 6, to = 9.5;
  const Lidded given(x, y, z);
  const auto   parallel = store(
    session(),
    BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(30, 30, to), gp_Dir(0, 0, -1)), -1., 1., -1., 1.).Face());
  for (const FaceGrow grow : {FaceGrow::None, FaceGrow::Fixed, FaceGrow::Moving})
  {
    const auto made =
      matchFace(session(), given.body, given.lid, parallel, 1e-6, {}, failureHashBound, grow);
    EXPECT_NEAR(volume(get(session(), made.resultId)), x * y * to, 1e-7);
  }
  BRepPrimAPI_MakeCylinder side(gp_Ax2(gp_Pnt(4, 0, 30), gp_Dir(0, 1, 0)), 25., y);
  EXPECT_THROW(matchFace(session(),
                         given.body,
                         given.lid,
                         store(session(), side.Face()),
                         1e-6,
                         {},
                         failureHashBound),
               Failure);
  // This plane leaves the box through its bottom: the lid's far edge would pass the corners.
  const auto through = store(
    session(),
    BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, z), gp_Dir(1, 0, 1)), -1., 1., -1., 1.).Face());
  EXPECT_THROW(matchFace(session(), given.body, given.lid, through, 1e-6, {}, failureHashBound),
               Failure);
  EXPECT_THROW(matchFace(session(), given.body, given.lid, given.lid, 1e-6, {}, failureHashBound),
               Failure);
  EXPECT_THROW(matchFace(session(), given.body, given.lid, parallel, 0., {}, failureHashBound),
               Failure);
}
