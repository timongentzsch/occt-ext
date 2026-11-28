// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepAlgoExt_Geometry.hxx>
#include <BRepSkinExt_SweepTranslation.hxx>
#include <GeomAlgoExt_Failure.hxx>

#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakeHalfSpace.hxx>
#include <BRepBuilderAPI_NurbsConvert.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <Geom_BezierCurve.hxx>

#include <gtest/gtest.h>
#include <limits>

using namespace BRepExtTest;

TEST(BRepSkinExt, TranslationOfAnInclinedCylinderAddsItsProjectedAreaTimesTravel)
{
  const gp_Ax2 frame(gp_Pnt(-9, 13, 4), gp_Dir(1, 2, -3));
  for (double r : {0.4, 2.3})
  {
    const double h        = 3.7 * r;
    const auto   cylinder = BRepPrimAPI_MakeCylinder(frame, r, h).Solid();
    const double before   = M_PI * r * r * h;
    for (const gp_Vec& d : {gp_Vec(frame.Direction()) * -r,
                            gp_Vec(frame.XDirection()) * r,
                            gp_Vec(-1.3, 2.4, 4.1) * r})
    {
      const auto   swept = BRepExt::sweepTranslation(cylinder, d);
      const gp_Vec axis(frame.Direction());
      const double expected =
        before + M_PI * r * r * std::abs(d.Dot(axis)) + 2. * r * h * d.Crossed(axis).Magnitude();
      EXPECT_TRUE(BRepCheck_Analyzer(swept).IsValid());
      EXPECT_NEAR(volume(swept), expected, 1e-6 * expected);
    }
    EXPECT_NEAR(volume(cylinder), before, 1e-9 * before);
  }
}

TEST(BRepSkinExt, TranslationOfASphereHasCapsuleAreaAndVolume)
{
  const double r    = 2.5;
  const auto   body = BRepPrimAPI_MakeSphere(gp_Pnt(8, -15, 4), r).Solid();
  const gp_Vec d(-2, 3.5, 4);
  for (const auto& solid : {body, TopoDS::Solid(body.Reversed())})
  {
    const auto swept = BRepExt::sweepTranslation(solid, d);
    EXPECT_TRUE(BRepCheck_Analyzer(swept).IsValid());
    EXPECT_NEAR(volume(swept), M_PI * r * r * (4. * r / 3. + d.Magnitude()), 3e-5);
    EXPECT_NEAR(area(swept), 2. * M_PI * r * (2. * r + d.Magnitude()), 3e-4);
  }
}

TEST(BRepSkinExt, TranslationOfATaperedCylinderMatchesItsProjectedCapsAndSide)
{
  const double h = 7., x = 3.4;
  for (double r0 : {1., 4.})
  {
    const double r1   = 5. - r0;
    const auto   cone = BRepPrimAPI_MakeCone(r0, r1, h).Solid();
    for (double z : {-12., 2.1})
    {
      const auto swept = BRepExt::sweepTranslation(cone, gp_Vec(x, 0, z));
      // Half the unsigned normal flux on a convex boundary is its projected area times travel.
      // On the side, integrate |x cos(u) - z (r1-r0)/h| over u and r(v) over the height.
      const double b = std::abs(z * (r1 - r0) / h);
      const double sides =
        b >= x ? 2. * M_PI * b : 4. * (std::sqrt(x * x - b * b) + b * std::asin(b / x));
      const double expected = M_PI * h * (r0 * r0 + r0 * r1 + r1 * r1) / 3.
                              + M_PI * (r0 * r0 + r1 * r1) * std::abs(z) / 2.
                              + h * (r0 + r1) * sides / 4.;
      EXPECT_TRUE(BRepCheck_Analyzer(swept).IsValid());
      EXPECT_NEAR(volume(swept), expected, 1e-6 * expected);
    }
  }
}

TEST(BRepSkinExt, TranslationOfAnAnnularPrismPreservesTheIntersectionOfItsMovingHoles)
{
  const double    r = 2., outer = 4., h = 3.;
  BRepAlgoAPI_Cut bore(BRepPrimAPI_MakeCylinder(outer, h).Solid(),
                       BRepPrimAPI_MakeCylinder(r, h).Solid());
  const auto      tube = TopoDS::Solid(BRepExt::singleSolid(bore.Shape()));
  for (double travel : {1.3, 4.8})
  {
    const auto   swept = BRepExt::sweepTranslation(tube, gp_Vec(travel, 0, 0));
    const double lens  = travel < 2. * r ? 2. * r * r * std::acos(travel / (2. * r))
                                             - travel * std::sqrt(4. * r * r - travel * travel) / 2.
                                         : 0.;
    EXPECT_NEAR(volume(swept), h * (M_PI * outer * outer + 2. * outer * travel - lens), 3e-5);
    EXPECT_TRUE(BRepCheck_Analyzer(swept).IsValid());
  }
}

TEST(BRepSkinExt, AxialTranslationOfAPointedConeAddsTheProjectionOfItsBase)
{
  const gp_Ax2 frame(gp_Pnt(7, -8, 4), gp_Dir(1, -2, 4));
  const double r = 2.3, h = 4.1;
  for (bool tipFirst : {true, false})
  {
    const auto cone = BRepPrimAPI_MakeCone(frame, tipFirst ? 0. : r, tipFirst ? r : 0., h).Solid();
    for (double travel : {-2.7, 1.4})
    {
      const auto swept = BRepExt::sweepTranslation(cone, gp_Vec(frame.Direction()) * travel);
      EXPECT_NEAR(volume(swept), M_PI * r * r * (h / 3. + std::abs(travel)), 1.e-6);
      EXPECT_TRUE(BRepCheck_Analyzer(swept).IsValid());
    }
  }
}

TEST(BRepSkinExt, TranslationExtendsASkewExtrusionWithACurvedProfileInBothDirections)
{
  // x = 4u, y = 6u(1-u) encloses area 4 with the x axis.
  NCollection_Array1<gp_Pnt> poles(1, 3);
  poles(1)          = gp_Pnt(0, 0, 0);
  poles(2)          = gp_Pnt(2, 3, 0);
  poles(3)          = gp_Pnt(4, 0, 0);
  const auto   arch = BRepBuilderAPI_MakeEdge(new Geom_BezierCurve(poles)).Edge();
  const auto   base = BRepBuilderAPI_MakeEdge(poles(3), poles(1)).Edge();
  const auto   cap  = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(arch, base).Wire()).Face();
  const gp_Vec direction(1., -.7, 3.);
  const auto   body = TopoDS::Solid(BRepPrimAPI_MakePrism(cap, direction).Shape());
  for (double travel : {-.6, 1.25})
  {
    const auto swept = BRepExt::sweepTranslation(body, direction * travel);
    EXPECT_TRUE(BRepCheck_Analyzer(swept).IsValid());
    EXPECT_NEAR(volume(swept), 12. * (1. + std::abs(travel)), 2.e-6);
    // A point strictly inside the original solid belongs to the sweep at both endpoint poses.
    for (double end : {0., travel})
    {
      const auto middle = gp_Pnt(2, .5, 0).Translated(direction * (end + .5));
      EXPECT_EQ(BRepClass3d_SolidClassifier(swept, middle, 1.e-7).State(), TopAbs_IN);
    }
  }
}

TEST(BRepSkinExt, AxialTranslationPreservesThroughHolesAndTheDepthOfBlindPockets)
{
  const double outer = 4., hole = 1.5, height = 7., travel = 3.;
  const auto   stock = BRepPrimAPI_MakeCylinder(outer, height).Solid();
  for (double depth : {3., height})
  {
    const gp_Ax2    bore(gp_Pnt(0, 0, height - depth), gp_Dir(0, 0, 1));
    BRepAlgoAPI_Cut cut(stock, BRepPrimAPI_MakeCylinder(bore, hole, depth + 1.).Solid());
    const auto      body       = TopoDS::Solid(BRepExt::singleSolid(cut.Shape()));
    const auto      made       = BRepExt::sweepTranslation(body, gp_Vec(0, 0, travel));
    const double    holeLength = depth == height ? height + travel : depth;
    EXPECT_TRUE(BRepCheck_Analyzer(made).IsValid());
    EXPECT_NEAR(volume(made),
                M_PI * (outer * outer * (height + travel) - hole * hole * holeLength),
                2.e-6);
  }
}

TEST(BRepSkinExt, TranslationRecognizesPlanarSplineFacesAndPreservesCurvedOnes)
{
  const gp_Ax2 frame(gp_Pnt(-6, 7, -9), gp_Dir(2, 1, -4));
  const auto   box    = BRepPrimAPI_MakeBox(frame, 2., 3., 7.).Solid();
  const auto   spline = TopoDS::Solid(BRepBuilderAPI_NurbsConvert(box, true).Shape());
  const gp_Vec d(3., -1.4, 2.);
  const auto   swept     = BRepExt::sweepTranslation(spline, d);
  const double projected = 21. * std::abs(d.Dot(gp_Vec(frame.XDirection())))
                           + 14. * std::abs(d.Dot(gp_Vec(frame.YDirection())))
                           + 6. * std::abs(d.Dot(gp_Vec(frame.Direction())));
  EXPECT_NEAR(volume(swept), 42. + projected, 2.e-6);
  EXPECT_TRUE(BRepCheck_Analyzer(swept).IsValid());
  const auto sphere = BRepPrimAPI_MakeSphere(2.).Solid();
  const auto curved = TopoDS::Solid(BRepBuilderAPI_NurbsConvert(sphere, true).Shape());
  EXPECT_THROW(BRepExt::sweepTranslation(curved, d), BRepExt::Failure);
}

TEST(BRepSkinExt, TranslationOfARingTorusAgreesWithItsAnnularCrossSections)
{
  const double R = 3.4, r = .9;
  const gp_Ax2 frame(gp_Pnt(9, -3, 11), gp_Dir(2, -1, 4));
  const auto   torus = BRepPrimAPI_MakeTorus(frame, R, r).Solid();
  const double axial = -1.8;
  const auto   along = BRepExt::sweepTranslation(torus, gp_Vec(frame.Direction()) * axial);
  EXPECT_NEAR(volume(along),
              2. * M_PI * M_PI * R * r * r + 4. * M_PI * R * r * std::abs(axial),
              1.e-5);
  for (double travel : {1.4, 6., 10.})
  {
    SCOPED_TRACE(travel);
    const auto swept = BRepExt::sweepTranslation(torus, gp_Vec(frame.XDirection()) * travel);
    // z = r sin(t). The section is the stadium swept by the outer disk minus the lens
    // common to both end holes. Integrate those independent sections by Simpson's rule.
    const int steps = 1024;
    double    sum   = 0.;
    for (int i = 0; i <= steps; ++i)
    {
      const double dz    = r * std::cos(M_PI * (double(i) / steps - .5));
      const double outer = R + dz, inner = R - dz;
      const double lens   = travel < 2. * inner
                              ? 2. * inner * inner * std::acos(travel / (2. * inner))
                                  - .5 * travel * std::sqrt(4. * inner * inner - travel * travel)
                              : 0.;
      const int    weight = i == 0 || i == steps ? 1 : i % 2 ? 4 : 2;
      sum += weight * dz * (M_PI * outer * outer + 2. * outer * travel - lens);
    }
    EXPECT_NEAR(volume(swept), M_PI * sum / (3. * steps), 2.e-5);
    EXPECT_TRUE(BRepCheck_Analyzer(swept).IsValid());
    if (travel == 1.4)
    {
      // Cutting at the equator commutes with transverse motion. The trimmed torus has
      // half the occupied volume, including the rim of its planar annular cap.
      const auto equator =
        BRepBuilderAPI_MakeFace(gp_Pln(frame.Location(), frame.Direction())).Face();
      const auto half =
        BRepPrimAPI_MakeHalfSpace(equator, frame.Location().Translated(gp_Vec(frame.Direction())))
          .Solid();
      BRepAlgoAPI_Common cut(torus, half);
      const auto         upper = TopoDS::Solid(BRepExt::singleSolid(cut.Shape()));
      const auto part = BRepExt::sweepTranslation(upper, gp_Vec(frame.XDirection()) * travel);
      EXPECT_NEAR(volume(part), M_PI * sum / (6. * steps), 2.e-5);
    }
  }
}

TEST(BRepSkinExt, TranslationChecksItsDomainAndKeepsStationarySolids)
{
  const auto ring = BRepPrimAPI_MakeTorus(5, 1).Solid();
  EXPECT_TRUE(BRepExt::sweepTranslation(ring, gp_Vec(0, 0, 0)).IsSame(ring));
  EXPECT_THROW(BRepExt::sweepTranslation({}, gp_Vec(1, 0, 0)), BRepExt::Failure);
  EXPECT_THROW(
    BRepExt::sweepTranslation(ring, gp_Vec(1, std::numeric_limits<double>::infinity(), 0)),
    BRepExt::Failure);
  EXPECT_THROW(BRepExt::sweepTranslation(ring, gp_Vec(1, 0, .5)), BRepExt::Failure);
}
