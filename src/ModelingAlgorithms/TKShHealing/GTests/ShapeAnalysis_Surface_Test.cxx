// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <Geom_BezierSurface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <GeomConvert.hxx>
#include <ShapeAnalysis_Surface.hxx>
#include <Geom_Plane.hxx>
#include <Standard_DomainError.hxx>
#include <gtest/gtest.h>

#include <limits>

TEST(ShapeAnalysis_SurfaceTest, MultiSpanInverseAndGlobalMinimum)
{
  // S(u,v) = (u, v, 4u(1-u)). Refining its representation preserves the analytic oracle.
  NCollection_Array2<gp_Pnt> aPoles(1, 3, 1, 2);
  for (int j = 1; j <= 2; ++j)
  {
    aPoles(1, j) = gp_Pnt(0.0, j - 1, 0.0);
    aPoles(2, j) = gp_Pnt(0.5, j - 1, 2.0);
    aPoles(3, j) = gp_Pnt(1.0, j - 1, 0.0);
  }
  const occ::handle<Geom_BSplineSurface> aSurface =
    GeomConvert::SurfaceToBSplineSurface(new Geom_BezierSurface(aPoles));
  for (int i = 1; i < 16; ++i)
  {
    aSurface->InsertUKnot(i / 16.0, 1, 0.0);
    aSurface->InsertVKnot(i / 16.0, 1, 0.0);
  }

  ShapeAnalysis_Surface aProjector(aSurface);
  const gp_Pnt          aPoint = aSurface->Value(0.25, 0.37);
  const gp_Pnt2d        aUV    = aProjector.ValueOfUV(aPoint, 1.e-9);
  EXPECT_NEAR(aUV.X(), 0.25, 1.e-9);
  EXPECT_NEAR(aUV.Y(), 0.37, 1.e-9);
  EXPECT_NEAR(aProjector.Gap(), aSurface->Value(aUV.X(), aUV.Y()).Distance(aPoint), 1.e-14);

  const gp_Pnt2d aBadSeed(std::numeric_limits<double>::quiet_NaN(), 0.0);
  const gp_Pnt2d aRecovered = aProjector.NextValueOfUV(aBadSeed, aPoint, 1.e-9);
  EXPECT_NEAR(aRecovered.X(), aUV.X(), 1.e-9);
  EXPECT_NEAR(aRecovered.Y(), aUV.Y(), 1.e-9);

  // The midpoint is stationary for this query, with distance 1. The two global
  // minima satisfy (u - 1/2)^2 = 7/32 and have squared distance 15/64.
  const gp_Pnt   aBelow(0.5, 0.37, 0);
  const gp_Pnt2d aClosest = aProjector.ValueOfUV(aBelow, 1.e-9);
  EXPECT_NEAR(aSurface->Value(aClosest.X(), aClosest.Y()).SquareDistance(aBelow), 15.0 / 64, 1.e-9);
  EXPECT_NEAR(aProjector.Gap(), std::sqrt(15.0 / 64), 1.e-9);
}

TEST(ShapeAnalysis_SurfaceTest, NonFiniteQueryIsRejectedBeforeProjection)
{
  ShapeAnalysis_Surface aPlane(new Geom_Plane(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)));
  const double          aNaN = std::numeric_limits<double>::quiet_NaN();
  EXPECT_THROW(aPlane.ValueOfUV(gp_Pnt(0, aNaN, 1), 1.e-6), Standard_DomainError);
  EXPECT_THROW(aPlane.ValueOfUV(gp_Pnt(0, 0, 1), aNaN), Standard_DomainError);
  EXPECT_THROW(aPlane.NextValueOfUV(gp_Pnt2d(0, 0),
                                    gp_Pnt(std::numeric_limits<double>::infinity(), 0, 1),
                                    1.e-6),
               Standard_DomainError);
}
