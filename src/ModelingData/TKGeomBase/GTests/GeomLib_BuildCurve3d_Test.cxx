// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <Adaptor3d_CurveOnSurface.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2d_Line.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <GeomLib.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Precision.hxx>
#include <gtest/gtest.h>

TEST(GeomLib_BuildCurve3d, FiniteAndUnboundedCurvesOnACylinder)
{
  const occ::handle<GeomAdaptor_Surface> aCylinder =
    new GeomAdaptor_Surface(new Geom_CylindricalSurface(gp_Ax3(), 3.0));
  const auto curveOnCylinder = [&](const gp_Dir2d& theDirection) {
    return Adaptor3d_CurveOnSurface(
      new Geom2dAdaptor_Curve(new Geom2d_Line(gp_Pnt2d(0.3, 2.0), theDirection)),
      aCylinder);
  };
  const double            aTolerance = 1.e-6;
  double                  aMaxError, anAverageError;
  occ::handle<Geom_Curve> aResult;

  // A finite helix can be approximated over its full parameter interval.
  auto aHelix = curveOnCylinder(gp_Dir2d(3.0, 4.0));
  GeomLib::BuildCurve3d(aTolerance, aHelix, 0.0, 4.0, aResult, aMaxError, anAverageError);
  ASSERT_FALSE(aResult.IsNull());
  for (int i = 0; i <= 16; ++i)
  {
    const double aParam = i / 4.0;
    EXPECT_LE(aResult->Value(aParam).Distance(aHelix.Value(aParam)), aTolerance);
  }

  // A nearly axial helix still has unbounded drift from the generator.
  const double anEnd = Precision::Infinite();
  for (const auto& aDirection : {gp_Dir2d(3.0, 4.0), gp_Dir2d(0.1 * Precision::Angular(), 1.0)})
  {
    auto anOblique = curveOnCylinder(aDirection);
    GeomLib::BuildCurve3d(aTolerance, anOblique, -anEnd, anEnd, aResult, aMaxError, anAverageError);
    EXPECT_TRUE(aResult.IsNull());
  }
  // The exact generator and circle retain their parameter origin and sense.
  for (const auto& aDirection : {gp_Dir2d(0.0, -1.0), gp_Dir2d(-1.0, 0.0)})
  {
    auto anIso = curveOnCylinder(aDirection);
    GeomLib::BuildCurve3d(aTolerance, anIso, -anEnd, anEnd, aResult, aMaxError, anAverageError);
    ASSERT_FALSE(aResult.IsNull());
    for (const double aParam : {-12.0, 0.0, 15.5})
      EXPECT_LE(aResult->Value(aParam).Distance(anIso.Value(aParam)), aTolerance);
  }
}
