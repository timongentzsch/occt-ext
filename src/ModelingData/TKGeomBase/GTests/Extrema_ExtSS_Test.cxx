// Copyright (c) 2026 OPEN CASCADE SAS
// Copyright (c) 2026 Timon Gentzsch
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.
//
// Alternatively, this file may be used under the terms of Open CASCADE
// commercial license or contractual agreement.

#include <Extrema_ExtSS.hxx>
#include <Extrema_POnSurf.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Precision.hxx>
#include <Standard_OutOfRange.hxx>
#include <StdFail_NotDone.hxx>
#include <Standard_Real.hxx>
#include <gp_Ax3.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>

TEST(Extrema_ExtSS_Test, Points_ParallelPlanes_Throws)
{
  occ::handle<Geom_Plane> aP1 = new Geom_Plane(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  occ::handle<Geom_Plane> aP2 = new Geom_Plane(gp_Pnt(0, 0, 5), gp_Dir(0, 0, 1));

  GeomAdaptor_Surface aS1(aP1, -10.0, 10.0, -10.0, 10.0);
  GeomAdaptor_Surface aS2(aP2, -10.0, 10.0, -10.0, 10.0);

  Extrema_ExtSS aExt(aS1, aS2, Precision::PConfusion(), Precision::PConfusion());
  ASSERT_TRUE(aExt.IsDone());
  ASSERT_TRUE(aExt.IsParallel());

  ASSERT_EQ(aExt.NbExt(), 1);
  EXPECT_NEAR(std::sqrt(aExt.SquareDistance(1)), 5.0, Precision::Confusion());

  Extrema_POnSurf aPS1, aPS2;
  EXPECT_THROW(aExt.Points(1, aPS1, aPS2), Standard_OutOfRange);
}

TEST(Extrema_ExtSS_Test, Points_SeparatedSpheres_ReturnsExtrema)
{
  occ::handle<Geom_SphericalSurface> aSph1 =
    new Geom_SphericalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 3.0);
  occ::handle<Geom_SphericalSurface> aSph2 =
    new Geom_SphericalSurface(gp_Ax3(gp_Pnt(20, 0, 0), gp_Dir(0, 0, 1)), 5.0);

  GeomAdaptor_Surface aS1(aSph1, 0.0, 2.0 * M_PI, -M_PI_2, M_PI_2);
  GeomAdaptor_Surface aS2(aSph2, 0.0, 2.0 * M_PI, -M_PI_2, M_PI_2);

  Extrema_ExtSS aExt(aS1, aS2, Precision::PConfusion(), Precision::PConfusion());
  ASSERT_TRUE(aExt.IsDone());
  ASSERT_FALSE(aExt.IsParallel());
  ASSERT_GT(aExt.NbExt(), 0);

  Extrema_POnSurf aP1;
  Extrema_POnSurf aP2;
  EXPECT_THROW(aExt.Points(0, aP1, aP2), Standard_OutOfRange);
  EXPECT_THROW(aExt.Points(aExt.NbExt() + 1, aP1, aP2), Standard_OutOfRange);

  double aMinSquareDistance = RealLast();
  for (int anI = 1; anI <= aExt.NbExt(); ++anI)
  {
    Extrema_POnSurf aPS1, aPS2;
    ASSERT_NO_THROW(aExt.Points(anI, aPS1, aPS2));
    EXPECT_NEAR(aPS1.Value().Distance(aPS2.Value()),
                std::sqrt(aExt.SquareDistance(anI)),
                Precision::Confusion());
    if (aExt.SquareDistance(anI) < aMinSquareDistance)
    {
      aMinSquareDistance = aExt.SquareDistance(anI);
    }
  }
  EXPECT_NEAR(std::sqrt(aMinSquareDistance), 12.0, Precision::Confusion());
}

TEST(Extrema_ExtSS_Test, Points_NotDone_Throws)
{
  Extrema_ExtSS   aExt;
  Extrema_POnSurf aP1;
  Extrema_POnSurf aP2;

  ASSERT_FALSE(aExt.IsDone());
  EXPECT_THROW(aExt.Points(1, aP1, aP2), StdFail_NotDone);
}

TEST(Extrema_ExtSS, ParallelStateAndExtremaFollowEachSurface)
{
  for (double scale : {0.25, 1.0, 16.0})
  {
    const double              tol = 1e-9 * scale;
    const GeomAdaptor_Surface plane(new Geom_Plane(gp::XOY()),
                                    -2 * scale,
                                    2 * scale,
                                    -2 * scale,
                                    2 * scale);
    const GeomAdaptor_Surface lifted(new Geom_Plane(gp_Pnt(0, 0, 3 * scale), gp::DZ()),
                                     -2 * scale,
                                     2 * scale,
                                     -2 * scale,
                                     2 * scale);
    const gp_Ax3              axes(gp_Pnt(0, 0, 4 * scale), gp::DX(), gp::DY());
    const GeomAdaptor_Surface sphere(new Geom_SphericalSurface(axes, scale));
    Extrema_ExtSS             extrema;
    extrema.Initialize(plane,
                       plane.FirstUParameter(),
                       plane.LastUParameter(),
                       plane.FirstVParameter(),
                       plane.LastVParameter(),
                       tol);
    extrema.Perform(lifted,
                    lifted.FirstUParameter(),
                    lifted.LastUParameter(),
                    lifted.FirstVParameter(),
                    lifted.LastVParameter(),
                    tol);
    ASSERT_TRUE(extrema.IsDone());
    ASSERT_TRUE(extrema.IsParallel());
    EXPECT_NEAR(extrema.SquareDistance(1), 9 * scale * scale, tol * scale);

    extrema.Perform(sphere,
                    sphere.FirstUParameter(),
                    sphere.LastUParameter(),
                    sphere.FirstVParameter(),
                    sphere.LastVParameter(),
                    tol);
    ASSERT_TRUE(extrema.IsDone());
    EXPECT_FALSE(extrema.IsParallel());
    ASSERT_EQ(extrema.NbExt(), 2);
    const double d1 = extrema.SquareDistance(1), d2 = extrema.SquareDistance(2);
    EXPECT_NEAR(std::min(d1, d2), 9 * scale * scale, tol * scale);
    EXPECT_NEAR(std::max(d1, d2), 25 * scale * scale, tol * scale);
    for (int i = 1; i <= extrema.NbExt(); ++i)
    {
      Extrema_POnSurf onSphere, onPlane;
      extrema.Points(i, onSphere, onPlane);
      EXPECT_NEAR(onSphere.Value().SquareDistance(onPlane.Value()),
                  extrema.SquareDistance(i),
                  tol * scale);
    }
  }
}
