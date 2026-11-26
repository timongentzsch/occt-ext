// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <Extrema_ExtSS.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <gtest/gtest.h>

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
