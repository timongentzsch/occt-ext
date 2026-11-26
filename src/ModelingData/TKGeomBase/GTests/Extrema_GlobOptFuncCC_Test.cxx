// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <Extrema_GlobOptFuncCC.hxx>
#include <Geom2dAdaptor_Curve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Line.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Line.hxx>
#include <gtest/gtest.h>

namespace
{
template <class Curve>
void checkDerivatives(const Curve& a, const Curve& b)
{
  Extrema_GlobOptFuncCCC1 first(a, b);
  Extrema_GlobOptFuncCCC2 second(a, b);
  math_Vector             x(1, 2), gradient(1, 2), firstGradient(1, 2);
  math_Matrix             hessian(1, 2, 1, 2);
  x(1) = 0.7;
  x(2) = 1.25;
  double distance, firstDistance;
  ASSERT_TRUE(first.Values(x, firstDistance, firstGradient));
  ASSERT_TRUE(second.Values(x, distance, gradient, hessian));
  const auto   f = [&](double u, double v) { return a.Value(u).Distance(b.Value(v)); };
  const double u = x(1), v = x(2), h = 1e-4;
  EXPECT_NEAR(distance, f(u, v), 1e-13);
  EXPECT_NEAR(firstDistance, distance, 1e-13);
  EXPECT_NEAR(gradient(1), (f(u + h, v) - f(u - h, v)) / (2 * h), 2e-7);
  EXPECT_NEAR(gradient(2), (f(u, v + h) - f(u, v - h)) / (2 * h), 2e-7);
  for (int i = 1; i <= 2; ++i)
    EXPECT_NEAR(firstGradient(i), gradient(i), 1e-13);
  EXPECT_NEAR(hessian(1, 1), (f(u + h, v) - 2 * distance + f(u - h, v)) / (h * h), 2e-6);
  EXPECT_NEAR(hessian(2, 2), (f(u, v + h) - 2 * distance + f(u, v - h)) / (h * h), 2e-6);
  EXPECT_NEAR(hessian(1, 2),
              (f(u + h, v + h) - f(u + h, v - h) - f(u - h, v + h) + f(u - h, v - h)) / (4 * h * h),
              2e-6);
  EXPECT_EQ(hessian(2, 1), hessian(1, 2));
  x(1) = a.LastParameter() + 1;
  EXPECT_FALSE(first.Values(x, firstDistance, firstGradient));
  EXPECT_FALSE(second.Values(x, distance, gradient, hessian));
}
} // namespace

TEST(Extrema_GlobOptFuncCC, DifferentiatesEuclideanDistanceOnCurvesInTwoAndThreeDimensions)
{
  const GeomAdaptor_Curve a(new Geom_Ellipse(gp_Ax2(gp::Origin(), gp::DZ()), 4, 1.5));
  const GeomAdaptor_Curve b(new Geom_Line(gp_Pnt(1, -2, 3), gp_Dir(1, 2, 1)), -4, 4);
  checkDerivatives(a, b);
  const Geom2dAdaptor_Curve c(new Geom2d_Circle(gp_Ax2d(gp_Pnt2d(0, 0), gp_Dir2d(1, 0)), 3));
  const Geom2dAdaptor_Curve d(new Geom2d_Line(gp_Pnt2d(-2, 1), gp_Dir2d(1, 2)), -4, 4);
  checkDerivatives(c, d);
}

TEST(Extrema_GlobOptFuncCC, CoincidenceHasZeroDistanceAndNoHessian)
{
  const GeomAdaptor_Curve a(new Geom_Line(gp::Origin(), gp::DX()), -1, 1);
  const GeomAdaptor_Curve b(new Geom_Line(gp::Origin(), gp::DY()), -1, 1);
  Extrema_GlobOptFuncCCC2 function(a, b);
  math_Vector             x(1, 2, 0.0), gradient(1, 2);
  math_Matrix             hessian(1, 2, 1, 2);
  double                  distance;
  ASSERT_TRUE(function.Values(x, distance, gradient));
  EXPECT_EQ(distance, 0.);
  EXPECT_EQ(gradient(1), 0.);
  EXPECT_EQ(gradient(2), 0.);
  EXPECT_FALSE(function.Values(x, distance, gradient, hessian));
  x(1) = 1e-8;
  ASSERT_TRUE(function.Values(x, distance, gradient, hessian));
  EXPECT_DOUBLE_EQ(gradient(1), 1.);
  EXPECT_DOUBLE_EQ(hessian(1, 1), 0.);
  EXPECT_NEAR(hessian(2, 2) * distance, 1., 1e-14);
}
