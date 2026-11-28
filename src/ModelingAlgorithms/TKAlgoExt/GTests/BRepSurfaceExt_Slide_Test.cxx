// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepSurfaceExt_Slide.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRep_Tool.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <Geom_BSplineSurface.hxx>
#include <gtest/gtest.h>

namespace
{
using namespace BRepExt;
using BRepExtTest::session;

TopoDS_Face patch(int m, int n, const std::function<gp_Pnt(int, int)>& pole)
{
  NCollection_Array2<gp_Pnt> poles(1, m + 1, 1, n + 1);
  for (int i = 0; i <= m; ++i)
    for (int j = 0; j <= n; ++j)
      poles(i + 1, j + 1) = pole(i, j);
  NCollection_Array1<double> knots(1, 2);
  knots(1) = 0.;
  knots(2) = 1.;
  NCollection_Array1<int> um(1, 2), vm(1, 2);
  um.Init(m + 1);
  vm.Init(n + 1);
  return BRepBuilderAPI_MakeFace(new Geom_BSplineSurface(poles, knots, knots, um, vm, m, n), 1.e-7)
    .Face();
}

Handle(Geom_BSplineSurface) slide(uint32_t                id,
                                  const std::vector<int>& selection,
                                  const SurfacePoleSlide& options)
{
  const auto result = slideSurfacePoles(session(), id, selection, options, 1.e-7);
  return occ::down_cast<Geom_BSplineSurface>(
    BRep_Tool::Surface(TopoDS::Face(get(session(), result.resultId))));
}

TEST(BRepSurfaceExt, SlideSignedDistanceUsesTheChosenHullRayAndGrevilleNormal)
{
  // A tensor-product Bernstein patch with quadratic pole heights. The derivative of the
  // Bernstein average of i^2 is m + 2m(m-1)t. The mixed term averages to mn ts.
  for (int m : {2, 4})
  {
    const int    n = 5 - m + 1;
    const double a = 2. + m, b = 1. + n, c = .07 * m, d = -.06 * n, e = .13;
    const auto   pole = [&](int i, int j) {
      return gp_Pnt(a * i, b * j, c * i * i + d * j * j + e * i * j);
    };
    const auto face = patch(m, n, pole);
    const auto id   = store(session(), face.Reversed());
    for (const auto direction : {PoleDirection::PositiveU,
                                 PoleDirection::NegativeU,
                                 PoleDirection::PositiveV,
                                 PoleDirection::NegativeV,
                                 PoleDirection::Normal})
      for (const double distance : {-.21, .37})
      {
        SurfacePoleSlide request;
        request.direction = direction;
        request.distance  = distance;
        const auto edited = slide(id, {0, 0, 1, 1, m, n}, request);
        for (int i = 0; i <= m; ++i)
          for (int j = 0; j <= n; ++j)
          {
            gp_Pnt expected = pole(i, j);
            if ((i == 0 && j == 0) || (i == 1 && j == 1) || (i == m && j == n))
            {
              const int nextU = i == m || (direction == PoleDirection::NegativeU && i > 0) ? -1 : 1;
              const int nextV = j == n || (direction == PoleDirection::NegativeV && j > 0) ? -1 : 1;
              gp_Vec    ray;
              switch (direction)
              {
                case PoleDirection::PositiveU:
                case PoleDirection::NegativeU:
                  ray = gp_Vec(a, 0, c * (2 * i + nextU) + e * j);
                  if (direction == PoleDirection::NegativeU)
                    ray.Reverse();
                  break;
                case PoleDirection::PositiveV:
                case PoleDirection::NegativeV:
                  ray = gp_Vec(0, b, d * (2 * j + nextV) + e * i);
                  if (direction == PoleDirection::NegativeV)
                    ray.Reverse();
                  break;
                case PoleDirection::Normal:
                  ray = gp_Vec(a, 0, c * (1. + 2. * (m - 1) * i / m) + e * j)
                          .Crossed(gp_Vec(0, b, d * (1. + 2. * (n - 1) * j / n) + e * i));
                  break;
              }
              expected.Translate(ray.Normalized() * distance);
            }
            EXPECT_LT(edited->Pole(i + 1, j + 1).Distance(expected), 1.e-10);
          }
      }
    EXPECT_LT(occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(face))
                ->Pole(2, 2)
                .Distance(pole(1, 1)),
              1.e-12);
  }
}

TEST(BRepSurfaceExt, SlideScopesApplySeparateLinearRadiiFromTheActivePole)
{
  for (const int m : {3, 4})
  {
    const int  n    = 6 - m;
    const auto pole = [&](int i, int j) { return gp_Pnt(3 * i, 4 * j, 2. * m); };
    const auto id   = store(session(), patch(m, n, pole));
    for (const auto scope : {PoleScope::None, PoleScope::Selected, PoleScope::All})
      for (const double radiusV : {0., 4.})
      {
        SurfacePoleSlide options;
        options.scope         = scope;
        options.direction     = PoleDirection::Normal;
        options.distance      = -.8;
        options.linearRadiusU = 2.;
        options.linearRadiusV = radiusV;
        const auto edited     = slide(id, {0, 0, 2, 1, 1, 1}, options);
        for (int i = 0; i <= m; ++i)
          for (int j = 0; j <= n; ++j)
          {
            const bool selected = (i == 0 && j == 0) || ((i == 1 || i == 2) && j == 1);
            double     weight   = selected ? 1. : 0.;
            if (scope == PoleScope::All || (scope == PoleScope::Selected && selected))
            {
              const double u[] = {.5, 1., .5, 0., 0.}, v[] = {.75, 1., .75, .5};
              weight = u[i] * (radiusV == 0. ? double(j == 1) : v[j]);
            }
            EXPECT_LT(edited->Pole(i + 1, j + 1)
                        .Distance(pole(i, j).Translated(gp_Vec(0, 0, -.8 * weight))),
                      1.e-11);
          }
      }
  }
}

TEST(BRepSurfaceExt, SlideMirrorUsesEachConstructionAxisAndSymmetricDisplacements)
{
  const gp_Ax2 frames[] = {gp_Ax2(), gp_Ax2(gp_Pnt(7, -3, 11), gp_Dir(1, 2, 3), gp_Dir(2, -1, 0))};
  for (const auto& frame : frames)
    for (const auto mirror : {PoleMirror::X, PoleMirror::Y, PoleMirror::Z})
    {
      const gp_Vec axial(mirror == PoleMirror::X   ? frame.XDirection()
                         : mirror == PoleMirror::Y ? frame.YDirection()
                                                   : frame.Direction());
      const gp_Vec across(mirror == PoleMirror::X   ? frame.YDirection()
                          : mirror == PoleMirror::Y ? frame.Direction()
                                                    : frame.XDirection());
      const auto   pole = [&](int i, int j) {
        return frame.Location().Translated(axial * (2. * (i - 2)) + across * (3. * j));
      };
      const auto       id = store(session(), patch(4, 2, pole));
      SurfacePoleSlide request;
      request.distance          = .4;
      request.mirror            = mirror;
      request.constructionPlane = frame;
      request.scope             = PoleScope::All;
      request.linearRadiusU     = 4.;
      const auto   edited       = slide(id, {0, 1}, request);
      const double dx[]         = {.4, .3, 0., -.3, -.4};
      for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 3; ++j)
          EXPECT_LT(edited->Pole(i + 1, j + 1)
                      .Distance(pole(i, j).Translated(axial * (j == 1 ? dx[i] : 0.))),
                    1.e-10);
      request.scope     = PoleScope::None;
      request.direction = PoleDirection::PositiveV;
      const auto pair   = slide(id, {1, 0}, request);
      for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 3; ++j)
          EXPECT_LT(
            pair->Pole(i + 1, j + 1)
              .Distance(pole(i, j).Translated(across * (j == 0 && (i == 1 || i == 3) ? .4 : 0.))),
            1.e-10);
    }
}

TEST(BRepSurfaceExt, SlideRefusesMalformedSelectionsAndUnpairedReflections)
{
  const auto id =
    store(session(), patch(2, 3, [](int i, int j) { return gp_Pnt(2 * i, 3 * j, 0); }));
  SurfacePoleSlide options;
  options.distance = .1;
  for (const std::vector<int> selection : {std::vector<int>{}, {1}, {-1, 0}, {0, 4}, {0, 1, 0, 1}})
    EXPECT_THROW(slide(id, selection, options), Failure);
  options.linearRadiusV = -1.;
  EXPECT_THROW(slide(id, {0, 0}, options), Failure);
  options.linearRadiusV = 0.;
  options.mirror        = PoleMirror::X;
  try
  {
    slide(id, {1, 1}, options);
    FAIL() << "A positive-X pole has no reflected partner on this face";
  }
  catch (const Failure& failure)
  {
    EXPECT_EQ(failure.reason, unsupported_geometry);
  }
}
} // namespace
