// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>

#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRep_Tool.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <TopExp.hxx>
#include <gtest/gtest.h>

using namespace BRepExtTest;

namespace
{
TopoDS_Face rectangle(double w, double h, double z)
{
  return BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakePolygon(gp_Pnt(0, 0, z),
                                                            gp_Pnt(w, 0, z),
                                                            gp_Pnt(w, h, z),
                                                            gp_Pnt(0, h, z),
                                                            true)
                                   .Wire())
    .Face();
}

TopoDS_Edge edgeAt(const TopoDS_Face& face, double y, double z)
{
  const auto hits = edgesWhere(face, [&](const double* box) {
    return std::abs(box[1] - y) < 1e-5 && std::abs(box[4] - y) < 1e-5 && std::abs(box[2] - z) < 1e-5
           && std::abs(box[5] - z) < 1e-5;
  });
  return hits.size() == 1 ? hits.front() : TopoDS_Edge();
}
} // namespace

TEST(BRepSkinExt, LoftCapsFollowTheirBoundariesAtAllEndOrders)
{
  for (const double scale : {0.5, 1.4})
  {
    const auto a = BRepExt::store(session(), rectangle(20, 30, 0));
    const auto b = BRepExt::store(session(), rectangle(20 * scale, 30 * scale, 10));
    for (const int order : {0, 1, 2})
    {
      const auto  made  = BRepExt::skinBetween(session(), {a, 0, order}, {b, 0, order}, 1e-6);
      const auto& shape = BRepExt::get(session(), made.resultId);
      EXPECT_EQ(shape.ShapeType(), TopAbs_SOLID);
      // Integral of 600 (1 + (scale - 1) z / 10)^2 dz from 0 to 10.
      EXPECT_NEAR(volume(shape), 2000 * (1 + scale + scale * scale), 1e-5);
    }
    EXPECT_THROW(BRepExt::skinBetween(session(), {a, 0, 2, 0.5}, {b}, 1e-6), BRepExt::Failure);
  }
}

TEST(BRepSkinExt, LoftSupportedEndsSetTangentSpeedAndNormalCurvature)
{
  for (const double radius : {4., 9.})
  {
    const double                         w = 1.7 * radius, h = .6 * radius, gap = 2. * radius;
    occ::handle<Geom_CylindricalSurface> cylinder =
      new Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, 0, -radius), gp::DX(), gp::DZ()), radius);
    const auto curved = BRepBuilderAPI_MakeFace(cylinder, 0, .5, 0, w, 1e-7).Face();
    const auto plane = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakePolygon(gp_Pnt(0, gap, h),
                                                                          gp_Pnt(w, gap, h),
                                                                          gp_Pnt(w, gap + h, h + h),
                                                                          gp_Pnt(0, gap + h, h + h),
                                                                          true)
                                                 .Wire())
                         .Face();
    const auto first = edgeAt(curved, 0, 0), last = edgeAt(plane, gap, h);
    ASSERT_FALSE(first.IsNull());
    ASSERT_FALSE(last.IsNull());
    const double           t0 = radius < 5 ? .55 : 1.2, t1 = radius < 5 ? 1.4 : .8;
    const BRepExt::LoftEnd a{BRepExt::store(session(), first),
                             BRepExt::store(session(), curved),
                             2,
                             t0};
    const BRepExt::LoftEnd b{BRepExt::store(session(), last),
                             BRepExt::store(session(), plane),
                             1,
                             t1};
    const auto             made    = BRepExt::skinBetween(session(), a, b, 1e-5);
    const auto             face    = TopoDS::Face(BRepExt::get(session(), made.resultId));
    const auto             surface = BRep_Tool::Surface(face);
    for (double u : {.15, .54, .91})
    {
      gp_Pnt p;
      gp_Vec su, sv, suu, svv, suv;
      surface->D2(u, 0, p, su, sv, suu, svv, suv);
      EXPECT_NEAR(p.Y(), 0., 1e-7);
      EXPECT_NEAR(p.Z(), 0., 1e-7);
      EXPECT_NEAR(sv.Z(), 0., 1e-7);
      EXPECT_NEAR(sv.Y(), std::hypot(gap, h) * t0, 1e-6);
      EXPECT_NEAR(svv.Z() / sv.SquareMagnitude(), -1. / radius, 1e-6);
      surface->D2(u, 1, p, su, sv, suu, svv, suv);
      EXPECT_NEAR(p.Y(), gap, 1e-7);
      EXPECT_NEAR(p.Z(), h, 1e-7);
      EXPECT_NEAR(sv.Y(), sv.Z(), 1e-7);
      EXPECT_NEAR(sv.Magnitude(), std::hypot(gap, h) * t1, 1e-6);
    }
  }
}
