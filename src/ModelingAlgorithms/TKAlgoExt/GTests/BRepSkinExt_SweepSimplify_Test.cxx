// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <gtest/gtest.h>

using namespace BRepExtTest;

namespace
{
uint32_t segment(const gp_Pnt& start, const gp_Pnt& end)
{
  return BRepExt::store(session(),
                        BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(start, end).Edge()).Wire());
}

int planes(const TopoDS_Shape& shape)
{
  int count = 0;
  for (TopExp_Explorer it(shape, TopAbs_FACE); it.More(); it.Next())
    count += BRepAdaptor_Surface(TopoDS::Face(it.Current())).GetType() == GeomAbs_Plane;
  return count;
}
} // namespace

TEST(BRepSkinExt, SweepSimplifyMakesTrimmedPlanesOnObliquePrisms)
{
  const gp_Ax2 axes(gp_Pnt(3, -7, 11), gp_Dir(2, 1, 3));
  auto         point = [&](double x, double y, double z) {
    return axes.Location().Translated(gp_Vec(axes.XDirection()) * x + gp_Vec(axes.YDirection()) * y
                                      + gp_Vec(axes.Direction()) * z);
  };
  for (double w : {4., 9.})
  {
    const double               h = 13, depth = 3;
    BRepBuilderAPI_MakePolygon rectangle;
    for (const auto& p : {point(0, 0, 0),
                          point(w / 2, 0, 0),
                          point(w, 0, 0),
                          point(w, depth, 0),
                          point(0, depth, 0)})
      rectangle.Add(p);
    rectangle.Close();
    const auto            profile = BRepExt::store(session(), rectangle.Wire());
    const auto            path    = segment(point(0, 0, 0), point(0, 0, h));
    BRepExt::SweepOptions o;
    o.solid  = true;
    o.guides = {segment(point(w, 0, 0), point(w + 2, -1, h))};
    for (bool simplify : {false, true})
    {
      o.simplify = simplify;
      const auto& body =
        BRepExt::get(session(), BRepExt::sweep(session(), profile, path, o, 1e-6).resultId);
      ASSERT_EQ(body.ShapeType(), TopAbs_SOLID);
      ASSERT_TRUE(BRepCheck_Analyzer(body).IsValid());
      EXPECT_EQ(planes(body), simplify ? 7 : 2);
      EXPECT_NEAR(volume(body), w * depth * h, 1e-5);
      EXPECT_NEAR(area(body),
                  2 * (w * depth + w * std::hypot(h, 1.) + depth * std::hypot(h, 2.)),
                  1e-5);
      EXPECT_EQ(
        BRepClass3d_SolidClassifier(body, point(w / 2 + 1, depth / 2 - 0.5, h / 2), 1e-6).State(),
        TopAbs_IN);
    }
  }
}

TEST(BRepSkinExt, SweepSimplifyPreservesHelicoidsAndAnalyticCylinders)
{
  for (double r : {2., 5.})
  {
    const double          h       = 12;
    const auto            path    = segment({0, 0, 0}, {0, 0, h});
    const auto            section = segment({0, 0, 0}, {r, 0, 0});
    BRepExt::SweepOptions o;
    o.simplify = true;
    o.twist    = 0.8;
    const auto& sheet =
      BRepExt::get(session(), BRepExt::sweep(session(), section, path, o, 1e-6).resultId);
    EXPECT_EQ(planes(sheet), 0);
    const double k = o.twist / h;
    EXPECT_NEAR(area(sheet), h * (r * std::hypot(1., k * r) + std::asinh(k * r) / k) / 2, 1e-5);
    o.twist = 0;
    o.solid = true;
    const auto circle =
      BRepBuilderAPI_MakeWire(
        BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(0, 0, 0), gp::DZ()), r)).Edge())
        .Wire();
    const auto& cylinder = BRepExt::get(
      session(),
      BRepExt::sweep(session(), BRepExt::store(session(), circle), path, o, 1e-6).resultId);
    EXPECT_EQ(planes(cylinder), 2);
    EXPECT_NEAR(volume(cylinder), M_PI * r * r * h, 1e-5);
  }
}

// One guide carries a straight section along a straight path without turning it: a
// parallelogram, whose area is the length of the cross product of its sides.
TEST(BRepSkinExt, SweepSimplifyFlattensAGuidedParallelogramSheet)
{
  for (double w : {16., 5.})
  {
    const gp_Vec          across(w, 0, 0), along(-3, 3, 20);
    BRepExt::SweepOptions o;
    o.guides = {segment({0.75 * w, 0, 0}, gp_Pnt(0.75 * w, 0, 0).Translated(along))};
    for (bool simplify : {false, true})
    {
      o.simplify        = simplify;
      const auto& sheet = BRepExt::get(session(),
                                       BRepExt::sweep(session(),
                                                      segment({0, 0, 0}, {w, 0, 0}),
                                                      segment({0, 0, 0}, {0, 0, 20}),
                                                      o,
                                                      1e-6)
                                         .resultId);
      ASSERT_TRUE(BRepCheck_Analyzer(sheet).IsValid());
      EXPECT_FALSE(TopExp_Explorer(sheet, TopAbs_SOLID).More());
      EXPECT_EQ(planes(sheet), simplify ? 1 : 0);
      EXPECT_NEAR(area(sheet), across.Crossed(along).Magnitude(), 1e-6);
      for (double t : {0., 0.4, 1.})
        for (double x : {0., w})
        {
          const auto vertex =
            BRepBuilderAPI_MakeVertex(gp_Pnt(x, 0, 0).Translated(along * t)).Vertex();
          EXPECT_LT(BRepExtrema_DistShapeShape(vertex, sheet).Value(), 1e-6);
        }
    }
  }
}
