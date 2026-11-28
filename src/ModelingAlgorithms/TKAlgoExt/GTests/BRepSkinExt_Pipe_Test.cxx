// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <TopoDS_Iterator.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>
#include <gtest/gtest.h>

using namespace BRepExtTest;

namespace
{
constexpr double tol = 1.e-6;

uint32_t line(const gp_Pnt& a, const gp_Pnt& b)
{
  return BRepExt::store(session(), BRepBuilderAPI_MakeEdge(a, b).Edge());
}

TopoDS_Shape built(const std::vector<uint32_t>& paths, const BRepExt::PipeOptions& options)
{
  return BRepExt::get(session(), BRepExt::pipe(session(), paths, options, tol).resultId);
}

TopAbs_State classify(const TopoDS_Shape& shape, const gp_Pnt& point)
{
  return BRepClass3d_SolidClassifier(shape, point, tol).State();
}
} // namespace

TEST(BRepSkinExt, PipeSignedWallAndTaperFollowTheTwoRadii)
{
  const gp_Pnt at(13, -7, 11);
  const gp_Dir axis(2, 3, -6), side(3, -2, 0);
  for (const double radius : {2.75, 7.})
    for (const double wall : {-0.7, 1.3})
    {
      BRepExt::PipeOptions o;
      o.diameter        = 2 * radius;
      o.thickness       = wall;
      o.start           = 0.125;
      o.end             = 0.875;
      o.scale           = radius < 4 ? 0.6 : 1.4;
      const double full = 18, h = full * (o.end - o.start);
      const auto   body = built({line(at, at.Translated(gp_Vec(axis) * full))}, o);
      ASSERT_EQ(body.ShapeType(), TopAbs_SOLID);
      ASSERT_TRUE(BRepCheck_Analyzer(body).IsValid());
      const double r = std::min(radius, radius + wall), R = std::max(radius, radius + wall);
      const double expected = M_PI * (R * R - r * r) * h * (1 + o.scale + o.scale * o.scale) / 3;
      EXPECT_NEAR(volume(body), expected, 1.e-6 * expected);
      for (double u : {0.17, 0.58, 0.92})
      {
        const double s      = 1 + (o.scale - 1) * u;
        const gp_Pnt centre = at.Translated(gp_Vec(axis) * (full * o.start + u * h));
        auto         point  = [&](double d) { return centre.Translated(gp_Vec(side) * (d * s)); };
        EXPECT_EQ(classify(body, point(r - 0.1)), TopAbs_OUT);
        EXPECT_EQ(classify(body, point((r + R) / 2)), TopAbs_IN);
        EXPECT_EQ(classify(body, point(R + 0.1)), TopAbs_OUT);
      }
    }
}

TEST(BRepSkinExt, PipePolygonsCarryStartAngleAndTwistAlongArcLength)
{
  for (const int n : {3, 7})
  {
    BRepExt::PipeOptions o;
    o.vertexCount        = n;
    o.diameter           = 8;
    o.referenceDirection = {0, 1, 1}; // its projection points along +Y
    o.angle              = -0.28;
    o.twist              = n == 3 ? 0.77 : -0.63;
    o.scale              = 1.25;
    const double h = 12, r = o.diameter / 2;
    const auto   body = built({line({0, 0, 0}, {0, 0, h})}, o);
    ASSERT_EQ(body.ShapeType(), TopAbs_SOLID);
    const double polygonArea = n * r * r * std::sin(2 * M_PI / n) / 2;
    EXPECT_NEAR(volume(body), polygonArea * h * (1 + o.scale + o.scale * o.scale) / 3, 1.e-4);
    for (double t : {0., 0.25, 0.6, 1.})
    {
      const double phi = M_PI / 2 + o.angle + t * o.twist;
      const double d   = r * (1 + t * (o.scale - 1));
      EXPECT_EQ(classify(body, {d * std::cos(phi), d * std::sin(phi), t * h}), TopAbs_ON);
    }
  }
}

TEST(BRepSkinExt, PipePolygonWallIsPerpendicularToEachSide)
{
  for (int n : {4, 5})
  {
    BRepExt::PipeOptions o;
    o.vertexCount  = n;
    o.diameter     = 9;
    o.thickness    = 1.1;
    const double h = 15, a = o.diameter / 2 * std::cos(M_PI / n);
    const auto   solid = built({line({0, 0, 0}, {0, 0, h})}, o);
    const double expected =
      n * std::tan(M_PI / n) * ((a + o.thickness) * (a + o.thickness) - a * a) * h;
    EXPECT_NEAR(volume(solid), expected, 1.e-6 * expected);
  }
}

TEST(BRepSkinExt, PipeMultipleArcsHavePappusVolumeAndFollowOrientedTrim)
{
  for (const double R : {9., 18.})
  {
    const gp_Circ        arc(gp_Ax2(gp_Pnt(0, 0, 0), gp::DZ(), gp::DX()), R);
    auto                 edge = BRepBuilderAPI_MakeEdge(arc, 0., M_PI / 2).Edge();
    BRepExt::PipeOptions o;
    o.diameter = 3;
    o.start    = 0.1;
    o.end      = 0.55;
    const auto bodies =
      built({BRepExt::store(session(), edge), BRepExt::store(session(), edge.Reversed())}, o);
    ASSERT_EQ(bodies.ShapeType(), TopAbs_COMPOUND);
    TopoDS_Iterator it(bodies);
    for (bool reversed : {false, true})
    {
      ASSERT_TRUE(it.More());
      const auto& solid = it.Value();
      ASSERT_EQ(solid.ShapeType(), TopAbs_SOLID);
      const double expected = M_PI * 2.25 * R * M_PI / 2 * (o.end - o.start);
      EXPECT_NEAR(volume(solid), expected, 1.e-5 * expected);
      const double ang = (reversed ? 0.9 : 0.1) * M_PI / 2;
      EXPECT_EQ(classify(solid, {R * std::cos(ang), R * std::sin(ang), 0}), TopAbs_ON);
      it.Next();
    }
    EXPECT_FALSE(it.More());
  }
}

TEST(BRepSkinExt, PipeCustomFaceRetainsHoleAndPlacementAcrossPaths)
{
  const gp_Ax2            frame(gp_Pnt(3, 6, -2), gp::DZ(), gp::DX());
  BRepBuilderAPI_MakeFace face(gp_Pln(frame), -3., 6., -2., 4.);
  const gp_Ax2            hole(frame.Location().Translated(gp_Vec(2, 1, 0)), gp::DZ(), gp::DX());
  auto ring = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(hole, 1.)).Edge()).Wire();
  face.Add(TopoDS::Wire(ring.Reversed()));
  BRepExt::PipeOptions o;
  o.customProfile      = BRepExt::store(session(), face.Face());
  o.referenceDirection = {1, 0, 0};
  const gp_Pnt b(15, 1, 2);
  const auto   bodies = built({line(frame.Location(), frame.Location().Translated(gp_Vec(0, 0, 8))),
                               line(b, b.Translated(gp_Vec(0, 12, 0)))},
                              o);
  TopoDS_Iterator it(bodies);
  for (double h : {8., 12.})
  {
    ASSERT_TRUE(it.More());
    EXPECT_TRUE(BRepCheck_Analyzer(it.Value()).IsValid());
    EXPECT_NEAR(volume(it.Value()), (9 * 6 - M_PI) * h, 1.e-5);
    const gp_Pnt inside = h == 8 ? gp_Pnt(2, 5, 2) : gp_Pnt(14, 7, 3);
    const gp_Pnt empty  = h == 8 ? gp_Pnt(5, 7, 2) : gp_Pnt(17, 7, 1);
    EXPECT_EQ(classify(it.Value(), inside), TopAbs_IN);
    EXPECT_EQ(classify(it.Value(), empty), TopAbs_OUT);
    it.Next();
  }
  EXPECT_FALSE(it.More());
}

TEST(BRepSkinExt, PipeOpenCustomCurveMakesASheetAndRejectsAWall)
{
  const auto           spine = line({2, 3, 5}, {2, 3, 17});
  BRepExt::PipeOptions o;
  for (double len : {2., 6.})
  {
    o.customProfile  = line({1, 1, 5}, {1 + len, 1, 5});
    const auto sheet = built({spine}, o);
    EXPECT_FALSE(TopExp_Explorer(sheet, TopAbs_SOLID).More());
    EXPECT_NEAR(area(sheet), 12 * len, tol);
    o.thickness = 1;
    EXPECT_THROW(built({spine}, o), BRepExt::Failure);
    o.thickness = 0;
  }
}

TEST(BRepSkinExt, PipeRefusesInvalidProfilesAndIntervals)
{
  BRepExt::PipeOptions o;
  const auto           spine = line({0, 0, 0}, {0, 0, 8});
  EXPECT_THROW(built({}, o), BRepExt::Failure);
  o.vertexCount = 2;
  EXPECT_THROW(built({spine}, o), BRepExt::Failure);
  o.vertexCount = 0;
  o.thickness   = -1;
  EXPECT_THROW(built({spine}, o), BRepExt::Failure);
  o.thickness = 0;
  o.start     = 0.8;
  o.end       = 0.3;
  EXPECT_THROW(built({spine}, o), BRepExt::Failure);
  o.start         = 0;
  o.customProfile = line({1, 0, 7}, {2, 0, 7});
  EXPECT_THROW(built({spine}, o), BRepExt::Failure);
}

TEST(BRepSkinExt, PipeWallOfAPerforatedFaceIncludesTheHoleBoundary)
{
  const gp_Ax2            plane(gp_Pnt(1, -2, 3), gp::DZ(), gp::DX());
  BRepBuilderAPI_MakeFace face(gp_Pln(plane), -6., 6., -5., 5.);
  const gp_Ax2            hole(gp_Pnt(2, 0, 3), gp::DZ(), gp::DX());
  const auto              circle =
    BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(hole, 2)).Edge()).Wire();
  face.Add(TopoDS::Wire(circle.Reversed()));
  BRepExt::PipeOptions o;
  o.customProfile = BRepExt::store(session(), face.Face());
  const auto path = line(plane.Location(), plane.Location().Translated(gp_Vec(0, 0, 8)));
  for (double t : {0.5, -0.35, -0.7})
  {
    o.thickness        = t;
    o.scale            = 1.25;
    const auto   rings = built({path}, o);
    const double r = 2 - t, d = 5 + t - 2; // offset hole radius and distance to the upper side
    const double overlap = r > d ? r * r * std::acos(d / r) - d * std::sqrt(r * r - d * d) : 0.;
    EXPECT_EQ(rings.ShapeType(), overlap > 0 ? TopAbs_SOLID : TopAbs_COMPOUND);
    const double areaChange = (12 + 2 * t) * (10 + 2 * t) - 120 + M_PI * (4 - r * r);
    EXPECT_NEAR(volume(rings),
                (std::abs(areaChange) - overlap) * 8 * (1 + o.scale + o.scale * o.scale) / 3,
                1.e-5);
    const double u = 0.5, s = 1 + (o.scale - 1) * u;
    const gp_Pnt material = plane.Location().Translated(gp_Vec((1 + 2 - t / 2) * s, 2 * s, 8 * u));
    bool         contains = false;
    for (TopExp_Explorer it(rings, TopAbs_SOLID); it.More(); it.Next())
      contains |= classify(it.Current(), material) == TopAbs_IN;
    EXPECT_TRUE(contains);
  }
}

TEST(BRepSkinExt, PipeFullClosedPathIsATorus)
{
  for (double radius : {6., 12.})
  {
    const gp_Ax2         axis(gp_Pnt(3, 2, -1), gp_Dir(1, 2, 3));
    const auto           circle = BRepBuilderAPI_MakeEdge(gp_Circ(axis, radius)).Edge();
    const auto           path   = BRepExt::store(session(), circle);
    BRepExt::PipeOptions o;
    o.diameter = 2.5;
    auto body  = built({path}, o);
    ASSERT_EQ(body.ShapeType(), TopAbs_SOLID);
    EXPECT_NEAR(volume(body), 2 * M_PI * M_PI * radius * 1.25 * 1.25, 1.e-5);
    o.scale = 0.8;
    EXPECT_THROW(built({path}, o), BRepExt::Failure);
  }
}
