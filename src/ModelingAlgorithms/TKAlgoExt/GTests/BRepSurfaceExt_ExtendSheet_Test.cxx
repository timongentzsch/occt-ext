// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>
#include <gtest/gtest.h>

using namespace BRepExtTest;

namespace
{
TopoDS_Face trapezoid(double height, double holeRadius)
{
  const gp_Pln               plane(gp::XOY());
  BRepBuilderAPI_MakePolygon outer({0, 0, 0}, {12, 0, 0}, {12, height, 0}, {2, height, 0}, true);
  BRepBuilderAPI_MakeFace    face(plane, outer.Wire());
  const gp_Circ              hole(gp_Ax2({6, height / 2, 0}, gp::DZ()), holeRadius);
  face.Add(TopoDS::Wire(BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(hole)).Wire().Reversed()));
  return face.Face();
}

uint32_t rightEdge(const TopoDS_Face& face)
{
  return BRepExt::store(session(), edgesWhere(face, [](const double* b) {
                                     return std::abs(b[0] - 12) < 1e-5
                                            && std::abs(b[3] - 12) < 1e-5;
                                   }).at(0));
}

double pointGap(const TopoDS_Shape& shape, const gp_Pnt& p)
{
  return BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(p).Vertex(), shape).Value();
}

// The unit normal of the side of `shape` at `p`, a point inside one of its faces.
gp_Dir normalAt(const TopoDS_Shape& shape, const gp_Pnt& p)
{
  for (TopExp_Explorer it(shape, TopAbs_FACE); it.More(); it.Next())
  {
    const auto                 face = TopoDS::Face(it.Current());
    BRepExtrema_DistShapeShape hit(BRepBuilderAPI_MakeVertex(p).Vertex(), face);
    if (hit.Value() > 1e-7 || hit.SupportTypeShape2(1) != BRepExtrema_IsInFace)
      continue;
    double u, v;
    hit.ParOnFaceS2(1, u, v);
    BRepLProp_SLProps at(BRepAdaptor_Surface(face), u, v, 1, 1e-9);
    return face.Orientation() == TopAbs_REVERSED ? at.Normal().Reversed() : at.Normal();
  }
  ADD_FAILURE() << "no face holds the point";
  return gp::DX();
}
} // namespace

TEST(BRepSurfaceExt_ExtendSheet, OutwardStripPreservesHoleAndTrapezoid)
{
  for (const double height : {4., 9.})
  {
    const double radius = height / 6, length = height / 2;
    auto         face = trapezoid(height, radius);
    if (height > 5)
      face.Reverse();
    const auto  id = BRepExt::store(session(), face), edge = rightEdge(face);
    const auto  before = storedShapeCount();
    const auto& result =
      BRepExt::get(session(), BRepExt::extendSheet(session(), id, edge, {length}, 1e-6).resultId);
    EXPECT_EQ(storedShapeCount(), before + 1);
    for (const gp_Pnt inside : {gp_Pnt(1.5, .5, 0), gp_Pnt(12 + length / 2, height / 2, 0)})
      EXPECT_NEAR(normalAt(result, inside).Z(), height > 5 ? -1 : 1, 1e-12);
    EXPECT_TRUE(BRepExt::invalidity(result).empty());
    EXPECT_NEAR(area(result), (11 + length) * height - M_PI * radius * radius, 1e-7);
    EXPECT_NEAR(pointGap(result, {6, height / 2, 0}), radius, 1e-7);
    EXPECT_NEAR(pointGap(result, {12 + length, height, 0}), 0, 1e-7);
    EXPECT_NEAR(pointGap(result, {0, height, 0}), 2 * height / std::hypot(2., height), 1e-7);
  }
}

TEST(BRepSurfaceExt_ExtendSheet, EndsOnFiniteObliquePlaneAlongWholeFront)
{
  for (const double slope : {-.25, .8})
  {
    constexpr double height = 6, intercept = 18;
    const auto       face = trapezoid(height, 1);
    const auto       id = BRepExt::store(session(), face), edge = rightEdge(face);
    const gp_Pln     wall(gp_Pnt(intercept, 0, 0), gp_Dir(1, -slope, 0));
    const auto       target =
      BRepExt::store(session(), BRepBuilderAPI_MakeFace(wall, -25, 25, -25, 25).Face());
    const auto& result =
      BRepExt::get(session(),
                   BRepExt::extendSheet(session(), id, edge, {0, target}, 1e-6).resultId);
    EXPECT_NEAR(area(result),
                11 * height - M_PI + height * (intercept - 12 + slope * height / 2),
                1e-7);
    for (double y : {0., 2., height})
    {
      const gp_Pnt front(intercept + slope * y, y, 0);
      EXPECT_NEAR(pointGap(result, front), 0, 1e-7);
      EXPECT_NEAR(pointGap(result, front.Translated(gp_Vec(wall.Axis().Direction()))), 1., 1e-7);
    }
  }
}

TEST(BRepSurfaceExt_ExtendSheet, RejectsPartialTargetAndWrongSelectionWithoutStoring)
{
  const auto face = trapezoid(6, 1);
  const auto id = BRepExt::store(session(), face), edge = rightEdge(face);
  // The endpoints both hit material. The target has a hole between them.
  const gp_Ax2            axes({18, 3, 0}, gp::DX(), gp::DY());
  BRepBuilderAPI_MakeFace wall(gp_Pln(axes), -6, 6, -3, 3);
  auto hole = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(axes, 1.))).Wire();
  wall.Add(TopoDS::Wire(hole.Reversed()));
  const auto target = BRepExt::store(session(), wall.Face());
  const auto before = storedShapeCount();
  try
  {
    BRepExt::extendSheet(session(), id, edge, {0, target}, 1e-6);
    FAIL() << "extension crossed a hole in its target";
  }
  catch (const BRepExt::Failure& f)
  {
    EXPECT_EQ(f.reason, BRepExt::no_solution);
  }
  EXPECT_THROW(BRepExt::extendSheet(session(), id, target, {1}, 1e-6), BRepExt::Failure);
  EXPECT_THROW(BRepExt::extendSheet(session(), id, edge, {}, 1e-6), BRepExt::Failure);
  EXPECT_EQ(storedShapeCount(), before);
}

TEST(BRepSurfaceExt_ExtendSheet, TiltedTriangleGrowsPerpendicularToTheChosenEdge)
{
  // The edge runs from (4,0,0) to (0,3,0) in the local plane. Its exterior unit
  // normal within the plane is (3,4,0)/5. Place both the face and edge in space.
  BRepBuilderAPI_MakePolygon outline(gp_Pnt(0, 0, 0), gp_Pnt(4, 0, 0), gp_Pnt(0, 3, 0), true);
  const auto                 flat = BRepBuilderAPI_MakeFace(outline.Wire()).Face();
  const auto                 hypotenuse =
    edgesWhere(flat, [](const double* b) { return b[3] > 3.9 && b[4] > 2.9; }).at(0);
  gp_Trsf pose;
  pose.SetRotation(gp_Ax1({1, 2, 3}, {1, 2, -1}), .8);
  pose.SetTranslationPart({17, 4, -3});
  const TopLoc_Location location(pose);
  const auto            id   = BRepExt::store(session(), flat.Moved(location));
  const auto            edge = BRepExt::store(session(), hypotenuse.Moved(location).Reversed());
  const auto&           grown =
    BRepExt::get(session(), BRepExt::extendSheet(session(), id, edge, {5}, 1e-6).resultId);
  EXPECT_NEAR(area(grown), 6 + 5 * 5, 1e-7);
  for (gp_Pnt corner : {gp_Pnt(7, 4, 0), gp_Pnt(3, 7, 0)})
    EXPECT_NEAR(pointGap(grown, corner.Transformed(pose)), 0, 1e-7);
}
