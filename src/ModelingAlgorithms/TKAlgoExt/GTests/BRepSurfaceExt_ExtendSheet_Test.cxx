// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <Geom_BezierCurve.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <BRep_Tool.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_Circle.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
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
      BRepExt::get(session(), BRepExt::extendSheetEdge(session(), id, edge, {length}, 1e-6).resultId);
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
                   BRepExt::extendSheetEdge(session(), id, edge, {0, target}, 1e-6).resultId);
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
    BRepExt::extendSheetEdge(session(), id, edge, {0, target}, 1e-6);
    FAIL() << "extension crossed a hole in its target";
  }
  catch (const BRepExt::Failure& f)
  {
    EXPECT_EQ(f.reason, BRepExt::no_solution);
  }
  EXPECT_THROW(BRepExt::extendSheetEdge(session(), id, target, {1}, 1e-6), BRepExt::Failure);
  EXPECT_THROW(BRepExt::extendSheetEdge(session(), id, edge, {}, 1e-6), BRepExt::Failure);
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
    BRepExt::get(session(), BRepExt::extendSheetEdge(session(), id, edge, {5}, 1e-6).resultId);
  EXPECT_NEAR(area(grown), 6 + 5 * 5, 1e-7);
  for (gp_Pnt corner : {gp_Pnt(7, 4, 0), gp_Pnt(3, 7, 0)})
    EXPECT_NEAR(pointGap(grown, corner.Transformed(pose)), 0, 1e-7);
}

TEST(BRepSurfaceExt_ExtendSheet, AllShapesFollowTheNormalSectionOfACylinder)
{
  using Mode = BRepExt::CurveExtension;
  for (double radius : {3., 9.})
    for (const bool reversed : {false, true})
    {
      // The ruling through (radius, 0) is the start of one sheet's section and the end of the
      // other's.
      const bool   atStart = radius > 5;
      const double sign = atStart ? -1 : 1, side = reversed ? -1 : 1;
      const double distance = .55 * radius, height = 2.5;
      auto         face = BRepBuilderAPI_MakeFace(gp_Cylinder(gp::XOY(), radius),
                                                  atStart ? 0. : -1.,
                                                  atStart ? 1. : 0.,
                                                  0.,
                                                  height)
                            .Face();
      if (reversed)
        face.Reverse();
      const auto edge = edgesWhere(face, [&](const double* b) {
                          return b[0] > radius - 1e-5 && b[5] - b[2] > height - .01;
                        }).at(0);
      const auto id = BRepExt::store(session(), face), rim = BRepExt::store(session(), edge);
      // Across the join the normal of a G1 extension is the cylinder's, along +X.
      const auto outwardAt = [&](double angle) {
        return gp_Pnt(radius * std::cos(angle), radius * std::sin(angle), height / 2);
      };
      for (auto mode : {Mode::Natural, Mode::Linear, Mode::Soft, Mode::Reflective})
      {
        SCOPED_TRACE(testing::Message() << radius << ' ' << reversed << ' ' << int(mode));
        const auto& strip = BRepExt::get(
          session(),
          BRepExt::extendSheetEdge(session(), id, rim, {distance, 0, mode, false}, 1e-6).resultId);
        ASSERT_EQ(strip.ShapeType(), TopAbs_FACE);
        const auto                 stripFace = TopoDS::Face(strip);
        GeomAPI_ProjectPointOnSurf projection(outwardAt(0), BRep_Tool::Surface(stripFace));
        double                     u, v;
        projection.LowerDistanceParameters(u, v);
        BRepLProp_SLProps frame(BRepAdaptor_Surface(stripFace), u, v, 1, 1e-9);
        EXPECT_NEAR(frame.Normal().X() * (stripFace.Orientation() == TopAbs_REVERSED ? -1 : 1),
                    side,
                    1e-7);
        GProp_GProps measure;
        BRepGProp::SurfaceProperties(strip, measure, 1e-9);
        EXPECT_NEAR(measure.Mass(), height * distance, 1e-6);
        const auto        section = edgesWhere(strip, [](const double* b) {
                               return std::abs(b[2]) < 1e-5 && std::abs(b[5]) < 1e-5;
                                    }).at(0);
        BRepAdaptor_Curve curve(section);
        double            join = curve.FirstParameter(), end = curve.LastParameter();
        if (curve.Value(end).Distance({radius, 0, 0}) < curve.Value(join).Distance({radius, 0, 0}))
          std::swap(join, end);
        gp_Pnt p;
        gp_Vec dt, ddt;
        curve.D2(join, p, dt, ddt);
        EXPECT_NEAR(p.Distance({radius, 0, 0}), 0., 1e-7);
        EXPECT_NEAR(std::abs(dt.Normalized().Y()), 1., 1e-7);
        if (mode == Mode::Soft)
        {
          EXPECT_NEAR(dt.Crossed(ddt).Magnitude() / std::pow(dt.Magnitude(), 3), 1. / radius, 1e-7);
          curve.D2(end, p, dt, ddt);
          EXPECT_NEAR(dt.Crossed(ddt).Magnitude() / std::pow(dt.Magnitude(), 3), 0., 1e-7);
        }
        else
        {
          const gp_Pnt expected = mode == Mode::Linear
                                    ? gp_Pnt(radius, sign * distance, 0)
                                    : gp_Pnt(radius * std::cos(distance / radius),
                                             sign * radius * std::sin(distance / radius),
                                             0);
          EXPECT_NEAR(curve.Value(end).Distance(expected), 0., 1e-6);
        }
        const auto& joined = BRepExt::get(
          session(),
          BRepExt::extendSheetEdge(session(), id, rim, {distance, 0, mode, true}, 1e-6).resultId);
        EXPECT_TRUE(joined.ShapeType() == TopAbs_FACE || joined.ShapeType() == TopAbs_SHELL);
        EXPECT_TRUE(BRepExt::invalidity(joined).empty());
        BRepGProp::SurfaceProperties(joined, measure, 1e-9);
        EXPECT_NEAR(measure.Mass(), height * (radius + distance), 2e-6);
        // The old part keeps its side; a valid sheet then has the new part on the same one.
        EXPECT_NEAR(normalAt(joined, outwardAt(-sign * .5)).X(), side * std::cos(.5), 1e-9);
        if (mode == Mode::Linear)
          EXPECT_NEAR(normalAt(joined, {radius, sign * distance / 2, height / 2}).X(), side, 1e-9);
      }
    }
}

TEST(BRepSurfaceExt_ExtendSheet, ReflectionAndNaturalContinuationSeparateOnAsymmetricSections)
{
  for (const double cubic : {.3, .7})
  {
    // C(t)=(t,t^2+c*t^3), -1 <= t <= 0, extruded along Z.
    NCollection_Array1<gp_Pnt> poles(1, 4);
    poles(1) = {-1, 1 - cubic, 0};
    poles(2) = {-2. / 3, 1. / 3, 0};
    poles(3) = {-1. / 3, 0, 0};
    poles(4) = {0, 0, 0};
    const Handle(Geom_Surface) support =
      new Geom_SurfaceOfLinearExtrusion(new Geom_BezierCurve(poles), gp::DZ());
    const auto face     = BRepBuilderAPI_MakeFace(support, 0, 1, 0, 3, 1e-7).Face();
    const auto boundary = edgesWhere(face, [](const double* b) {
                            return std::abs(b[0]) < 1e-6 && b[5] - b[2] > 2.9;
                          }).at(0);
    const auto id = BRepExt::store(session(), face), edge = BRepExt::store(session(), boundary);
    for (const auto mode : {BRepExt::CurveExtension::Natural, BRepExt::CurveExtension::Reflective})
    {
      const double sign = mode == BRepExt::CurveExtension::Natural ? 1. : -1., x = .4;
      double       length = 0;
      for (int i = 0; i < 1000; ++i)
      {
        const double t = sign * x * (i + .5) / 1000;
        length += std::hypot(1., 2 * t + 3 * cubic * t * t) * x / 1000;
      }
      const auto& strip = BRepExt::get(
        session(),
        BRepExt::extendSheetEdge(session(), id, edge, {length, 0, mode, false}, 1e-7).resultId);
      for (double z : {.2, 2.6})
        EXPECT_NEAR(pointGap(strip, {x, x * x + sign * cubic * x * x * x, z}), 0., 2e-7);
    }
  }
}

TEST(BRepSurfaceExt_ExtendSheet, ChoosesFrontOrBackWallAtTwoSolidThicknesses)
{
  using Hit       = BRepExt::SheetTargetHit;
  const auto face = trapezoid(6, 1);
  const auto id = BRepExt::store(session(), face), edge = rightEdge(face);
  for (double thickness : {2.5, 7.})
  {
    const auto solid =
      BRepExt::store(session(), BRepPrimAPI_MakeBox({16, -3, -2}, thickness, 15, 4).Shape());
    for (auto hit : {Hit::First, Hit::Last, Hit::OutsideOnly})
    {
      const auto& strip =
        BRepExt::get(session(),
                     BRepExt::extendSheetEdge(session(),
                                          id,
                                          edge,
                                          {0, solid, BRepExt::CurveExtension::Linear, false, hit},
                                          1e-6)
                       .resultId);
      const double dx = hit == Hit::Last ? 4 + thickness : 4;
      EXPECT_NEAR(area(strip), 6 * dx, 1e-7);
      EXPECT_NEAR(pointGap(strip, {12 + dx, 3, 0}), 0., 1e-7);
      EXPECT_NEAR(pointGap(strip, {10, 3, 0}), 2., 1e-7);
    }
  }
}

TEST(BRepSurfaceExt_ExtendSheet, OutsideOnlyClipsAnEdgeStraddlingTheEntryWall)
{
  using Hit = BRepExt::SheetTargetHit;
  BRepBuilderAPI_MakePolygon outline(gp_Pnt(2, 0, 0),
                                     gp_Pnt(10, 0, 0),
                                     gp_Pnt(14, 4, 0),
                                     gp_Pnt(2, 4, 0),
                                     true);
  const auto face = BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), outline.Wire()).Face();
  const auto rim =
    edgesWhere(face, [](const double* b) { return b[0] > 9.9 && b[3] > 13.9; }).at(0);
  const auto id = BRepExt::store(session(), face), edge = BRepExt::store(session(), rim);
  for (double x : {11., 12.})
  {
    const auto target =
      BRepExt::store(session(), BRepPrimAPI_MakeBox({x, -30, -2}, 18, 60, 4).Shape());
    BRepExt::SheetExtension extent{0,
                                   target,
                                   BRepExt::CurveExtension::Natural,
                                   false,
                                   Hit::OutsideOnly};
    const auto&             strip =
      BRepExt::get(session(), BRepExt::extendSheetEdge(session(), id, edge, extent, 1e-6).resultId);
    EXPECT_NEAR(area(strip), (x - 10) * (x - 10), 1e-7);
    EXPECT_NEAR(pointGap(strip, {x, 10 - x, 0}), 0., 1e-7);
    extent.modify = true;
    const auto& joined =
      BRepExt::get(session(), BRepExt::extendSheetEdge(session(), id, edge, extent, 1e-6).resultId);
    EXPECT_NEAR(area(joined), 40 + (x - 10) * (x - 10), 1e-7);
  }
}

TEST(BRepSurfaceExt_ExtendSheet, CircularRimsContinueInTheOutwardRulingDirection)
{
  for (const double radius : {2., 7.})
  {
    const bool   first = radius < 4;
    const double z = first ? -2 : 3, length = 2.5;
    const auto   face =
      BRepBuilderAPI_MakeFace(gp_Cylinder(gp::XOY(), radius), .2, 1.7, -2, 3).Face();
    const auto rims = edgesWhere(face, [&](const double* b) {
      return std::abs(b[2] - z) < 1e-6 && std::abs(b[5] - z) < 1e-6;
    });
    ASSERT_EQ(rims.size(), 1u);
    const auto  id = BRepExt::store(session(), face), rim = BRepExt::store(session(), rims.front());
    const auto& strip =
      BRepExt::get(session(),
                   BRepExt::extendSheetEdge(session(),
                                        id,
                                        rim,
                                        {length, 0, BRepExt::CurveExtension::Natural, false},
                                        1e-6)
                     .resultId);
    EXPECT_NEAR(area(strip), 1.5 * radius * length, 1e-7);
    for (double u : {.2, 1., 1.7})
      EXPECT_NEAR(
        pointGap(strip,
                 {radius * std::cos(u), radius * std::sin(u), z + (first ? -length : length)}),
        0.,
        1e-7);
  }
}

TEST(BRepSurfaceExt_ExtendSheet, RefusesWhatTheSectionLawDoesNotCover)
{
  using Mode        = BRepExt::CurveExtension;
  const auto reason = [](const TopoDS_Face& face, const BRepExt::SheetExtension& extent) {
    // The ruling through (4, 0, 0), or any edge where there is none.
    auto edges = edgesWhere(face, [](const double* b) { return b[0] > 3.99; });
    if (edges.empty())
      edges = edgesWhere(face, [](const double*) { return true; });
    try
    {
      BRepExt::extendSheetEdge(session(),
                           BRepExt::store(session(), face),
                           BRepExt::store(session(), edges.at(0)),
                           extent,
                           1e-6);
    }
    catch (const BRepExt::Failure& failure)
    {
      return failure.reason;
    }
    return std::string("accepted");
  };
  const auto cylinder = BRepBuilderAPI_MakeFace(gp_Cylinder(gp::XOY(), 4.), 0., 1., 0., 3.).Face();
  const auto wall =
    BRepExt::store(session(),
                   BRepBuilderAPI_MakeFace(gp_Pln({4, -9, 0}, gp::DY()), -9, 9, -9, 9).Face());
  EXPECT_EQ(reason(cylinder, {1, 0, Mode::Arc}), BRepExt::invalid_input);
  EXPECT_EQ(reason(cylinder, {0, wall}), BRepExt::unsupported_geometry);
  // The section is 4 long: there is no more of it to mirror.
  EXPECT_EQ(reason(cylinder, {4.5, 0, Mode::Reflective}), BRepExt::invalid_input);
  EXPECT_EQ(reason(cylinder, {4.5, 0, Mode::Natural}), std::string("accepted"));
  // Rulings oblique to the plane of the section: its continuations are not the sheet's.
  const Handle(Geom_Surface) oblique =
    new Geom_SurfaceOfLinearExtrusion(new Geom_Circle(gp::XOY(), 4.), gp_Dir(0, 1, 1));
  EXPECT_EQ(reason(BRepBuilderAPI_MakeFace(oblique, 0, 1, 0, 3, 1e-7).Face(), {1, 0, Mode::Soft}),
            BRepExt::unsupported_geometry);
  EXPECT_EQ(reason(BRepBuilderAPI_MakeFace(gp_Cone(gp::XOY(), .3, 4.), 0., 1., 1., 3.).Face(),
                   {1, 0, Mode::Linear}),
            BRepExt::unsupported_geometry);
}
