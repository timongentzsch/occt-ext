// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

// The checked Boolean of BRepBooleanExt on bodies whose result has a closed form, including curved
// intersection curves: crossed cylinders (the Steinmetz solid) and a box pierced by a cylinder.

#include "BRepExtTest_Support.hxx"

#include <BRepAlgoExt_Cells.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>

#include <BRep_Builder.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <gp_Pln.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopExp.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <GC_MakeCircle.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>

#include <gtest/gtest.h>

using namespace BRepExtTest;

namespace
{

TopoDS_Shape combine(BRepExt::Select     operation,
                     const TopoDS_Shape& source,
                     const TopoDS_Shape& tool)
{
  const uint32_t a = BRepExt::store(session(), source), b = BRepExt::store(session(), tool);
  const auto     result = BRepExt::booleanChecked(session(),
                                              operation,
                                                  {a},
                                                  {b},
                                              BRepExt::BooleanGlue::Off,
                                              0,
                                              0,
                                                  {},
                                              BRepExt::failureHashBound);
  return BRepExt::get(session(), result.resultId);
}

} // namespace

TEST(BRepBooleanExt, SimplifiedBoxUnionCarriesFaceAndSubshapeHistoryTogether)
{
  BRepExt::BooleanRequest request;
  request.sources         = {BRepPrimAPI_MakeBox(2, 3, 4).Shape()};
  request.tools           = {BRepPrimAPI_MakeBox(gp_Pnt(2, 0, 0), 2, 3, 4).Shape()};
  request.subShapeHistory = true;
  auto result             = BRepExt::booleanCells(request);
  BRepExt::simplifyBooleanResult(result, request, 1e-5);
  EXPECT_NEAR(volume(result.shape), 48, 1e-8);
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> finalFaces;
  TopExp::MapShapes(result.shape, TopAbs_FACE, finalFaces);
  ASSERT_EQ(finalFaces.Extent(), 6);
  for (const auto* group : {&request.sources, &request.tools})
    for (TopExp_Explorer it(group->front(), TopAbs_FACE); it.More(); it.Next())
    {
      const auto&               face       = it.Current();
      const auto&               successors = result.Modified(face);
      const auto&               journal    = result.history->Modified(face);
      const BRepAdaptor_Surface plane(TopoDS::Face(face));
      const bool internalFace = plane.Plane().Axis().Direction().IsParallel(gp::DX(), 1e-10)
                                && std::abs(plane.Plane().Location().X() - 2) < 1e-10;
      EXPECT_EQ(result.IsDeleted(face), internalFace);
      EXPECT_EQ(result.history->IsRemoved(face), internalFace);
      ASSERT_EQ(successors.Extent(), internalFace ? 0 : 1);
      ASSERT_EQ(journal.Extent(), successors.Extent());
      if (!internalFace)
      {
        EXPECT_TRUE(successors.First().IsSame(journal.First()));
        EXPECT_TRUE(finalFaces.Contains(successors.First()));
      }
    }
}

TEST(BRepBooleanExt, RegionRejectsCurvesAndMixedDimensionsBeforeReportingAttempts)
{
  const auto sheet =
    BRepExt::store(session(), BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), -3, 3, -2, 2).Face());
  const auto edge =
    BRepExt::store(session(), BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, -1), gp_Pnt(0, 0, 1)).Edge());
  const auto solid = BRepExt::store(session(), BRepPrimAPI_MakeBox(1, 2, 3).Solid());
  for (const auto tool : {edge, solid})
  {
    try
    {
      BRepExt::booleanReport(session(), BRepExt::Select::Region, {sheet}, {tool}, 0);
      FAIL() << "Expected Region to reject incompatible operands";
    }
    catch (const BRepExt::Failure& failure)
    {
      EXPECT_EQ(failure.reason, BRepExt::unsupported_geometry) << failure.what();
    }
  }
}

TEST(BRepBooleanExt, SeparatedEdgesAndSheetsStaySeparateWithinTheVerificationTolerance)
{
  for (bool sheet : {false, true})
  {
    const auto part = [sheet](double x, double gap) -> TopoDS_Shape {
      if (sheet)
        return BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(x, 0, gap), gp::DZ()), 0, 4, 0, 2).Face();
      return BRepBuilderAPI_MakeEdge(gp_Pnt(x, gap, 0), gp_Pnt(x + 4, gap, 0)).Edge();
    };
    // The distant operand widens the verification band around the two disjoint pieces.
    const auto remote = part(20, 0);
    for (TopExp_Explorer it(remote, TopAbs_EDGE); it.More(); it.Next())
      BRep_Builder().UpdateEdge(TopoDS::Edge(it.Current()), 9e-6);
    BRepExt::BooleanRequest request;
    request.select  = BRepExt::Select::Intersection;
    request.sources = {part(0, 0), remote};
    for (double gap : {3e-6, 8e-6})
    {
      SCOPED_TRACE(::testing::Message() << "sheet " << sheet << ", gap " << gap);
      request.tools     = {part(0, gap)};
      const auto result = BRepExt::booleanCells(request);
      ASSERT_EQ(result.attempts.size(), 1u);
      EXPECT_TRUE(result.attempts.front().accepted);
      EXPECT_EQ(result.shape.NbChildren(), 0);
    }
  }
}

TEST(BRepBooleanExt, SheetOrientationExchangesUpperAndLowerCells)
{
  const auto box   = BRepExt::store(session(), BRepPrimAPI_MakeBox(20, 30, 10).Shape());
  const auto plane = BRepBuilderAPI_MakeFace(gp_Pln({0, 0, 3}, gp::DZ()), -3, 23, -2, 32).Face();
  for (bool reverse : {false, true})
  {
    const auto tool   = BRepExt::store(session(), reverse ? plane.Reversed() : TopoDS_Shape(plane));
    const auto select = [&](BRepExt::Select which) {
      return BRepExt::get(
        session(),
        BRepExt::booleanCells(session(), which, {box}, {tool}, 0, {}, BRepExt::failureHashBound)
          .resultId);
    };
    SCOPED_TRACE(reverse);
    TopoDS_Shape behind, front, section;
    EXPECT_NO_THROW(section = select(BRepExt::Select::Intersection));
    EXPECT_NO_THROW(behind = select(BRepExt::Select::Behind));
    EXPECT_NO_THROW(front = select(BRepExt::Select::Front));
    ASSERT_FALSE(section.IsNull() || behind.IsNull() || front.IsNull());
    EXPECT_NEAR(area(section), 600, 1e-6);
    EXPECT_FALSE(TopExp_Explorer(section, TopAbs_SOLID).More());
    EXPECT_TRUE(BRepExt::invalidity(behind).empty());
    EXPECT_TRUE(BRepExt::invalidity(front).empty());
    EXPECT_NEAR(volume(behind), reverse ? 4200 : 1800, 1e-6);
    EXPECT_NEAR(volume(front), reverse ? 1800 : 4200, 1e-6);
  }
}

TEST(BRepBooleanExt, SheetMaterialSelectsAreasOfACrossingSheet)
{
  const gp_Pln vertical(gp_Ax3(gp_Pnt(0, 15, 0), gp_Dir(0, -1, 0), gp::DX()));
  const auto   sheet =
    BRepExt::store(session(), BRepBuilderAPI_MakeFace(vertical, 0, 20, 0, 10).Face());
  const auto tool =
    BRepExt::store(session(),
                   BRepBuilderAPI_MakeFace(gp_Pln({0, 0, 3}, gp::DZ()), -3, 23, -2, 32).Face());
  for (const auto side : {BRepExt::Select::Behind, BRepExt::Select::Front})
  {
    const auto made =
      BRepExt::booleanCells(session(), side, {sheet}, {tool}, 0, {}, BRepExt::failureHashBound);
    const auto& result = BRepExt::get(session(), made.resultId);
    ASSERT_TRUE(BRepExt::invalidity(result).empty());
    EXPECT_NEAR(area(result), side == BRepExt::Select::Behind ? 60. : 140., 1.e-6);
  }
}

// Four equal balls centred on a regular tetrahedron of edge r. The two-ball lens and
// the four spherical patches have independent closed-form measurements. Changing the
// tetrahedron's frame moves its vertices relative to the spherical seams and poles.
TEST(BRepBooleanExt, SuccessiveSphereIntersectionsPreserveSphericalPatches)
{
  const double theta = std::acos(1. / 3.);
  const auto   check = [&](double r, const gp_Ax2& frame) {
    SCOPED_TRACE(r);
    const auto ball = [&](double x, double y, double z) -> TopoDS_Shape {
      const gp_Pnt p =
        frame.Location().Translated((gp_Vec(frame.XDirection()) * x + gp_Vec(frame.YDirection()) * y
                                     + gp_Vec(frame.Direction()) * z)
                                    * r);
      return BRepPrimAPI_MakeSphere(p, r).Shape();
    };
    const auto intersect = BRepExt::Select::Intersection;
    auto       solid     = combine(intersect, ball(0, 0, 0), ball(1, 0, 0));
    EXPECT_NEAR(volume(solid), 5 * M_PI * r * r * r / 12, 1e-6 * r * r * r);
    solid = combine(intersect, solid, ball(.5, std::sqrt(3.) / 2, 0));
    solid = combine(intersect, solid, ball(.5, std::sqrt(3.) / 6, std::sqrt(2. / 3.)));
    EXPECT_TRUE(BRepExt::invalidity(solid).empty());
    EXPECT_NEAR(volume(solid),
                (3 * std::sqrt(2.) + 32 * M_PI - 81 * theta) * r * r * r / 12,
                1e-6 * r * r * r);
    GProp_GProps properties;
    BRepGProp::SurfaceProperties(solid, properties, 1e-9);
    EXPECT_NEAR(properties.Mass(), (8 * M_PI - 18 * theta) * r * r, 1e-6 * r * r);
  };
  EXPECT_NO_THROW(check(10., gp_Ax2(gp_Pnt(0, 0, 0), gp::DZ(), gp::DX())));
  EXPECT_NO_THROW(check(2.5, gp_Ax2(gp_Pnt(17, -8, 9), gp_Dir(2, -3, 4))));
  EXPECT_NO_THROW(check(31., gp_Ax2(gp_Pnt(-72, 51, -46), gp_Dir(-3, 1, 2))));
}

// Two cylinders of radius r with perpendicular, intersecting axes meet in the Steinmetz solid, of
// volume 16 r^3 / 3 (Archimedes). Its edges are two ellipses where the surfaces cross; a Boolean
// that misplaces them or drops a lens changes the volume by far more than the tolerance.
TEST(BRepBooleanExt, IntersectionOfCrossedCylindersIsTheSteinmetzSolid)
{
  const double       r = 5, length = 4 * r;
  const TopoDS_Shape along =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -length / 2), gp_Dir(0, 0, 1)), r, length).Shape();
  const TopoDS_Shape across =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-length / 2, 0, 0), gp_Dir(1, 0, 0)), r, length).Shape();
  const TopoDS_Shape made = combine(BRepExt::Select::Intersection, along, across);
  EXPECT_TRUE(BRepExt::invalidity(made).empty());
  EXPECT_NEAR(volume(made), 16 * r * r * r / 3, 1e-6 * r * r * r);
}

// The union of the same two cylinders has the volume of both minus the Steinmetz solid counted
// twice: 2 pi r^2 L - 16 r^3 / 3, by inclusion-exclusion.
TEST(BRepBooleanExt, UnionOfCrossedCylindersFollowsInclusionExclusion)
{
  const double       r = 5, length = 4 * r;
  const TopoDS_Shape along =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -length / 2), gp_Dir(0, 0, 1)), r, length).Shape();
  const TopoDS_Shape across =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-length / 2, 0, 0), gp_Dir(1, 0, 0)), r, length).Shape();
  const TopoDS_Shape made = combine(BRepExt::Select::Union, along, across);
  EXPECT_TRUE(BRepExt::invalidity(made).empty());
  EXPECT_NEAR(volume(made), 2 * M_PI * r * r * length - 16 * r * r * r / 3, 1e-6 * r * r * length);
}

// A cylinder through the whole height of a box removes pi r^2 c: the hole's wall must run exactly
// between the two faces it pierces.
TEST(BRepBooleanExt, DifferenceOfABoxAndAThroughCylinderRemovesTheBore)
{
  const double       a = 60, b = 40, c = 30, r = 7;
  const TopoDS_Shape box = BRepPrimAPI_MakeBox(a, b, c).Shape();
  const TopoDS_Shape bore =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(a / 2, b / 2, -5), gp_Dir(0, 0, 1)), r, c + 10).Shape();
  const TopoDS_Shape made = combine(BRepExt::Select::Difference, box, bore);
  EXPECT_TRUE(BRepExt::invalidity(made).empty());
  EXPECT_NEAR(volume(made), a * b * c - M_PI * r * r * c, 1e-9 * a * b * c);
}

// Two boxes that overlap in a box: inclusion-exclusion again, with the overlap found from the
// coordinates alone.
TEST(BRepBooleanExt, UnionOfOverlappingBoxesRemovesTheOverlapOnce)
{
  const TopoDS_Shape first  = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 10, 10, 10).Shape();
  const TopoDS_Shape second = BRepPrimAPI_MakeBox(gp_Pnt(6, 4, 2), 10, 10, 10).Shape();
  const TopoDS_Shape made   = combine(BRepExt::Select::Union, first, second);
  EXPECT_TRUE(BRepExt::invalidity(made).empty());
  EXPECT_NEAR(volume(made), 2000 - 4 * 6 * 8, 1e-9 * 2000);
}

// A circle of radius 4 above the middle of the top face of a 20 x 20 x 10 box, projected down onto
// it and imprinted, splits the face into the disc of area 16 pi and the ring around it; the solid
// is the same body (volume 4000, area unchanged) with one more face. A projection along the
// wrong direction, or a body re-made rather than imprinted, changes the volume or the areas of the
// two faces at first order.
TEST(BRepBooleanExt, ImprintOfACircleSplitsTheFaceIntoDiscAndRing)
{
  const TopoDS_Shape box = BRepPrimAPI_MakeBox(gp_Pnt(-10, -10, 0), 20, 20, 10).Shape();
  const TopoDS_Wire  circle =
    BRepBuilderAPI_MakeWire(
      BRepBuilderAPI_MakeEdge(GC_MakeCircle(gp_Ax2(gp_Pnt(0, 0, 15), gp_Dir(0, 0, 1)), 4.0).Value())
        .Edge())
      .Wire();
  const auto          result = BRepExt::imprintCurves(session(),
                                             BRepExt::store(session(), box),
                                                      {BRepExt::store(session(), circle)},
                                             BRepExt::ImprintMethod::Direction,
                                                      {0, 0, -1},
                                             false,
                                             false,
                                             BRepExt::ImprintCompletion::None,
                                                      {},
                                             BRepExt::failureHashBound);
  const TopoDS_Shape& made   = BRepExt::get(session(), result.resultId);
  EXPECT_NEAR(volume(made), 4000, 1e-6 * 4000);
  EXPECT_NEAR(area(made), area(box), 1e-6 * area(box));
  const auto top =
    facesWhere(made, [](const double* l) { return near(l[2], 10) && near(l[5], 10); });
  ASSERT_EQ(top.size(), 2u);
  const double small = std::min(area(top[0]), area(top[1])),
               large = std::max(area(top[0]), area(top[1]));
  EXPECT_NEAR(small, 16 * M_PI, 1e-6 * 16 * M_PI);
  EXPECT_NEAR(large, 400 - 16 * M_PI, 1e-6 * 400);
}
