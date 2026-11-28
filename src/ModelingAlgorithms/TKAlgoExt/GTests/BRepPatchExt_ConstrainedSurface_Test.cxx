// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <gtest/gtest.h>

#include <BRepCheck_Analyzer.hxx>
#include <BRep_Tool.hxx>
#include <ElSLib.hxx>
#include <gp_Pln.hxx>

#include <algorithm>
#include <limits>

namespace
{
using namespace BRepExt;
using namespace BRepExtTest;

const auto performance = ConstrainedOptimize::Performance;
const auto smoothness  = ConstrainedOptimize::Smoothness;

TopoDS_Face through(const std::vector<Vec3>& picks,
                    ConstrainedOptimize      mode,
                    double                   tolerance,
                    double                   angle,
                    double                   margin,
                    Vec3                     direction = {})
{
  return TopoDS::Face(
    get(session(),
        constrainedSurface(session(), picks, tolerance, angle, mode, margin, direction).resultId));
}

double distanceTo(const gp_Pnt& point, const TopoDS_Shape& shape)
{
  const BRepExtrema_DistShapeShape distance(BRepBuilderAPI_MakeVertex(point).Vertex(), shape);
  EXPECT_TRUE(distance.IsDone());
  return distance.Value();
}

TEST(BRepPatchExt, ConstrainedRightTrianglePicksMatchTheArchivedExports)
{
  // The four corners that constrained-curves-performance.obj and -smoothness.obj share, in
  // millimetres as written (to 1e-5 mm), and the area the inventory records for both.
  const gp_Pnt corners[] = {{6.13998, -9.30011, 0.},
                            {20.06934, -0.01387, 0.},
                            {0.01387, 30.06934, 0.},
                            {-13.91549, 20.78310, 0.}};
  for (const auto mode : {performance, smoothness})
  {
    const auto& face = get(
      session(),
      constrainedSurface(session(), {{0., 0., 0.}, {20., 0., 0.}, {0., 30., 0.}}, 0.01, 5., mode)
        .resultId);
    EXPECT_NEAR(area(face), 605.27977, 1.e-3); // the OBJ rounds its vertices
    const auto vertices = subShapesWhere(face, TopAbs_VERTEX, [](const double*) { return true; });
    ASSERT_EQ(vertices.size(), 4u);
    for (const gp_Pnt& corner : corners)
      EXPECT_TRUE(std::any_of(vertices.begin(), vertices.end(), [&](const TopoDS_Shape& vertex) {
        return BRep_Tool::Pnt(TopoDS::Vertex(vertex)).Distance(corner) < 2.e-5;
      }));
  }
}

TEST(BRepPatchExt, ConstrainedPlanarPicksBoundTheTiltedDiameterFrame)
{
  const gp_Pln plane(gp_Ax3(gp_Pnt(13., -8., 4.), gp_Dir(2., 3., 4.), gp_Dir(3., -2., 0.)));
  for (const double height : {2.5, 4.})
  {
    std::vector<Vec3> picks;
    for (const gp_Pnt2d uv : {gp_Pnt2d(0., 0.), {12., 0.}, {3., height}, {6., -1.}, {9., 1.}})
    {
      const gp_Pnt p = ElSLib::Value(uv.X(), uv.Y(), plane);
      picks.push_back({p.X(), p.Y(), p.Z()});
    }
    for (const auto mode : {performance, smoothness})
    {
      const auto face = through(picks, mode, 1.e-6, 1., 0.25);
      EXPECT_EQ(BRepAdaptor_Surface(face).GetType(), GeomAbs_Plane);
      EXPECT_NEAR(area(face), 12.5 * (height + 1.5), 1.e-9);
      for (const double u : {-0.25, 12.25})
        for (const double v : {-1.25, height + 0.25})
          EXPECT_LT(distanceTo(ElSLib::Value(u, v, plane), face), 1.e-9);
      for (const Vec3& p : picks)
        EXPECT_LT(distanceTo(gp_Pnt(p.x, p.y, p.z), face), 1.e-9);
    }
  }
}

TEST(BRepPatchExt, ConstrainedRectangleAcceptsAnExplicitDirectionAndZeroMargin)
{
  const std::vector<Vec3> picks{{2., 3., 7.},
                                {10., 3., 7.},
                                {10., 8., 7.},
                                {2., 8., 7.},
                                {2., 3., 7.}};
  for (const auto mode : {performance, smoothness})
  {
    const auto face = through(picks, mode, 0.01, 5., 0., {1., 0., 3.});
    EXPECT_NEAR(area(face), 40., 1.e-10);
    for (const Vec3& p : picks)
      EXPECT_LT(distanceTo(gp_Pnt(p.x, p.y, p.z), face), 1.e-10);
  }
}

TEST(BRepPatchExt, ConstrainedSpatialContactsReproduceQuadraticHeightsAndNormals)
{
  for (const double bend : {-0.04, 0.07})
  {
    const auto height = [=](double x, double y) {
      return y * (bend * (x - 6.) + 0.025 * (y - 5.));
    };
    std::vector<Vec3> picks;
    for (const gp_Pnt2d p : {gp_Pnt2d(0., 0.),
                             {12., 0.},
                             {6., 5.},
                             {2., 1.},
                             {4., -1.},
                             {8., 2.},
                             {9., -2.},
                             {5., 3.}})
      picks.push_back({p.X(), p.Y(), height(p.X(), p.Y())});

    for (const auto mode : {performance, smoothness})
    {
      const auto face = through(picks, mode, 1.e-5, 0.1, 0.3);
      ASSERT_TRUE(BRepCheck_Analyzer(face).IsValid());
      const BRepAdaptor_Surface surface(face);
      EXPECT_EQ(surface.GetType(), GeomAbs_BSplineSurface);
      for (const Vec3& p : picks)
        EXPECT_LT(distanceTo(gp_Pnt(p.x, p.y, p.z), face), 1.e-5);
      for (const double x : {1.5, 5.5, 9.5})
        for (const double y : {-1.5, 1.5, 4.5})
        {
          gp_Pnt p;
          gp_Vec du, dv;
          surface.D1(x - 6., y - 1.5, p, du, dv);
          EXPECT_LT(p.Distance(gp_Pnt(x, y, height(x, y))), 1.e-5);
          const gp_Vec normal(-bend * y, -bend * (x - 6.) - 0.025 * (2. * y - 5.), 1.);
          EXPECT_LT(du.Crossed(dv).Angle(normal), 1.e-5);
        }
    }
  }
}

TEST(BRepPatchExt, ConstrainedPositionalToleranceCanAdmitTheReferencePlane)
{
  const std::vector<Vec3> picks{{0., 0., 0.}, {12., 0., 0.}, {6., 5., 0.}, {4., 2., 0.02}};
  const auto              loose = through(picks, performance, 0.03, 5., 0.);
  EXPECT_EQ(BRepAdaptor_Surface(loose).GetType(), GeomAbs_Plane);
  EXPECT_NEAR(distanceTo(gp_Pnt(4., 2., 0.02), loose), 0.02, 1.e-12);
  const auto tight = through(picks, performance, 1.e-4, 5., 0.);
  EXPECT_LT(distanceTo(gp_Pnt(4., 2., 0.02), tight), 1.e-4);
}

TEST(BRepPatchExt, ConstrainedAngularToleranceRefinesSpatialContacts)
{
  const std::vector<Vec3> picks{{0., 0., 0.},
                                {12., 0., 0.},
                                {6., 5., 0.},
                                {2., 1., 0.2},
                                {4., -1., 0.6},
                                {8., 2., -0.4},
                                {9., -2., 0.25},
                                {5., 3., -0.7},
                                {3., 3., 0.15}};
  const auto              loose = through(picks, performance, .04, 10., .3);
  const auto              tight = through(picks, performance, .04, .3, .3);
  for (const Vec3& p : picks)
  {
    const gp_Pnt pick(p.x, p.y, p.z);
    EXPECT_LE(distanceTo(pick, loose), .04);
    EXPECT_LE(distanceTo(pick, tight), .04);
  }
  const auto a = BRep_Tool::Surface(loose)->EvalD1(-2., -2.5);
  const auto b = BRep_Tool::Surface(tight)->EvalD1(-2., -2.5);
  EXPECT_GT(a.D1U.Crossed(a.D1V).Angle(b.D1U.Crossed(b.D1V)), 1.e-4);
  EXPECT_THROW(through(picks, performance, .04, 1.e-7, .3), Failure);
}

TEST(BRepPatchExt, ConstrainedSurfaceReportsInvalidControlsAndUnsolvableContacts)
{
  const std::vector<Vec3> triangle{{0., 0., 0.}, {12., 0., 0.}, {6., 5., 0.}};
  auto                    reason = [](auto call) -> std::string {
    try
    {
      call();
    }
    catch (const Failure& failure)
    {
      EXPECT_EQ(failure.operation, "constrainedSurface");
      return failure.reason;
    }
    return "success";
  };
  EXPECT_EQ(
    reason([&] { through({{0., 0., 0.}, {2., 1., 0.}, {4., 2., 0.}}, performance, .01, 5., 0.); }),
    invalid_input);
  EXPECT_EQ(reason([&] { through(triangle, performance, 0., 5., 0.); }), invalid_input);
  EXPECT_EQ(reason([&] { through(triangle, performance, .01, 0., 0.); }), invalid_input);
  EXPECT_EQ(reason([&] { through(triangle, smoothness, .01, 5., -1.); }), invalid_input);
  EXPECT_EQ(reason([&] { through(triangle, smoothness, .01, 5., 0., {0., 0., 1.}); }),
            invalid_input);
  auto picks = triangle;
  picks.push_back({4., 2., 0.});
  picks.push_back({4., 2., 0.5});
  EXPECT_EQ(reason([&] { through(picks, performance, .001, 5., 0.); }), no_solution);
  picks.back().x = std::numeric_limits<double>::quiet_NaN();
  EXPECT_EQ(reason([&] { through(picks, performance, .01, 5., 0.); }), invalid_input);
}
} // namespace
