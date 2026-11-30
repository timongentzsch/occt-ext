// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepSurfaceExt_Bridge.hxx>
#include <BRepSurfaceExt_DeformUvn.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRep_Tool.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2dAPI_InterCurveCurve.hxx>
#include <GeomAPI.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Plane.hxx>
#include <gp_Circ.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <gtest/gtest.h>

namespace
{
using namespace BRepExt;
using namespace BRepExtTest;

TEST(BRepSurfaceExt_ReviewFixes, DeformUsesTrimmedSplineTarget)
{
  NCollection_Array2<gp_Pnt> poles(1, 2, 1, 2);
  poles(1, 1) = gp_Pnt(0, 0, 1);
  poles(1, 2) = gp_Pnt(0, 4, -1);
  poles(2, 1) = gp_Pnt(6, 0, -1);
  poles(2, 2) = gp_Pnt(6, 4, 1);
  NCollection_Array1<double> knots(1, 2);
  knots(1) = 0;
  knots(2) = 1;
  NCollection_Array1<int> mults(1, 2);
  mults.Init(2);
  Handle(Geom_BSplineSurface) basis =
    new Geom_BSplineSurface(poles, knots, knots, mults, mults, 1, 1);
  Handle(Geom_RectangularTrimmedSurface) trim =
    new Geom_RectangularTrimmedSurface(basis, .1, .7, .2, .9);
  const auto target = BRepBuilderAPI_MakeFace(trim, 1e-7).Face();
  ASSERT_TRUE(BRep_Tool::Surface(target)->IsKind(STANDARD_TYPE(Geom_RectangularTrimmedSurface)));
  const auto flat = store(session(), BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), 0, 1, 0, 1).Face());
  const auto result = deformBodyWithSupports(session(),
                                             flat,
                                             flat,
                                             store(session(), target),
                                             {},
                                             1e-5,
                                             {},
                                             failureHashBound);
  const BRepAdaptor_Surface out(TopoDS::Face(get(session(), result.evolution.resultId)));
  for (double u : {0., .37, 1.})
    for (double v : {0., .63, 1.})
      EXPECT_LT(out.Value(u, v).Distance(basis->Value(.1 + .6 * u, .2 + .7 * v)), 1e-5);
}

TEST(BRepSurfaceExt_ReviewFixes, LocatedCurveDeformAgreesWithBakedPlacement)
{
  gp_Trsf rotation;
  rotation.SetRotation(gp::OX(), M_PI / 2);
  const auto reference =
    store(session(), BRepBuilderAPI_MakeEdge(gp_Pnt(), gp_Pnt(10, 0, 0)).Edge());
  const auto deform = [&](bool bake) {
    const gp_Ax3 plane = bake ? gp_Ax3(gp::XOY()).Transformed(rotation) : gp_Ax3(gp::XOY());
    gp_Ax2       circle(gp_Pnt(0, 12, 0), gp::DZ(), gp_Dir(0, -1, 0));
    if (bake)
      circle.Transform(rotation);
    auto arc = BRepBuilderAPI_MakeEdge(gp_Circ(circle, 12), 0., M_PI / 2).Edge();
    // Retain the planar representation that FindSurface resolves before fitting a new plane.
    const gp_Ax2d axis(gp_Pnt2d(0, 12), gp_Dir2d(0, -1));
    BRep_Builder().UpdateEdge(arc, new Geom2d_Circle(axis, 12), new Geom_Plane(plane), {}, 1e-7);
    auto sheet = BRepBuilderAPI_MakeFace(gp_Pln(plane), 0, 10, 1, 2).Face();
    if (!bake)
    {
      arc.Move(rotation);
      sheet.Move(rotation);
    }
    const auto moved = deformBodyWithSupports(session(),
                                              store(session(), sheet),
                                              reference,
                                              store(session(), arc),
                                              {},
                                              1e-5,
                                              {},
                                              failureHashBound);
    return BRepAdaptor_Surface(TopoDS::Face(get(session(), moved.evolution.resultId)));
  };
  const auto baked = deform(true), located = deform(false);
  for (double u : {0., .31, .79, 1.})
    for (double v : {0., .64, 1.})
    {
      const double r = 11 - v, angle = u * M_PI / 2;
      const gp_Pnt expected(r * std::sin(angle), 0, 12 - r * std::cos(angle));
      EXPECT_LT(located.Value(u, v).Distance(baked.Value(u, v)), 1e-5);
      EXPECT_LT(located.Value(u, v).Distance(expected), 1e-5);
    }
}

TEST(BRepSurfaceExt_ReviewFixes, PlaneNormalIsIndependentOfLengthTolerance)
{
  const auto sheet =
    store(session(), BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), 0, 1000, 20, 40).Face());
  const auto line = store(session(), BRepBuilderAPI_MakeEdge(gp_Pnt(), gp_Pnt(1000, 0, 0)).Edge());
  const auto strips = deformSupports(session(), line, line, sheet, 1.);
  EXPECT_EQ(get(session(), strips.resultId).ShapeType(), TopAbs_COMPOUND);
}

TEST(BRepSurfaceExt_ReviewFixes, SmoothWallBridgeHasNoTransverseLoop)
{
  const auto wall = [](double angle) {
    gp_Ax3 plane(gp_Pnt(), gp_Dir(0, -std::sin(angle), std::cos(angle)), gp::DX());
    return store(session(), BRepBuilderAPI_MakeFace(gp_Pln(plane), 0, 10, 0, 5).Face());
  };
  for (const auto [angle, tension] : {std::pair{M_PI / 2, 10.}, {1.2, 2.5}, {2.4, 3.}})
  {
    SCOPED_TRACE(::testing::Message() << "angle " << angle << ", tension " << tension);
    const BridgeWallPair pair{{wall(0)}, {wall(angle)}};
    EvolutionData        result;
    try
    {
      result = bridgeWalls(session(),
                           {pair},
                           BridgeShape::Smooth,
                           {std::sqrt(2.), tension, BridgeTrim::None},
                           1e-6);
    }
    catch (const Failure& failure)
    {
      EXPECT_STREQ(failure.reason.c_str(), no_solution);
      EXPECT_NE(angle, 1.2) << "The oblique section at tension 2.5 is regular";
      continue;
    }
    int blends = 0;
    for (TopExp_Explorer it(get(session(), result.resultId), TopAbs_FACE); it.More(); it.Next())
    {
      const auto surface = BRep_Tool::Surface(TopoDS::Face(it.Current()));
      if (!surface->IsKind(STANDARD_TYPE(Geom_BSplineSurface)))
        continue;
      ++blends;
      const auto                section = surface->UIso(.5);
      const gp_Pln              plane(section->Value(0), gp::DX());
      Geom2dAPI_InterCurveCurve intersections(GeomAPI::To2d(section, plane), 1e-8);
      ASSERT_TRUE(intersections.Intersector().IsDone());
      EXPECT_EQ(intersections.NbPoints(), 0);
      EXPECT_EQ(intersections.NbSegments(), 0);
    }
    EXPECT_EQ(blends, 1);
  }
}

TEST(BRepSurfaceExt_ReviewFixes, ReblendRefusesPlaneIdentity)
{
  const auto flat = store(session(), BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), 0, 5, 0, 3).Face());
  BodyDeformSettings settings;
  const auto         deform = [&] {
    return deformBodyWithSupports(session(),
                                  flat,
                                  flat,
                                  flat,
                                  settings,
                                  1e-5,
                                          {},
                                  failureHashBound);
  };
  EXPECT_NEAR(area(get(session(), deform().evolution.resultId)), 15., 1e-7);
  settings.reblend = true;
  try
  {
    deform();
    FAIL() << "Reblend must report its refusal";
  }
  catch (const Failure& failure)
  {
    EXPECT_EQ(failure.reason, unsupported_geometry);
  }
}
} // namespace
