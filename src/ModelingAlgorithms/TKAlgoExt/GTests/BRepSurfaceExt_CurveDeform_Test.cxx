// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepSurfaceExt_DeformUvn.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRep_Tool.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <gp_Circ.hxx>
#include <gtest/gtest.h>

namespace
{
using namespace BRepExt;
using namespace BRepExtTest;

TEST(BRepSurfaceExt, CurveDeformTakesSheetsToAnnularSectorsAtEqualArcLength)
{
  for (int seed : {1, 3})
  {
    const double radius = 9. + 2 * seed, theta = .8 + .13 * seed, length = 6. + seed;
    const double low = .4, high = 1.3 + .17 * seed, tol = 2.e-5;
    const auto   sheet = BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), 0., length, low, high).Face();
    const auto   line  = BRepBuilderAPI_MakeEdge(gp_Pnt(), gp_Pnt(length, 0, 0)).Edge();
    const gp_Ax2 axes(gp_Pnt(0, radius, 0), gp::DZ(), gp_Dir(0, -1, 0));
    const auto   arc = BRepBuilderAPI_MakeEdge(gp_Circ(axes, radius), 0., theta).Edge();
    BodyDeformSettings settings;
    settings.offset.z = .27 * seed;
    const auto result = deformBodyWithSupports(session(),
                                               store(session(), sheet),
                                               store(session(), line),
                                               store(session(), arc),
                                               settings,
                                               tol,
                                               {failureHash(sheet)},
                                               failureHashBound);
    const auto out    = TopoDS::Face(get(session(), result.evolution.resultId));
    EXPECT_TRUE(BRepCheck_Analyzer(out).IsValid());
    EXPECT_NEAR(area(out),
                .5 * theta * ((radius - low) * (radius - low) - (radius - high) * (radius - high)),
                10. * tol);
    const BRepAdaptor_Surface surface(out);
    for (double t : {0., .137, .405, .71, 1.})
      for (double s : {0., .27, .68, 1.})
      {
        const double rho = radius - (low + (high - low) * s), a = t * theta;
        const gp_Pnt expected(rho * std::sin(a), radius - rho * std::cos(a), settings.offset.z);
        const auto   point = surface.Value(
          surface.FirstUParameter() + t * (surface.LastUParameter() - surface.FirstUParameter()),
          surface.FirstVParameter() + s * (surface.LastVParameter() - surface.FirstVParameter()));
        EXPECT_LT(point.Distance(expected), 2. * tol);
      }
    EXPECT_LE(result.faceResidual, tol);
    EXPECT_EQ(result.evolution.modified.size(), 3u);
  }
}

TEST(BRepSurfaceExt, CurveDeformScalesAndTranslatesTwoCuboidsAlongStraightWires)
{
  for (int seed : {1, 2})
  {
    const double span = 6. + seed, ratio = 1.25 + .12 * seed, width = 2. + .17 * seed,
                 height = 1. + .15 * seed, z = 3. + seed;
    const auto   box = BRepPrimAPI_MakeBox(gp_Pnt(0, 1, -height / 2.), span, width, height).Shape();
    const auto   line =
      BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Pnt(), gp_Pnt(span, 0, 0)).Edge()).Wire();
    const auto target =
      BRepBuilderAPI_MakeWire(
        BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, z), gp_Pnt(span * ratio, 0, z)).Edge())
        .Wire();
    BodyDeformSettings settings;
    settings.scale.z   = 1.4;
    const double tol   = 2.e-5;
    const auto   out   = deformBodyWithSupports(session(),
                                                store(session(), box),
                                                store(session(), line),
                                                store(session(), target),
                                                settings,
                                                tol,
                                                {},
                                                failureHashBound);
    const auto&  solid = get(session(), out.evolution.resultId);
    EXPECT_EQ(solid.ShapeType(), TopAbs_SOLID);
    EXPECT_TRUE(BRepCheck_Analyzer(solid).IsValid());
    EXPECT_NEAR(volume(solid), span * ratio * width * height * settings.scale.z, 1.e-5);
    for (TopExp_Explorer it(solid, TopAbs_VERTEX); it.More(); it.Next())
    {
      const auto p = BRep_Tool::Pnt(TopoDS::Vertex(it.Current()));
      EXPECT_LT(std::min(std::abs(p.X()), std::abs(p.X() - span * ratio)), tol);
      EXPECT_LT(std::min(std::abs(p.Y() - 1.), std::abs(p.Y() - 1. - width)), tol);
      EXPECT_NEAR(std::abs(p.Z() - z), height * settings.scale.z / 2., tol);
    }
  }
}

TEST(BRepSurfaceExt, CurveDeformRefusesMixedClosedAndCurvedReferences)
{
  const auto face =
    store(session(), BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), 0., 5., 1., 2.).Face());
  const auto    line = store(session(), BRepBuilderAPI_MakeEdge(gp_Pnt(), gp_Pnt(5, 0, 0)).Edge());
  const gp_Circ circle(gp::XOY(), 5.);
  const auto    arc    = store(session(), BRepBuilderAPI_MakeEdge(circle, 0., 1.).Edge());
  const auto    closed = store(session(), BRepBuilderAPI_MakeEdge(circle).Edge());
  const BodyDeformSettings options;
  EXPECT_THROW(
    deformBodyWithSupports(session(), face, face, line, options, 1.e-5, {}, failureHashBound),
    Failure);
  EXPECT_THROW(
    deformBodyWithSupports(session(), face, line, closed, options, 1.e-5, {}, failureHashBound),
    Failure);
  EXPECT_THROW(
    deformBodyWithSupports(session(), face, arc, line, options, 1.e-5, {}, failureHashBound),
    Failure);
}
} // namespace
