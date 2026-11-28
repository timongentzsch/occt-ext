// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"

#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <ElSLib.hxx>
#include <TopExp.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>
#include <gtest/gtest.h>

using namespace BRepExtTest;

namespace
{
TopoDS_Shape imprint(const TopoDS_Shape&        sheet,
                     const gp_Pln&              plane,
                     double                     from,
                     double                     to,
                     double                     v,
                     BRepExt::ImprintMethod     method,
                     BRepExt::ImprintCompletion completion)
{
  const gp_Vec up(plane.Axis().Direction());
  auto         line   = BRepBuilderAPI_MakeEdge(ElSLib::Value(from, v, plane).Translated(up * 3),
                                                ElSLib::Value(to, v, plane).Translated(up * 3));
  const auto   curve  = BRepExt::store(session(), BRepBuilderAPI_MakeWire(line.Edge()).Wire());
  const auto   result = BRepExt::imprintCurves(session(),
                                               BRepExt::store(session(), sheet),
                                               {curve},
                                               method,
                                               {-up.X(), -up.Y(), -up.Z()},
                                               false,
                                               false,
                                               completion,
                                               {},
                                               10000);
  return BRepExt::get(session(), result.resultId);
}

// All straight pieces on the expected line, counted once even when shared by two faces.
void checkTrace(const TopoDS_Shape& result, const gp_Pln& plane, double v, double from, double to)
{
  double lo = RealLast(), hi = -RealLast(), sum = 0.;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> edges;
  TopExp::MapShapes(result, TopAbs_EDGE, edges);
  for (const auto& shape : edges)
  {
    const auto edge = TopoDS::Edge(shape);
    const auto a    = BRep_Tool::Pnt(TopExp::FirstVertex(edge));
    const auto b    = BRep_Tool::Pnt(TopExp::LastVertex(edge));
    double     u1, v1, u2, v2;
    ElSLib::Parameters(plane, a, u1, v1);
    ElSLib::Parameters(plane, b, u2, v2);
    if (!near(v1, v) || !near(v2, v) || !near(a.Distance(b), length(edge))
        || plane.Distance(a) > 1e-6 || plane.Distance(b) > 1e-6)
      continue;
    lo = std::min({lo, u1, u2});
    hi = std::max({hi, u1, u2});
    sum += a.Distance(b);
  }
  EXPECT_NEAR(lo, from, 1e-6);
  EXPECT_NEAR(hi, to, 1e-6);
  EXPECT_NEAR(sum, to - from, 1e-6);
}
} // namespace

TEST(BRepBooleanExt, ImprintCompletionCrossesDivisionsOnlyForBoundary)
{
  using BRepExt::ImprintCompletion;
  for (bool tilted : {false, true})
  {
    const gp_Pln plane = tilted ? gp_Pln(gp_Pnt(-3, 8, 5), gp_Dir(1, 2, 3)) : gp_Pln(gp::XOY());
    const double w = tilted ? 7 : 4, h = tilted ? 9 : 6, v = h / 3;
    BRepBuilderAPI_Sewing sew;
    for (int i = 0; i < 3; ++i)
      sew.Add(BRepBuilderAPI_MakeFace(plane, i * w, (i + 1) * w, 0, h).Face());
    sew.Perform();
    const auto sheet = sew.SewedShape();
    for (auto mode :
         {ImprintCompletion::None, ImprintCompletion::Extend, ImprintCompletion::Boundary})
    {
      SCOPED_TRACE(::testing::Message() << "tilted " << tilted << " completion " << int(mode));
      const auto method =
        tilted ? BRepExt::ImprintMethod::Normal : BRepExt::ImprintMethod::Direction;
      const auto result = imprint(sheet, plane, 1.25 * w, 1.75 * w, v, method, mode);
      EXPECT_NEAR(area(result), 3 * w * h, 1e-6);
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> faces;
      TopExp::MapShapes(result, TopAbs_FACE, faces);
      const bool extend   = mode == ImprintCompletion::Extend,
                 boundary = mode == ImprintCompletion::Boundary;
      EXPECT_EQ(faces.Extent(), boundary ? 6 : extend ? 4 : 3);
      checkTrace(result,
                 plane,
                 v,
                 boundary ? 0
                 : extend ? w
                          : 1.25 * w,
                 boundary ? 3 * w
                 : extend ? 2 * w
                          : 1.75 * w);
    }
  }
}

TEST(BRepBooleanExt, ImprintCompletionStopsAtTheNearSideOfAHole)
{
  const gp_Pln            plane(gp::XOY());
  BRepBuilderAPI_MakeFace right(plane, 4, 10, 0, 6);
  auto                    hole =
    BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2({7, 3, 0}, gp::DZ()), 1)).Edge())
      .Wire();
  hole.Reverse();
  right.Add(hole);
  BRepBuilderAPI_Sewing sew;
  sew.Add(BRepBuilderAPI_MakeFace(plane, 0, 4, 0, 6).Face());
  sew.Add(right.Face());
  sew.Perform();
  const auto result = imprint(sew.SewedShape(),
                              plane,
                              1,
                              2,
                              3,
                              BRepExt::ImprintMethod::Direction,
                              BRepExt::ImprintCompletion::Boundary);
  EXPECT_NEAR(area(result), 60 - M_PI, 1e-6);
  checkTrace(result, plane, 3, 0, 6);
}

TEST(BRepBooleanExt, ImprintCompletionReportsAnUnresolvedCrease)
{
  const gp_Pln               plane(gp::XOY());
  BRepBuilderAPI_MakePolygon wall;
  for (const gp_Pnt& p : {gp_Pnt(4, 0, 0), gp_Pnt(4, 4, 0), gp_Pnt(4, 4, -3), gp_Pnt(4, 0, -3)})
    wall.Add(p);
  wall.Close();
  BRepBuilderAPI_Sewing sew;
  sew.Add(BRepBuilderAPI_MakeFace(plane, 0, 4, 0, 4).Face());
  sew.Add(BRepBuilderAPI_MakeFace(wall.Wire()).Face());
  sew.Perform();
  try
  {
    imprint(sew.SewedShape(),
            plane,
            1,
            2,
            1,
            BRepExt::ImprintMethod::Direction,
            BRepExt::ImprintCompletion::Boundary);
    FAIL() << "a crease needs a continuation rule";
  }
  catch (const BRepExt::Failure& error)
  {
    EXPECT_EQ(error.reason, BRepExt::unsupported_geometry);
  }
}
