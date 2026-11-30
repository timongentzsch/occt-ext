// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"

#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepLib.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRep_Builder.hxx>
#include <GCE2d_MakeSegment.hxx>
#include <Geom_BezierSurface.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <gp_Cylinder.hxx>

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <iterator>

using namespace BRepExtTest;

namespace
{

// A "solid" built on a shell of five of the six faces of a box: closed nowhere, so any checker must
// reject it.
TopoDS_Solid openSolid()
{
  const TopoDS_Shape box = BRepPrimAPI_MakeBox(5, 4, 3).Shape();
  BRep_Builder       builder;
  TopoDS_Shell       shell;
  builder.MakeShell(shell);
  int count = 0;
  for (TopExp_Explorer it(box, TopAbs_FACE); it.More() && count < 5; it.Next(), ++count)
    builder.Add(shell, it.Current());
  return BRepBuilderAPI_MakeSolid(shell).Solid();
}

} // namespace

// Valid and invalid bodies get the verdict of the full checker, and the report is empty exactly
// when the body is valid.
TEST(BRepToolsExtChecks, AgreesWithTheFullCheckerOnValidAndInvalidBodies)
{
  const TopoDS_Shape box = BRepPrimAPI_MakeBox(5, 4, 3).Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(box).IsValid());
  EXPECT_TRUE(BRepExt::invalidity(box).empty());
  const TopoDS_Solid open = openSolid();
  EXPECT_FALSE(BRepCheck_Analyzer(open).IsValid());
  EXPECT_FALSE(BRepExt::invalidity(open).empty());
}

// For the result of an operation, the incremental check finds what is wrong in what the operation
// made (a shell that is not closed is new, so it is reported) and agrees with the full check on a
// valid result of a real fillet, whose faces are partly new and partly shared with the input.
TEST(BRepToolsExtChecks, IncrementalCheckLooksAtWhatTheOperationMade)
{
  const TopoDS_Shape box = BRepPrimAPI_MakeBox(5, 4, 3).Shape();
  EXPECT_FALSE(BRepExt::invalidity(openSolid(), box).empty());
  BRepFilletAPI_MakeFillet maker(box);
  for (TopExp_Explorer it(box, TopAbs_EDGE); it.More(); it.Next())
    maker.Add(0.5, TopoDS::Edge(it.Current()));
  maker.Build();
  ASSERT_TRUE(maker.IsDone());
  const TopoDS_Shape filleted = maker.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(filleted).IsValid());
  EXPECT_TRUE(BRepExt::invalidity(filleted, box).empty());
}

TEST(BRepToolsExtBounds, FullAndTrimmedQuadraticPatch)
{
  // Trimming the paraboloid z = x(1-x) + y(1-y) can move its maximum onto a boundary edge.
  NCollection_Array2<gp_Pnt> poles(1, 3, 1, 3);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      poles(i + 1, j + 1) = gp_Pnt(i * .5, j * .5, (i == 1 ? .5 : 0) + (j == 1 ? .5 : 0));
  for (double ratio : {1., 2.})
  {
    SCOPED_TRACE(ratio);
    // Geometric weights reparameterize each coordinate, preserving the same physical paraboloid.
    const auto chart = [ratio](double t) { return ratio * t / (1 + (ratio - 1) * t); };
    NCollection_Array2<double> weights(1, 3, 1, 3);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        weights(i + 1, j + 1) = std::pow(ratio, i + j);
    const Handle(Geom_BezierSurface) surface = new Geom_BezierSurface(poles, weights);
    for (double side : {1., .6, .8})
    {
      SCOPED_TRACE(side);
      TopoDS_Face face;
      if (side == 1)
        face = BRepBuilderAPI_MakeFace(surface, Precision::Confusion()).Face();
      else
      {
        const gp_Pnt2d          points[] = {{0, 0}, {side, 0}, {0, side}};
        BRepBuilderAPI_MakeWire wire;
        for (int i = 0; i < 3; ++i)
          wire.Add(
            BRepBuilderAPI_MakeEdge(GCE2d_MakeSegment(points[i], points[(i + 1) % 3]).Value(),
                                    surface));
        face = BRepBuilderAPI_MakeFace(surface, wire.Wire()).Face();
        ASSERT_TRUE(BRepLib::BuildCurves3d(face, 1e-9));
      }
      const auto id     = BRepExt::store(session(), face);
      const auto bounds = BRepExt::boundingBox(session(), id);
      BRepExt::release(session(), id);
      ASSERT_EQ(bounds.size(), 6u);
      const double peak       = std::min(.5, chart(side / 2));
      const double expected[] = {0, 0, 0, chart(side), chart(side), 2 * peak * (1 - peak)};
      for (int axis = 0; axis < 6; ++axis)
        EXPECT_NEAR(bounds[axis], expected[axis], 3 * Precision::Confusion());
    }
  }
}

TEST(BRepToolsExtDimensions, CylinderWallAndSolidReportTheSameFrame)
{
  const gp_Ax3 frame(gp_Pnt(2, -5, 7), gp_Dir(1, -3, 2));
  for (double scale : {.2, 4.})
  {
    const double      radius = 2 * scale, first = -3 * scale, last = 5 * scale;
    const gp_Pnt      base = frame.Location().Translated(gp_Vec(frame.Direction()) * first);
    const gp_Ax2      axes(base, frame.Direction(), frame.XDirection());
    const gp_Cylinder cylinder(frame, radius);
    const auto        wall  = BRepBuilderAPI_MakeFace(cylinder, 0., 2 * M_PI, first, last).Face();
    const auto        solid = BRepPrimAPI_MakeCylinder(axes, radius, last - first).Shape();
    const double      expected[] = {2.,
                                    base.X(),
                                    base.Y(),
                                    base.Z(),
                                    axes.XDirection().X(),
                                    axes.XDirection().Y(),
                                    axes.XDirection().Z(),
                                    axes.YDirection().X(),
                                    axes.YDirection().Y(),
                                    axes.YDirection().Z(),
                                    axes.Direction().X(),
                                    axes.Direction().Y(),
                                    axes.Direction().Z(),
                                    2 * radius,
                                    last - first,
                                    0.};
    for (const TopoDS_Shape& shape : {TopoDS_Shape(wall), solid})
    {
      const auto id         = BRepExt::store(session(), shape);
      const auto dimensions = BRepExt::primitiveDimensions(session(), id, Precision::Confusion());
      BRepExt::release(session(), id);
      ASSERT_EQ(dimensions.size(), std::size(expected));
      for (size_t i = 0; i < dimensions.size(); ++i)
        EXPECT_NEAR(dimensions[i], expected[i], Precision::Confusion());
    }
    const auto partial = BRepBuilderAPI_MakeFace(cylinder, 0., M_PI, first, last).Face();
    const auto id      = BRepExt::store(session(), partial);
    EXPECT_TRUE(BRepExt::primitiveDimensions(session(), id, Precision::Confusion()).empty());
    BRepExt::release(session(), id);
  }
}
