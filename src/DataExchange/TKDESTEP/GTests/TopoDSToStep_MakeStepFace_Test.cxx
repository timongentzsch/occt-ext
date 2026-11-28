// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <gtest/gtest.h>

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <GProp_GProps.hxx>
#include <STEPControl_Reader.hxx>
#include <STEPControl_Writer.hxx>
#include <TopoDS_Wire.hxx>
#include <gp.hxx>

#include <cmath>
#include <sstream>

namespace
{
void checkRevolvedMeridian(const TopoDS_Edge& theMeridian,
                           const gp_Pnt&      theStart,
                           const gp_Pnt&      theEnd,
                           double             theVolume)
{
  const TopoDS_Wire aWire =
    BRepBuilderAPI_MakeWire(theMeridian, BRepBuilderAPI_MakeEdge(theEnd, theStart));
  const TopoDS_Shape aSolid =
    BRepPrimAPI_MakeRevol(BRepBuilderAPI_MakeFace(aWire), gp_Ax1(theStart, gp::DZ()));
  STEPControl_Writer aWriter;
  ASSERT_EQ(aWriter.Transfer(aSolid, STEPControl_AsIs), IFSelect_RetDone);
  std::stringstream aStep;
  ASSERT_EQ(aWriter.WriteStream(aStep), IFSelect_RetDone);
  STEPControl_Reader aReader;
  ASSERT_EQ(aReader.ReadStream("meridian.step", aStep), IFSelect_RetDone);
  ASSERT_EQ(aReader.TransferRoots(), 1);
  for (const TopoDS_Shape& aShape : {aSolid, aReader.OneShape()})
  {
    ASSERT_TRUE(BRepCheck_Analyzer(aShape).IsValid());
    GProp_GProps aProps;
    BRepGProp::VolumePropertiesGK(aShape, aProps, 1.e-9, true, true);
    EXPECT_NEAR(aProps.Mass(), theVolume, 1.e-8 * theVolume);
  }
}
} // namespace

TEST(TopoDSToStep_MakeStepFaceTest, PreservesMinorAndMajorMeridianArcs)
{
  for (const double aCenter : {-1.2, 2.7})
  {
    SCOPED_TRACE(aCenter);
    constexpr double aRadius = 4.1;
    const double     h       = std::sqrt(aRadius * aRadius - aCenter * aCenter);
    const double     theta   = std::acos(-aCenter / aRadius);
    const gp_Pnt     aStart(0, 0, -h), aMid(aCenter + aRadius, 0, 0), anEnd(0, 0, h);
    // Integrate cylindrical shells over the part of the disk on the positive side of the axis.
    const double aVolume =
      4. * M_PI * (h * h * h / 3. + .5 * aCenter * (aRadius * aRadius * theta + aCenter * h));
    const auto anArc = GC_MakeArcOfCircle(aStart, aMid, anEnd).Value();
    checkRevolvedMeridian(BRepBuilderAPI_MakeEdge(anArc), aStart, anEnd, aVolume);
  }
}

TEST(TopoDSToStep_MakeStepFaceTest, PreservesASubintervalOfABoundedMeridian)
{
  // On the selected interval the radius is 2.25 t(1-t), t in [0,1], over a height of 4.
  NCollection_Array1<gp_Pnt> aPoles(1, 3);
  aPoles(1)                                  = gp_Pnt(-1.6875, 0, 0);
  aPoles(2)                                  = gp_Pnt(2.8125, 0, 4);
  aPoles(3)                                  = gp_Pnt(-1.6875, 0, 8);
  const occ::handle<Geom_BezierCurve> aCurve = new Geom_BezierCurve(aPoles);
  checkRevolvedMeridian(BRepBuilderAPI_MakeEdge(aCurve, .25, .75),
                        gp_Pnt(0, 0, 2),
                        gp_Pnt(0, 0, 6),
                        M_PI * 4. * 2.25 * 2.25 / 30.);
}
