// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <gp_Circ.hxx>
#include <gtest/gtest.h>

using namespace BRepExtTest;

namespace
{
uint32_t point(double x, double y, double z)
{
  return BRepExt::store(session(), BRepBuilderAPI_MakeVertex(gp_Pnt(x, y, z)).Vertex());
}
} // namespace

TEST(BRepSkinExt, LoftLimitsRetainDirectedIntervalsOfCompositeProfiles)
{
  for (const bool onePick : {false, true})
  {
    const double                    h = onePick ? 7. : 3.;
    std::vector<BRepExt::LoftRange> ranges;
    for (const double z : {0., h})
    {
      // The second edge's native curve runs against the wire traversal.
      const auto a = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, z), gp_Pnt(10, 0, z)).Edge();
      auto       b = BRepBuilderAPI_MakeEdge(gp_Pnt(10, 8, z), gp_Pnt(10, 0, z)).Edge();
      b.Reverse();
      const auto wire = BRepExt::store(session(), BRepBuilderAPI_MakeWire(a, b).Wire());
      const auto end  = point(10, 5, z);
      if (onePick)
        ranges.push_back({wire, end, 0, true});
      else
        ranges.push_back({wire, point(4, 0, z), end, false});
    }
    const auto  made   = BRepExt::skinSections(session(), ranges, {}, 1e-7);
    const auto& result = BRepExt::get(session(), made.resultId);
    EXPECT_NEAR(area(result), (onePick ? 15. : 11.) * h, 1e-5);
    for (double z : {0., .5 * h, h})
    {
      for (auto p : {gp_Pnt(10, 5, z), gp_Pnt(10, 0, z), gp_Pnt(onePick ? 0. : 4., 0, z)})
        EXPECT_NEAR(
          BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(p).Vertex(), result).Value(),
          0.,
          1e-7);
      EXPECT_NEAR(
        BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(10, 7, z)).Vertex(), result)
          .Value(),
        2.,
        1e-7);
    }
  }
}

TEST(BRepSkinExt, LoftLimitsChooseEitherCircularArcAcrossTheSeam)
{
  for (const double r : {4., 7.5})
    for (const bool reverse : {false, true})
    {
      const double                    h = .8 * r;
      std::vector<BRepExt::LoftRange> ranges;
      for (double z : {0., h})
      {
        const auto section =
          BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(0, 0, z), gp::DZ()), r)).Edge();
        const double d = r / std::sqrt(2.);
        ranges.push_back(
          {BRepExt::store(session(), section), point(d, -d, z), point(d, d, z), reverse});
      }
      const auto  made   = BRepExt::skinSections(session(), ranges, {}, 1e-7);
      const auto& result = BRepExt::get(session(), made.resultId);
      EXPECT_NEAR(area(result), r * h * M_PI * (reverse ? 1.5 : .5), 1e-5);
      const auto witness = BRepBuilderAPI_MakeVertex(gp_Pnt(reverse ? -r : r, 0, h / 2)).Vertex();
      EXPECT_NEAR(BRepExtrema_DistShapeShape(witness, result).Value(), 0., 1e-7);
    }
}

TEST(BRepSkinExt, LoftLimitsRejectOffProfileAndEmptyRanges)
{
  const auto edge =
    BRepExt::store(session(), BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0)).Edge());
  const auto other =
    BRepExt::store(session(), BRepBuilderAPI_MakeEdge(gp_Pnt(0, 4, 0), gp_Pnt(10, 4, 0)).Edge());
  const auto p = point(6, 0, 0);
  for (BRepExt::LoftRange bad :
       {BRepExt::LoftRange{edge, point(5, 1, 0)}, {edge, p, p}, {edge, p, point(2, 0, 0)}})
  {
    try
    {
      BRepExt::skinSections(session(), {bad, {other}}, {}, 1e-7);
      FAIL() << "invalid range accepted";
    }
    catch (const BRepExt::Failure& f)
    {
      EXPECT_EQ(f.reason, BRepExt::invalid_input);
    }
  }
}
