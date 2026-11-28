// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <ElCLib.hxx>
#include <gp_Circ.hxx>
#include <gtest/gtest.h>

using namespace BRepExtTest;

// In the radial normal planes of a circle, a radial segment traces an annular sector.
// Both guide ends are interior to the spine, and the profile is between them.
TEST(BRepSkinExt, FiniteGuideClipsBothEndsOfACurvedSweep)
{
  auto wire = [](const TopoDS_Edge& edge) {
    return BRepExt::store(session(), BRepBuilderAPI_MakeWire(edge).Wire());
  };
  const gp_Ax2 frame(gp_Pnt(4, -3, 7), gp_Dir(1, -2, 3));
  for (double R : {9., 18.})
  {
    const double  w = R / 3, from = R < 10 ? 0.18 : 0.31, to = R < 10 ? 1.07 : 1.2;
    const gp_Circ inner(frame, R), outer(frame, R + w), contact(frame, R + w / 2);
    const auto    profile =
      wire(BRepBuilderAPI_MakeEdge(ElCLib::Value(0.7, inner), ElCLib::Value(0.7, outer)).Edge());
    const auto path = wire(BRepBuilderAPI_MakeEdge(inner, 0., 1.45).Edge());
    auto       edge = BRepBuilderAPI_MakeEdge(contact, from, to).Edge();
    for (bool backwards : {false, true})
    {
      const auto  guide  = wire(backwards ? TopoDS::Edge(edge.Reversed()) : edge);
      const auto  result = BRepExt::sweepFramed(session(),
                                                profile,
                                                path,
                                                0.,
                                                1.,
                                                {guide},
                                                BRepExt::GuideMethod::Point,
                                                1.e-6,
                                                false);
      const auto& sheet  = BRepExt::get(session(), result.resultId);
      ASSERT_TRUE(BRepCheck_Analyzer(sheet).IsValid());
      EXPECT_NEAR(area(sheet), (to - from) * w * (R + w / 2), 2e-5);
      for (double angle : {from, to})
        for (const auto& rim : {inner, outer})
        {
          const gp_Pnt corner = ElCLib::Value(angle, rim);
          double       gap    = RealLast();
          for (TopExp_Explorer it(sheet, TopAbs_VERTEX); it.More(); it.Next())
            gap = std::min(gap, BRep_Tool::Pnt(TopoDS::Vertex(it.Current())).Distance(corner));
          EXPECT_LT(gap, 1.e-6);
        }
    }
  }
}
