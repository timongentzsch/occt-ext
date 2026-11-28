// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Ellipse.hxx>
#include <gtest/gtest.h>

using namespace BRepExtTest;

TEST(BRepSkinExt, ClosedLoftIgnoresSubToleranceRoundingOfOnePeriod)
{
  for (const int count : {3, 5})
  {
    std::vector<uint32_t>                  exact, rounded;
    std::vector<occ::handle<Geom_Ellipse>> ellipses;
    for (int i = 0; i < count; ++i)
    {
      const gp_Ax2 axes(gp_Pnt(2 * i, -i, 5 * i),
                        gp::DZ(),
                        gp_Dir(std::cos(0.4 * i), std::sin(0.4 * i), 0));
      const auto&  ellipse = ellipses.emplace_back(new Geom_Ellipse(axes, 8 + i, 3. + 0.2 * i));
      const double seam    = 0.3 * count;
      const auto   wire    = [&](double span) {
        const auto edge = BRepBuilderAPI_MakeEdge(ellipse, seam, seam + span).Edge();
        return BRepExt::store(session(), BRepBuilderAPI_MakeWire(edge).Wire());
      };
      exact.push_back(wire(ellipse->Period()));
      rounded.push_back(wire(ellipse->Period() + (i % 2 ? -1 : 1) * 2e-10));
    }
    const auto loft = [](const std::vector<uint32_t>& profiles) {
      const auto  made  = BRepExt::skinThrough(session(), profiles, 0, 0, false, false);
      const auto& shape = BRepExt::get(session(), made.resultId);
      return occ::down_cast<Geom_BSplineSurface>(
        BRep_Tool::Surface(TopoDS::Face(TopExp_Explorer(shape, TopAbs_FACE).Current())));
    };
    const auto a = loft(exact), b = loft(rounded);
    ASSERT_FALSE(a.IsNull());
    ASSERT_FALSE(b.IsNull());
    ASSERT_EQ(b->NbVKnots(), count);
    for (int j = 0; j < 24; ++j)
    {
      const double u = j / 24.;
      for (int i = 0; i < count; ++i)
      {
        const gp_Pnt p       = b->Value(u, b->VKnot(i + 1));
        const auto&  ellipse = ellipses[i];
        const gp_Vec from(ellipse->Location(), p);
        const double x = from.Dot(ellipse->XAxis().Direction()) / ellipse->MajorRadius();
        const double y = from.Dot(ellipse->YAxis().Direction()) / ellipse->MinorRadius();
        EXPECT_NEAR(p.Z(), ellipse->Location().Z(), 1e-7);
        EXPECT_NEAR(x * x + y * y, 1., 1e-6);
      }
      for (int k = 1; k < 12; ++k)
        EXPECT_LT(a->Value(u, k / 12.).Distance(b->Value(u, k / 12.)), 1e-7);
    }
  }
}
