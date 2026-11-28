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

namespace
{
struct Section
{
  gp_Pnt centre;
  double major, minor, turn, seam;
  bool   reversed = false;
};

// The three ellipses of the archived closed-section trial.
const std::vector<Section> trial{{gp_Pnt(0, 0, 0), 12, 5, 0, 0},
                                 {gp_Pnt(4, 0, 7), 9, 6, std::atan2(1., 3.), 0},
                                 {gp_Pnt(1, 0, 17), 11, 4, M_PI / 4, 0}};

TopoDS_Shape sheetThrough(const std::vector<Section>&             family,
                          std::vector<occ::handle<Geom_Ellipse>>& ellipses)
{
  std::vector<uint32_t> profiles;
  for (const auto& s : family)
  {
    const gp_Ax2 axes(s.centre, gp::DZ(), gp_Dir(std::cos(s.turn), std::sin(s.turn), 0));
    const auto&  ellipse = ellipses.emplace_back(new Geom_Ellipse(axes, s.major, s.minor));
    const auto   edge    = BRepBuilderAPI_MakeEdge(ellipse, s.seam, s.seam + 2 * M_PI).Edge();
    TopoDS_Wire  wire    = BRepBuilderAPI_MakeWire(edge).Wire();
    if (s.reversed)
      wire.Reverse();
    profiles.push_back(BRepExt::store(session(), wire));
  }
  return BRepExt::get(session(),
                      BRepExt::skinThrough(session(), profiles, 0, 0, false, false).resultId);
}
} // namespace

TEST(BRepSkinExt, UnlikeEllipsesCorrespondByCubicsOfTheirOwnAngle)
{
  const std::vector<Section> control{{gp_Pnt(0, 0, 0), 8, 3, 0, .9},
                                     {gp_Pnt(2, -1, 5), 9, 3.2, .4, .9},
                                     {gp_Pnt(4, -2, 10), 10, 3.4, .8, .9}};
  auto                       reversed = control;
  reversed[1].reversed                = true;
  for (const auto& family : {trial, control, reversed})
  {
    std::vector<occ::handle<Geom_Ellipse>> ellipses;
    const auto                             shape   = sheetThrough(family, ellipses);
    const auto                             surface = occ::down_cast<Geom_BSplineSurface>(
      BRep_Tool::Surface(TopoDS::Face(TopExp_Explorer(shape, TopAbs_FACE).Current())));
    ASSERT_FALSE(surface.IsNull());
    ASSERT_EQ(surface->NbVKnots(), 3);
    // How far round section `i` the surface is at `u`, as the ellipse's own angle from its seam,
    // taken next to `near`.
    const auto angle = [&](int i, double u, double near) {
      const gp_Vec from(ellipses[i]->Location(), surface->Value(u, surface->VKnot(i + 1)));
      const double a =
        std::atan2(from.Dot(ellipses[i]->YAxis().Direction()) / ellipses[i]->MinorRadius(),
                   from.Dot(ellipses[i]->XAxis().Direction()) / ellipses[i]->MajorRadius())
        - family[i].seam;
      return a + 2 * M_PI * std::round((near - a) / (2 * M_PI));
    };
    // The landmarks are a third of the first section's angle apart.
    double nodes[4] = {0, 0, 0, 1};
    for (int k = 1; k < 3; ++k)
    {
      double lo = 0, hi = 1;
      for (int n = 0; n < 60; ++n)
      {
        const double mid                                   = (lo + hi) / 2;
        (angle(0, mid, M_PI) < 2 * M_PI * k / 3 ? lo : hi) = mid;
      }
      nodes[k] = (lo + hi) / 2;
    }
    for (int i = 0; i < 3; ++i)
    {
      double slopes[3][2];
      double near = angle(i, 1e-9, 0);
      for (int k = 0; k < 3; ++k)
      {
        const double step = (nodes[k + 1] - nodes[k]) / 6;
        double       at[7];
        for (int j = 0; j < 7; ++j)
          at[j] = near = angle(i, std::clamp(nodes[k] + j * step, 1e-9, 1 - 1e-9), near);
        // A cubic has no fourth difference; the angle of a conic's spline parameter has.
        for (int j = 0; j < 3; ++j)
          EXPECT_NEAR(at[j] - 4 * at[j + 1] + 6 * at[j + 2] - 4 * at[j + 3] + at[j + 4], 0., 2e-5);
        slopes[k][0] = (-11 * at[0] + 18 * at[1] - 9 * at[2] + 2 * at[3]) / (6 * step);
        slopes[k][1] = (11 * at[6] - 18 * at[5] + 9 * at[4] - 2 * at[3]) / (6 * step);
      }
      // The pieces join with one speed, round the seam as well.
      for (int k = 0; k < 3; ++k)
        EXPECT_NEAR(slopes[k][1] / slopes[(k + 1) % 3][0], 1., 1e-4);
    }
  }
}

// Vertices of the mesh the application exported for the trial, in millimetres. The first was
// 0.0826 from the sheet while the correspondence ran in the parameter of each ellipse's spline.
// What is left comes with the place of the middle section along the loft.
TEST(BRepSkinExt, UnlikeEllipsesFollowTheExportedClosedSectionTrial)
{
  std::vector<occ::handle<Geom_Ellipse>> ellipses;
  const auto                             sheet = sheetThrough(trial, ellipses);
  for (const auto& p : {gp_Pnt(-2.2339, -7.40074, 13.26124),
                        gp_Pnt(-3.8684, -1.66266, 11.66073),
                        gp_Pnt(-4.13275, -5.24678, 12.72756),
                        gp_Pnt(9.2817, -3.81353, 7.93473)})
    EXPECT_LT(BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(p).Vertex(), sheet).Value(),
              0.04);
}
