// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"

#include <BRepToolsExt_Operations.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <Geom_BSplineCurve.hxx>
#include <gtest/gtest.h>

#include <array>

using namespace BRepExtTest;

namespace
{
TopoDS_Wire ring(double radius, double z, int spans, double seam)
{
  const double               halfArc = M_PI / spans;
  NCollection_Array1<gp_Pnt> poles(0, 2 * spans);
  NCollection_Array1<double> weights(0, 2 * spans), knots(0, spans);
  NCollection_Array1<int>    mults(0, spans);
  for (int i = 0; i <= 2 * spans; ++i)
  {
    const double angle = seam + i * halfArc;
    weights(i)         = i % 2 ? std::cos(halfArc) : 1.;
    poles(i) =
      gp_Pnt(radius * std::cos(angle) / weights(i), radius * std::sin(angle) / weights(i), z);
  }
  for (int i = 0; i <= spans; ++i)
  {
    knots(i) = i;
    mults(i) = i == 0 || i == spans ? 3 : 2;
  }
  Handle(Geom_BSplineCurve) circle = new Geom_BSplineCurve(poles, weights, knots, mults, 2);
  return BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(circle).Edge()).Wire();
}

void checkConeNet(const std::array<int, 3>& spans, const std::array<double, 3>& seams)
{
  constexpr double            slope  = -0.35;
  const auto                  radius = [](double z) { return 8. + slope * z; };
  const std::array<double, 3> heights{0., 4., 13.};
  std::vector<uint32_t>       profiles, guides;
  for (size_t i = 0; i < heights.size(); ++i)
    profiles.push_back(
      BRepExt::store(session(), ring(radius(heights[i]), heights[i], spans[i], seams[i])));
  for (double angle : {0.57, 2.41, 4.86})
  {
    const auto point = [&](double z) {
      return gp_Pnt(radius(z) * std::cos(angle), radius(z) * std::sin(angle), z);
    };
    const auto edge = BRepBuilderAPI_MakeEdge(point(heights.front()), point(heights.back())).Edge();
    guides.push_back(BRepExt::store(session(), BRepBuilderAPI_MakeWire(edge).Wire()));
  }
  const auto                built = BRepExt::skinGordon(session(), profiles, guides, false, 1.e-6);
  const BRepAdaptor_Surface surface(TopoDS::Face(BRepExt::get(session(), built.resultId)));
  for (int i = 0; i <= 37; ++i)
    for (int j = 0; j <= 19; ++j)
    {
      const double u = surface.FirstUParameter()
                       + (surface.LastUParameter() - surface.FirstUParameter()) * i / 37.;
      const double v = surface.FirstVParameter()
                       + (surface.LastVParameter() - surface.FirstVParameter()) * j / 19.;
      const gp_Pnt p = surface.Value(u, v);
      // In the meridian plane the cone is the line r = radius(z).
      const double distance =
        std::abs(std::hypot(p.X(), p.Y()) - radius(p.Z())) / std::hypot(1., slope);
      ASSERT_LE(distance, 1.e-6) << "u = " << u << ", v = " << v;
    }
}
} // namespace

TEST(BRepSkinExt, ConeNetThroughRingsOfIncreasingSpanCount)
{
  checkConeNet({4, 5, 6}, {0., 0.82, 2.17});
}

TEST(BRepSkinExt, ConeNetThroughRingsOfDecreasingSpanCount)
{
  checkConeNet({8, 5, 3}, {-0.43, 1.92, 0.27});
}
