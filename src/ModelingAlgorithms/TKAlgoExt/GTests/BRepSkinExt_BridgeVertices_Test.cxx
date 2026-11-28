// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <Geom_BezierCurve.hxx>
#include <TopExp.hxx>
#include <gtest/gtest.h>

using namespace BRepExtTest;

namespace
{
//! The parabola y = c (x - m)^2 + y0 in the plane z = 0.
struct Parabola
{
  double c, m, y0;

  double y(double x) const { return c * (x - m) * (x - m) + y0; }

  //! Its edge over [x0, x1], stored from x1 to x0 when `reversed`.
  TopoDS_Edge edge(double x0, double x1, bool reversed) const
  {
    NCollection_Array1<gp_Pnt> poles(1, 3);
    poles(reversed ? 3 : 1) = gp_Pnt(x0, y(x0), 0);
    poles(2)                = gp_Pnt((x0 + x1) / 2, c * (x0 - m) * (x1 - m) + y0, 0);
    poles(reversed ? 1 : 3) = gp_Pnt(x1, y(x1), 0);
    return BRepBuilderAPI_MakeEdge(new Geom_BezierCurve(poles)).Edge();
  }
};

//! What a plane curve does at `u`, travelling as its parameter grows: direction, curvature and
//! its rate along the curve, and the first three derivatives of distance travelled.
struct Travel
{
  gp_Vec direction;
  double curvature, curvatureRate, speed, acceleration, jerk;
};

Travel travelAt(const TopoDS_Edge& edge, double u)
{
  gp_Pnt p;
  gp_Vec d1, d2, d3;
  BRepAdaptor_Curve(edge).D3(u, p, d1, d2, d3);
  const double s = d1.Magnitude(), cross = d1.X() * d2.Y() - d1.Y() * d2.X();
  const double curvature = cross / (s * s * s);
  return {d1 / s,
          curvature,
          ((d1.X() * d3.Y() - d1.Y() * d3.X()) * s * s - 3 * cross * d1.Dot(d2)) / std::pow(s, 6),
          s,
          d1.Dot(d2) / s,
          d1.Dot(d3) / s + s * s * s * curvature * curvature};
}
} // namespace

TEST(BRepSkinExt, VertexBridgeContinuesItsSupportsToTheRequestedOrder)
{
  for (const bool reversed : {false, true})
    for (const double size : {1., 6.})
    {
      const Parabola from{.3 / size, -size, 0}, to{-.2 / size, 5 * size, 2 * size};
      const double   x0 = .5 * size, x1 = 3 * size;
      const auto     left = from.edge(-size, x0, reversed), right = to.edge(x1, 6 * size, reversed);
      const auto     a      = reversed ? TopExp::FirstVertex(left) : TopExp::LastVertex(left);
      const auto     b      = reversed ? TopExp::LastVertex(right) : TopExp::FirstVertex(right);
      const uint32_t leftId = BRepExt::store(session(), left), aId = BRepExt::store(session(), a);
      const uint32_t rightId = BRepExt::store(session(), right), bId = BRepExt::store(session(), b);
      const double   chord = gp_Pnt(x0, from.y(x0), 0).Distance(gp_Pnt(x1, to.y(x1), 0));
      for (const auto orders : {std::pair{3, 3}, std::pair{2, 1}, std::pair{1, 3}})
      {
        const BRepExt::LoftVertex first{aId, leftId, orders.first, 1.3, .4, -.7};
        const BRepExt::LoftVertex last{bId, rightId, orders.second, .8, -.5, .6};
        const auto                made = BRepExt::skinBridgeVertices(session(), first, last, 1e-6);
        const auto                bridge = TopoDS::Edge(BRepExt::get(session(), made.resultId));
        EXPECT_TRUE(TopExp::FirstVertex(bridge).IsSame(a));
        EXPECT_TRUE(TopExp::LastVertex(bridge).IsSame(b));
        // The bridge runs towards +x: out of `from` at x0 and into `to` at x1.
        const auto check =
          [&](const Parabola& on, double x, double u, const BRepExt::LoftVertex& end, double way) {
            const double slope = 2 * on.c * (x - on.m), root = std::sqrt(1 + slope * slope);
            const Travel at = travelAt(bridge, u);
            EXPECT_NEAR(at.direction.X(), 1 / root, 1e-9);
            EXPECT_NEAR(at.direction.Y(), slope / root, 1e-9);
            EXPECT_NEAR(at.speed, chord * end.speed, 1e-9 * chord);
            if (end.order >= 2)
            {
              EXPECT_NEAR(at.curvature * size, 2 * on.c * size / std::pow(root, 3), 1e-9);
              EXPECT_NEAR(at.acceleration, way * chord * end.acceleration, 1e-9 * chord);
            }
            if (end.order == 3)
            {
              EXPECT_NEAR(at.curvatureRate * size * size,
                          -12 * on.c * on.c * slope * size * size / std::pow(root, 6),
                          1e-8);
              EXPECT_NEAR(at.jerk, chord * end.jerk, 1e-8 * chord);
            }
          };
        check(from, x0, 0, first, 1);
        check(to, x1, 1, last, -1);
      }
      const auto straight = BRepExt::skinBridgeVertices(session(), {aId}, {bId}, 1e-6);
      EXPECT_NEAR(length(BRepExt::get(session(), straight.resultId)), chord, 1e-9 * chord);
      for (const auto& bad : {std::pair<BRepExt::LoftVertex, BRepExt::LoftVertex>{{aId}, {aId}},
                              {{aId, 0, 1}, {bId}},
                              {{aId, rightId, 1}, {bId}},
                              {{aId, leftId, 4}, {bId}},
                              {{aId, leftId, 1, 0.}, {bId}}})
      {
        try
        {
          BRepExt::skinBridgeVertices(session(), bad.first, bad.second, 1e-6);
          FAIL() << "invalid bridge accepted";
        }
        catch (const BRepExt::Failure& f)
        {
          EXPECT_EQ(f.reason, BRepExt::invalid_input);
        }
      }
    }
}

namespace
{
//! What two curves share at a point of third-order contact, whatever their parameters: the
//! direction, the curvature vector, the rate of curvature along the curve and the torsion.
struct Contact
{
  gp_Vec direction, curvature;
  double curvatureRate, torsion;
};

Contact contactAt(const TopoDS_Edge& edge, double u)
{
  gp_Pnt p;
  gp_Vec d1, d2, d3;
  BRepAdaptor_Curve(edge).D3(u, p, d1, d2, d3);
  const double s    = d1.Magnitude();
  const gp_Vec turn = d1.Crossed(d2);
  return {d1 / s,
          turn.Crossed(d1) / std::pow(s, 4),
          turn.Dot(d1.Crossed(d3)) / (turn.Magnitude() * std::pow(s, 4))
            - 3 * turn.Magnitude() * d1.Dot(d2) / std::pow(s, 6),
          turn.Dot(d3) / turn.SquareMagnitude()};
}

//! The twisted cubic (a t, b t^2, c t^3) over [0, 1], moved by `from`.
TopoDS_Edge twistedCubic(const gp_Pnt& from, double a, double b, double c)
{
  NCollection_Array1<gp_Pnt> poles(1, 4);
  poles(1) = from;
  poles(2) = from.Translated(gp_Vec(a / 3, 0, 0));
  poles(3) = from.Translated(gp_Vec(2 * a / 3, b / 3, 0));
  poles(4) = from.Translated(gp_Vec(a, b, c));
  return BRepBuilderAPI_MakeEdge(new Geom_BezierCurve(poles)).Edge();
}
} // namespace

TEST(BRepSkinExt, VertexBridgeSharesTorsionAndCurvatureRateWithSpaceCurves)
{
  for (const double size : {1., 4.})
  {
    const auto left = twistedCubic(gp_Pnt(0, 0, 0), 2 * size, 1.5 * size, size);
    const auto right =
      twistedCubic(gp_Pnt(6 * size, 3 * size, 2 * size), 3 * size, -size, 2 * size);
    const BRepExt::LoftVertex first{BRepExt::store(session(), TopExp::LastVertex(left)),
                                    BRepExt::store(session(), left),
                                    3,
                                    1.1,
                                    .3,
                                    -.2};
    const BRepExt::LoftVertex last{BRepExt::store(session(), TopExp::FirstVertex(right)),
                                   BRepExt::store(session(), right),
                                   3,
                                   .9,
                                   -.4,
                                   .5};
    const auto                made   = BRepExt::skinBridgeVertices(session(), first, last, 1e-6);
    const auto                bridge = TopoDS::Edge(BRepExt::get(session(), made.resultId));
    for (const auto& joint : {std::pair{contactAt(left, 1), contactAt(bridge, 0)},
                              std::pair{contactAt(right, 0), contactAt(bridge, 1)}})
    {
      const Contact &support = joint.first, &bridged = joint.second;
      EXPECT_LT((support.direction - bridged.direction).Magnitude(), 1e-9);
      EXPECT_LT((support.curvature - bridged.curvature).Magnitude() * size, 1e-9);
      EXPECT_NEAR(support.curvatureRate * size * size, bridged.curvatureRate * size * size, 1e-8);
      EXPECT_NEAR(support.torsion * size, bridged.torsion * size, 1e-8);
    }
  }
}
