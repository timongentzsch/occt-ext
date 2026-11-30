// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Checks.hxx>
#include <BRepSurfaceExt_Bridge.hxx>

#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <gtest/gtest.h>

using namespace BRepExtTest;

namespace
{
TopoDS_Face wall(double x0, double x1, double angle, double low, double high)
{
  const auto point = [angle](double x, double t) {
    return gp_Pnt(x, t * std::cos(angle), t * std::sin(angle));
  };
  auto wire = BRepBuilderAPI_MakePolygon(point(x0, low),
                                         point(x1, low),
                                         point(x1, high),
                                         point(x0, high),
                                         true)
                .Wire();
  return BRepBuilderAPI_MakeFace(wire, true).Face();
}

uint32_t id(const TopoDS_Shape& shape)
{
  return BRepExt::store(session(), shape);
}

// The unit normal of the side of `shape` at `p`, a point inside one of its faces.
gp_Dir normalAt(const TopoDS_Shape& shape, const gp_Pnt& p)
{
  for (TopExp_Explorer it(shape, TopAbs_FACE); it.More(); it.Next())
  {
    const auto                 face = TopoDS::Face(it.Current());
    BRepExtrema_DistShapeShape hit(BRepBuilderAPI_MakeVertex(p).Vertex(), face);
    if (hit.Value() > 1e-7 || hit.SupportTypeShape2(1) != BRepExtrema_IsInFace)
      continue;
    double u, v;
    hit.ParOnFaceS2(1, u, v);
    BRepLProp_SLProps at(BRepAdaptor_Surface(face), u, v, 1, 1e-9);
    return face.Orientation() == TopAbs_REVERSED ? at.Normal().Reversed() : at.Normal();
  }
  ADD_FAILURE() << "no face holds the point";
  return gp::DX();
}

using Trim  = BRepExt::BridgeTrim;
using Shape = BRepExt::BridgeShape;
} // namespace

TEST(BRepSurfaceExt_BridgeWalls, ObliqueChamfersHaveTheSpecifiedChordAndTrimmedAreas)
{
  for (const double angle : {.8, 1.9})
  {
    const double span = 8, first = 12, second = 7, width = 3,
                 setback = width / (2 * std::sin(angle / 2));
    // The first wall faces +Z. Round the bend that is (0, sin, -cos) on the second, which its
    // face has only when reversed: as it is, it is turned over in the sheet.
    const gp_Dir bent(0, std::sin(angle), -std::cos(angle));
    auto         other = wall(1, 1 + span, angle, 0, second);
    if (angle > 1)
      other.Reverse();
    const BRepExt::BridgeWallPair pair{{id(wall(1, 1 + span, 0, 0, first))}, {id(other)}};
    for (auto trim : {Trim::Both, Trim::Short, Trim::Long, Trim::None, Trim::First, Trim::Second})
    {
      const auto& sheet = BRepExt::get(
        session(),
        BRepExt::bridgeWalls(session(), {pair}, Shape::Chamfer, {width, 1, trim}, 1e-6).resultId);
      const int removed = trim == Trim::Both ? 2 : trim == Trim::None ? 0 : 1;
      EXPECT_NEAR(area(sheet), span * (first + second + width - removed * setback), 1e-6);
      EXPECT_EQ(sheet.ShapeType(), trim == Trim::Both ? TopAbs_SHELL : TopAbs_COMPOUND);
      EXPECT_TRUE(BRepExt::invalidity(sheet).empty());
      EXPECT_NEAR(normalAt(sheet, {4, first - 1, 0}).Z(), 1., 1e-12);
      if (trim == Trim::Both || trim == Trim::Short)
        EXPECT_NEAR(
          normalAt(sheet, {4, (second - 1) * std::cos(angle), (second - 1) * std::sin(angle)})
            .Dot(bent),
          1.,
          1e-12);
      const auto midpoint =
        gp_Pnt(3.7, setback * (1 + std::cos(angle)) / 2, setback * std::sin(angle) / 2);
      EXPECT_LE(
        BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(midpoint).Vertex(), sheet).Value(),
        1e-7);
      // Respective points behind the two rails distinguish Short from Long.
      for (const bool onFirst : {false, true})
      {
        const double theta = onFirst ? 0 : angle;
        const bool   cut   = trim == Trim::Both
                         || (onFirst ? (trim == Trim::Long || trim == Trim::First)
                                     : (trim == Trim::Short || trim == Trim::Second));
        const auto probe = BRepBuilderAPI_MakeVertex(
                             {4, setback * .2 * std::cos(theta), setback * .2 * std::sin(theta)})
                             .Vertex();
        const double gap = BRepExtrema_DistShapeShape(probe, sheet).Value();
        if (cut)
          EXPECT_GT(gap, .05);
        else
          EXPECT_NEAR(gap, 0., 1e-7);
      }
    }
  }
}

TEST(BRepSurfaceExt_BridgeWalls, CrossingWallsFlipEachRailIndependently)
{
  constexpr double s = 2.5;
  auto             a = id(wall(0, 6, 0, -8, 8)), b = id(wall(0, 6, M_PI / 2, -7, 7));
  for (bool flipA : {false, true})
    for (bool flipB : {false, true})
    {
      const BRepExt::BridgeWallPair pair{{a, flipA}, {b, flipB}};
      const auto&                   made = BRepExt::get(session(),
                                      BRepExt::bridgeWalls(session(),
                                                                             {pair},
                                                           Shape::Chamfer,
                                                                             {s * std::sqrt(2.), 1, Trim::Both},
                                                           1e-6)
                                        .resultId);
      // Wall normals are +Z and -Y, so the original senses choose -Y and +Z.
      const gp_Pnt mid(3, (flipA ? 1 : -1) * s / 2, (flipB ? -1 : 1) * s / 2);
      EXPECT_LE(BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(mid).Vertex(), made).Value(),
                1e-7);
    }
}

TEST(BRepSurfaceExt_BridgeWalls, SmoothContactHasEachWallNormalAndZeroNormalCurvature)
{
  for (double angle : {1.1, 2.2})
  {
    const BRepExt::BridgeWallPair pair{{id(wall(-3, 11, 0, 0, 17))},
                                       {id(wall(-3, 11, angle, 0, 10))}};
    const auto&                   sheet = BRepExt::get(
      session(),
      BRepExt::bridgeWalls(session(), {pair}, Shape::Smooth, {3, 1, Trim::Both}, 1e-6).resultId);
    int blends = 0;
    for (TopExp_Explorer it(sheet, TopAbs_FACE); it.More(); it.Next())
    {
      const auto          face = TopoDS::Face(it.Current());
      BRepAdaptor_Surface surf(face);
      if (surf.GetType() == GeomAbs_Plane)
        continue;
      ++blends;
      for (const bool last : {false, true})
        for (const double f : {.25, .7})
        {
          gp_Pnt       p;
          gp_Vec       du, dv, duu, dvv, duv;
          const double u =
            surf.FirstUParameter() + f * (surf.LastUParameter() - surf.FirstUParameter());
          surf
            .D2(u, last ? surf.LastVParameter() : surf.FirstVParameter(), p, du, dv, duu, dvv, duv);
          const gp_Vec n = du.Crossed(dv).Normalized();
          const gp_Vec expected(0, last ? -std::sin(angle) : 0, last ? std::cos(angle) : 1);
          EXPECT_NEAR(std::abs(n.Dot(expected)), 1., 1e-7);
          EXPECT_NEAR(n.Dot(dvv) / dv.SquareMagnitude(), 0., 1e-7);
        }
    }
    EXPECT_EQ(blends, 1);
  }
}

TEST(BRepSurfaceExt_BridgeWalls, EachWallPairGivesItsOwnSheet)
{
  std::vector<BRepExt::BridgeWallPair> pairs;
  double                               totalArea = 0;
  for (double x : {0., 29.})
  {
    const double span = 8 + x / 10;
    pairs.push_back({{id(wall(x, x + span, 0, 0, 10))}, {id(wall(x, x + span, M_PI / 2, 0, 8))}});
    totalArea += span * (18 + 2 - 2 * std::sqrt(2.));
  }
  const auto  before = storedShapeCount();
  const auto& result = BRepExt::get(
    session(),
    BRepExt::bridgeWalls(session(), pairs, Shape::Chamfer, {2, 1, Trim::Both}, 1e-6).resultId);
  EXPECT_EQ(storedShapeCount(), before + 1);
  EXPECT_NEAR(area(result), totalArea, 1e-6);
  int sheets = 0;
  for (TopExp_Explorer it(result, TopAbs_SHELL); it.More(); it.Next())
    ++sheets;
  EXPECT_EQ(sheets, 2);
  // A wall in two pairs would be cut back twice.
  pairs.push_back({pairs[0].first, {id(wall(0, 8, 2., 0, 8))}});
  const auto beforeFailure = storedShapeCount();
  EXPECT_THROW(BRepExt::bridgeWalls(session(), pairs, Shape::Chamfer, {2, 1, Trim::Both}, 1e-6),
               BRepExt::Failure);
  EXPECT_EQ(storedShapeCount(), beforeFailure);
}

TEST(BRepSurfaceExt_BridgeWalls, RefusesUnavailableSenseConsumedWallAndAmbiguousLength)
{
  BRepExt::BridgeWallPair pair{{id(wall(0, 4, 0, 0, 5))}, {id(wall(0, 4, M_PI / 2, 0, 5))}};
  const auto              before = storedShapeCount();
  EXPECT_THROW(BRepExt::bridgeWalls(session(), {pair}, Shape::Chamfer, {2, 1, Trim::Short}, 1e-6),
               BRepExt::Failure);
  EXPECT_THROW(BRepExt::bridgeWalls(session(), {pair}, Shape::Smooth, {10}, 1e-6),
               BRepExt::Failure);
  pair.first.flip = true;
  EXPECT_THROW(BRepExt::bridgeWalls(session(), {pair}, Shape::Chamfer, {2}, 1e-6),
               BRepExt::Failure);
  EXPECT_EQ(storedShapeCount(), before);
}
