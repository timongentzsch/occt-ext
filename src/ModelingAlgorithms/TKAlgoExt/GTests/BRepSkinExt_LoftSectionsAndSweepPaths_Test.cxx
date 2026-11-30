// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRep_Tool.hxx>
#include <Geom_BezierCurve.hxx>
#include <gp_Circ.hxx>
#include <gp_Lin.hxx>
#include <Precision.hxx>
#include <gtest/gtest.h>

using namespace BRepExtTest;

namespace
{
uint32_t line(const gp_Pnt& start, const gp_Pnt& end)
{
  return BRepExt::store(session(),
                        BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(start, end).Edge()).Wire());
}
} // namespace

TEST(BRepSkinExt, LoftRefusesUnboundedSectionEdges)
{
  const auto   first = line(gp_Pnt(-2, 0, 0), gp_Pnt(3, 0, 0));
  const auto   last  = line(gp_Pnt(-4, 2, 9), gp_Pnt(5, 2, 9));
  const gp_Lin axis(gp_Pnt(1, 3, 4), gp_Dir(1, 2, 0));
  for (const auto& edge : {BRepBuilderAPI_MakeEdge(axis).Edge(),
                           BRepBuilderAPI_MakeEdge(axis, -2., Precision::Infinite()).Edge()})
  {
    const auto middle = BRepExt::store(session(), BRepBuilderAPI_MakeWire(edge).Wire());
    for (const bool ruled : {false, true})
    {
      try
      {
        BRepExt::skinThrough(session(), {first, middle, last}, 0, 0, false, ruled);
        ADD_FAILURE() << "Accepted an unbounded section, ruled=" << ruled;
      }
      catch (const BRepExt::Failure& failure)
      {
        EXPECT_EQ(failure.reason, BRepExt::no_solution);
      }
    }
  }
}

TEST(BRepSkinExt, SimplifyPreservesInteriorBetweenPlanarSamples)
{
  // Bernstein ordinates proportional to the polynomial with roots 0, .1, ..., 1.
  const double                    height[] = {0,
                                              1,
                                              -4861. / 1260,
                                              1913. / 216,
                                              -1996867. / 136080,
                                              148271. / 7938,
                                              -148271. / 7938,
                                              1996867. / 136080,
                                              -1913. / 216,
                                              4861. / 1260,
                                              -1,
                                              0};
  std::vector<BRepExt::LoftRange> sections;
  for (int row = 0; row < 3; ++row)
  {
    NCollection_Array1<gp_Pnt> poles(1, 12);
    for (int i = 0; i <= 11; ++i)
      poles(i + 1) = gp_Pnt(i, 5 * row, row == 1 ? height[i] : 0.);
    sections.push_back(
      {BRepExt::store(session(), BRepBuilderAPI_MakeEdge(new Geom_BezierCurve(poles)).Edge())});
  }
  const auto middle = TopoDS::Edge(BRepExt::get(session(), sections[1].profile));
  const auto point  = BRepAdaptor_Curve(middle).Value(.03);
  ASSERT_GT(point.Z(), .1);
  const auto witness = BRepBuilderAPI_MakeVertex(point).Vertex();
  for (bool simplify : {false, true})
  {
    BRepExt::LoftOptions options;
    options.simplify = simplify;
    const auto body  = BRepExt::skinSections(session(), sections, options, 1e-6);
    EXPECT_LE(BRepExtrema_DistShapeShape(witness, BRepExt::get(session(), body.resultId)).Value(),
              1e-6)
      << "simplify=" << simplify;
  }
}

TEST(BRepSkinExt, GuideTailsKeepTheProfileSide)
{
  for (bool reverseProfile : {false, true})
    for (bool reverseGuide : {false, true})
      for (bool swapGuides : {false, true})
      {
        const double                x0 = reverseProfile ? 13 : -2, x1 = reverseProfile ? -2 : 13;
        const std::vector<uint32_t> sections{line({x0, 0, 0}, {x1, 0, 0}),
                                             line({x0, 6, 0}, {x1, 6, 0})};
        const double                y0 = reverseGuide ? 11 : -2, y1 = reverseGuide ? -2 : 11;
        std::vector<uint32_t> guides{line({0, y0, 0}, {0, y1, 0}), line({10, y1, 0}, {10, y0, 0})};
        if (swapGuides)
          std::swap(guides[0], guides[1]);
        const auto result = BRepExt::skinTrimmed(session(), sections, guides, 1e-6, false, true);
        const auto face   = TopoDS::Face(BRepExt::get(session(), result.resultId));
        const BRepAdaptor_Surface surface(face);
        BRepLProp_SLProps         props(surface,
                                (surface.FirstUParameter() + surface.LastUParameter()) / 2,
                                (surface.FirstVParameter() + surface.LastVParameter()) / 2,
                                1,
                                1e-9);
        const auto                normal =
          face.Orientation() == TopAbs_REVERSED ? props.Normal().Reversed() : props.Normal();
        EXPECT_NEAR(normal.Z(), reverseProfile ? -1 : 1, 1e-9);
      }
}

TEST(BRepSkinExt, FramedSolidRequiresClosedMaterial)
{
  BRepExt::SweepOptions options;
  options.solid = true;
  options.twist = .8;
  EXPECT_THROW(BRepExt::sweep(session(),
                              line({0, 0, 0}, {3, 0, 0}),
                              line({0, 0, 0}, {0, 0, 12}),
                              options,
                              1e-6),
               BRepExt::Failure);
}

TEST(BRepSkinExt, PipeRefusesAnEntirelyDegeneratePath)
{
  const auto sphere = BRepPrimAPI_MakeSphere(4).Shape();
  for (TopExp_Explorer it(sphere, TopAbs_EDGE); it.More(); it.Next())
  {
    const auto edge = TopoDS::Edge(it.Current());
    if (BRep_Tool::Degenerated(edge))
    {
      const auto           path = BRepExt::store(session(), BRepBuilderAPI_MakeWire(edge).Wire());
      BRepExt::PipeOptions options;
      EXPECT_THROW(BRepExt::pipe(session(), {path}, options, 1e-6), BRepExt::Failure);
      options.start = .2;
      EXPECT_THROW(BRepExt::pipe(session(), {path}, options, 1e-6), BRepExt::Failure);
      return;
    }
  }
  FAIL() << "missing sphere pole";
}

TEST(BRepSkinExt, TwistedPipeRefusesIntersectingTurns)
{
  const auto path =
    BRepExt::spiral(session(), {0, 0, 0}, {0, 0, 1}, {1, 0, 0}, 10., 2., 2., 0., false, 1e-6);
  BRepExt::PipeOptions options;
  options.twist    = .1;
  options.diameter = 2;
  EXPECT_THROW(BRepExt::pipe(session(), {path.resultId}, options, 1e-5), BRepExt::Failure);
}

TEST(BRepSkinExt, CustomPipeKeepsItsStartStation)
{
  const gp_Circ arc(gp_Ax2({10, 0, 0}, gp::DY(), gp_Dir(-1, 0, 0)), 10);
  const auto    path = BRepExt::store(session(), BRepBuilderAPI_MakeEdge(arc, 0, M_PI).Edge());
  const gp_Circ circle(gp_Ax2({20, 0, 0}, gp::DZ()), 1);
  BRepExt::PipeOptions options;
  options.customProfile = BRepExt::store(session(), BRepBuilderAPI_MakeEdge(circle).Edge());
  options.twist         = .2;
  options.scale         = .5;
  try
  {
    const auto result = BRepExt::pipe(session(), {path}, options, 1e-6);
    // Half a turn carries +X to -X. The end disk has half the offset and half the radius.
    const gp_Pnt centre(20 - 10 * std::cos(.2), 10 * std::sin(.2), 0);
    const auto   point = BRepBuilderAPI_MakeVertex(centre).Vertex();
    EXPECT_LE(BRepExtrema_DistShapeShape(point, BRepExt::get(session(), result.resultId)).Value(),
              1e-6);
  }
  catch (const BRepExt::Failure& f)
  {
    EXPECT_EQ(f.reason, BRepExt::unsupported_geometry);
  }
}

TEST(BRepSkinExt, SimplifyKeepsTheSeamsOfRuledHalfCylinders)
{
  std::vector<BRepExt::LoftRange> sections;
  for (double z : {-2., 5.})
  {
    const gp_Circ circle(gp_Ax2({0, 0, z}, gp::DZ()), 3);
    sections.push_back({BRepExt::store(
      session(),
      BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(circle, 0., M_PI).Edge(),
                              BRepBuilderAPI_MakeEdge(circle, M_PI, 2 * M_PI).Edge())
        .Wire())});
  }
  BRepExt::LoftOptions options;
  options.ruled = true;
  for (bool simplify : {false, true})
  {
    options.simplify  = simplify;
    const auto  made  = BRepExt::skinSections(session(), sections, options, 1e-6);
    const auto& sheet = BRepExt::get(session(), made.resultId);
    EXPECT_EQ(facesWhere(sheet, [](const double*) { return true; }).size(), 2u);
    EXPECT_NEAR(area(sheet), 2 * M_PI * 3 * 7, 1e-5);
  }
}

TEST(BRepSkinExt, LoftAndPipeRejectDisconnectedWiresBeforeTrimming)
{
  BRep_Builder builder;
  TopoDS_Wire  wire;
  builder.MakeWire(wire);
  builder.Add(wire, BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(5, 0, 0)).Edge());
  builder.Add(wire, BRepBuilderAPI_MakeEdge(gp_Pnt(8, 0, 0), gp_Pnt(11, 0, 0)).Edge());
  const auto disconnected = BRepExt::store(session(), wire);
  const auto other        = line({0, 5, 0}, {5, 5, 0});
  EXPECT_THROW(BRepExt::skinSections(session(), {{disconnected}, {other}}, {}, 1e-6),
               BRepExt::Failure);
  BRepExt::PipeOptions options;
  options.end = .8;
  EXPECT_THROW(BRepExt::pipe(session(), {disconnected}, options, 1e-6), BRepExt::Failure);
}

TEST(BRepSkinExt, TwistedPipeAllowsSeparatedTurns)
{
  const double radius = 6, rise = 9;
  const auto   path =
    BRepExt::spiral(session(), {2, 1, 4}, {0, 0, 1}, {1, 0, 0}, radius, rise, 2., 0., true, 1e-6);
  BRepExt::PipeOptions options;
  options.twist     = -.3;
  options.diameter  = 2;
  const auto  body  = BRepExt::pipe(session(), {path.resultId}, options, 1e-5);
  const auto& solid = BRepExt::get(session(), body.resultId);
  ASSERT_EQ(solid.ShapeType(), TopAbs_SOLID);
  EXPECT_NEAR(volume(solid), M_PI * std::hypot(4 * M_PI * radius, rise), .001);
}

TEST(BRepSkinExt, TwistedPipeCarriesAnOffsetDiskOnAStraightPath)
{
  BRepExt::PipeOptions options;
  options.twist = .7;
  options.scale = .6;
  options.customProfile =
    BRepExt::store(session(),
                   BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2({3, 0, 1}, gp::DZ()), .4)).Edge());
  const auto  body  = BRepExt::pipe(session(), {line({0, 0, 1}, {0, 0, 9})}, options, 1e-6);
  const auto& solid = BRepExt::get(session(), body.resultId);
  for (const gp_Pnt p : {gp_Pnt(3, 0, 1), gp_Pnt(1.8 * std::cos(.7), 1.8 * std::sin(.7), 9)})
    EXPECT_LE(BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(p).Vertex(), solid).Value(),
              1e-6);
}

TEST(BRepSkinExt, SweepRejectsInvalidModesAndIncompatibleParallelOptions)
{
  const auto            profile = line({0, 0, 0}, {4, 0, 0}), path = line({0, 0, 0}, {0, 0, 9});
  BRepExt::SweepOptions options;
  options.twist  = .3;
  options.corner = static_cast<BRepExt::SweepCorner>(9);
  EXPECT_THROW(BRepExt::sweep(session(), profile, path, options, 1e-6), BRepExt::Failure);
  options.corner   = BRepExt::SweepCorner::Right;
  options.parallel = true;
  EXPECT_THROW(BRepExt::sweep(session(), profile, path, options, 1e-6), BRepExt::Failure);
  options.twist  = 0;
  options.guides = {line({4, 0, 0}, {4, 0, 9})};
  EXPECT_THROW(BRepExt::sweep(session(), profile, path, options, 1e-6), BRepExt::Failure);
  options.parallel = false;
  options.guides.clear();
  options.guideMethod = static_cast<BRepExt::GuideMethod>(9);
  EXPECT_THROW(BRepExt::sweep(session(), profile, path, options, 1e-6), BRepExt::Failure);
}

TEST(BRepSkinExt, CustomPipeAcceptsAnUnambiguousCurvedStart)
{
  const gp_Circ arc(gp_Ax2({10, 0, 0}, gp::DY(), gp_Dir(-1, 0, 0)), 10);
  const auto    path = BRepExt::store(session(), BRepBuilderAPI_MakeEdge(arc, 0, M_PI).Edge());
  BRepExt::PipeOptions options;
  options.customProfile =
    BRepExt::store(session(),
                   BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2({-2, 0, 0}, gp::DZ()), .5)).Edge());
  options.twist      = .2;
  options.scale      = .5;
  const auto  result = BRepExt::pipe(session(), {path}, options, 1e-6);
  const auto& body   = BRepExt::get(session(), result.resultId);
  ASSERT_EQ(body.ShapeType(), TopAbs_SOLID);
  for (const gp_Pnt p : {gp_Pnt(-2, 0, 0), gp_Pnt(20 + std::cos(.2), -std::sin(.2), 0)})
    EXPECT_LE(BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(p).Vertex(), body).Value(),
              1e-6);
}
