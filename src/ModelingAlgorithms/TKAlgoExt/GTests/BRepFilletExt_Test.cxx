// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"

#include <BRepAlgoExt_FaceBlend.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepBuilderAPI_NurbsConvert.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepFilletExt_Blend.hxx>
#include <BRep_Tool.hxx>
#include <TopExp_Explorer.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <Geom_BezierCurve.hxx>
#include <TopExp.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_List.hxx>
#include <TopTools_ShapeMapHasher.hxx>

#include <gtest/gtest.h>

using namespace BRepExtTest;

namespace
{

// The edge of the box a x b x c that runs along z at (a, b).
TopoDS_Edge uprightAtFarCorner(const TopoDS_Shape& box, double a, double b)
{
  const auto at = [&](const double* l) {
    return near(l[0], a) && near(l[3], a) && near(l[1], b) && near(l[4], b);
  };
  const auto edges = edgesWhere(box, at);
  return edges.empty() ? TopoDS_Edge() : edges.front();
}

} // namespace

TEST(BRepFilletExt, RoundedBoxHasTwelveStripsAndEightThreeWayCorners)
{
  const auto               box = BRepPrimAPI_MakeBox(14, 11, 9).Shape();
  BRepFilletAPI_MakeFillet round(box);
  for (const auto& edge : edgesWhere(box, [](const double*) { return true; }))
    round.Add(1.5, edge);
  round.Build();
  ASSERT_TRUE(round.IsDone());
  for (bool spline : {false, true})
  {
    SCOPED_TRACE(spline);
    const auto body   = spline ? BRepBuilderAPI_NurbsConvert(round.Shape()).Shape() : round.Shape();
    const auto rows   = BRepExt::blendTopology(session(), BRepExt::store(session(), body), 1e-6);
    int        strips = 0, corners = 0;
    for (size_t i = 0; i < rows.size();)
    {
      ASSERT_GE(rows.size() - i, 3u);
      const bool corner = rows[i + 1] == 2;
      EXPECT_EQ(rows[i + 1], corner ? 2 : 1);
      const size_t neighbours = corner ? 3 : 2;
      ASSERT_EQ(rows[i + 2], neighbours);
      ASSERT_GE(rows.size() - i - 3, neighbours);
      i += 3 + neighbours;
      if (corner)
        ++corners;
      else
        ++strips;
    }
    EXPECT_EQ(strips, 12);
    EXPECT_EQ(corners, 8);
  }
}

TEST(BRepFilletExt, FaceBevelSharesEndSectionsAroundTheCap)
{
  const double radius = 4, width = 7, length = 9, height = 6, d = .75;
  for (bool circular : {false, true})
  {
    const auto body = circular ? BRepPrimAPI_MakeCylinder(radius, height).Shape()
                               : BRepPrimAPI_MakeBox(width, length, height).Shape();
    const auto rim  = subShapesWhere(body, TopAbs_EDGE, [&](const double* b) {
      return near(b[2], height) && near(b[5], height);
    });
    ASSERT_EQ(rim.size(), circular ? 1u : 4u);
    const auto made = BRepExt::faceBlend("faceBlend", body, rim, d, true).shape;
    // Integrate the disk or rectangle shrinking by the bevel setback through the top layer.
    const double removed =
      circular ? M_PI * d * d * (radius - d / 3) : d * d * (width + length - 4 * d / 3);
    EXPECT_TRUE(BRepExt::invalidity(made).empty());
    EXPECT_NEAR(volume(body) - volume(made), removed, 1e-5 * removed);
  }
}

TEST(BRepFilletExt, LimitedBlendCarriesContactsAndSharpStops)
{
  for (bool circular : {false, true})
    for (bool variable : {false, true})
    {
      const TopoDS_Shape body       = circular ? BRepPrimAPI_MakeCylinder(10, 20).Shape()
                                               : BRepPrimAPI_MakeBox(20, 20, 20).Shape();
      const auto         candidates = circular
                                        ? edgesWhere(body, [](const double* b) { return b[2] > 19.999; })
                                        : std::vector<TopoDS_Edge>{uprightAtFarCorner(body, 20, 20)};
      ASSERT_FALSE(candidates.empty());
      const auto                           source = BRepExt::store(session(), body);
      const auto                           picked = BRepExt::store(session(), candidates.front());
      std::vector<BRepExt::blending::Join> joins;
      const auto                           output =
        BRepExt::blendRange(session(),
                            source,
                            picked,
                            1,
                            0,
                            BRepExt::blending::Law::Conic,
                            .5,
                            0,
                            0,
                            .2,
                            .7,
                            {},
                            BRepExt::failureHashBound,
                            variable ? (circular ? std::vector<double>{0, 1, .5, 2, 1, 1}
                                                 : std::vector<double>{0, 1, 1, 2})
                                     : std::vector<double>{},
                            &joins);
      const auto& made = BRepExt::get(session(), output.resultId);
      EXPECT_TRUE(BRepExt::invalidity(made).empty());
      NCollection_IndexedDataMap<TopoDS_Shape,
                                 NCollection_List<TopoDS_Shape>,
                                 TopTools_ShapeMapHasher>
        adjacent;
      TopExp::MapShapesAndAncestors(made, TopAbs_EDGE, TopAbs_FACE, adjacent);
      int contacts = 0, stops = 0;
      for (const auto& join : joins)
      {
        EXPECT_TRUE(adjacent.Contains(join.edge));
        if (join.role == BRepExt::blending::JoinRole::Contact)
          ++contacts;
        if (join.role == BRepExt::blending::JoinRole::Stop)
        {
          ++stops;
          EXPECT_EQ(join.order, 0);
        }
      }
      EXPECT_GE(contacts, 2);
      EXPECT_GE(stops, 2);
      for (int i = 1; i <= adjacent.Extent(); ++i)
      {
        bool constructed = false;
        for (const auto& face : adjacent.FindFromIndex(i))
        {
          bool old = false;
          for (TopExp_Explorer f(body, TopAbs_FACE); f.More(); f.Next())
            old |= BRep_Tool::Surface(TopoDS::Face(face))
                   == BRep_Tool::Surface(TopoDS::Face(f.Current()));
          constructed |= !old;
        }
        if (!constructed)
          continue;
        bool recorded = false;
        for (const auto& join : joins)
          recorded |= join.edge.IsSame(adjacent.FindKey(i));
        EXPECT_TRUE(recorded) << "unclassified constructed edge " << i;
      }
    }
}

// An equal-distance chamfer of distance d removes the triangular prism of area d^2 / 2: a wrong
// setback on either face, or a bevel that is not planar, changes the volume by far more than the
// tolerance.
TEST(BRepFilletExt, EqualChamferRemovesATriangularPrism)
{
  const double       a = 6, b = 4, c = 3;
  const TopoDS_Shape box  = BRepPrimAPI_MakeBox(a, b, c).Shape();
  const TopoDS_Edge  edge = uprightAtFarCorner(box, a, b);
  ASSERT_FALSE(edge.IsNull());
  for (const double d : {0.3, 1.0})
  {
    const uint32_t body = BRepExt::store(session(), box), picked = BRepExt::store(session(), edge);
    const auto     result =
      BRepExt::chamfer(session(), body, {picked}, d, d, 0, {}, BRepExt::failureHashBound, 0, false);
    const TopoDS_Shape& made = BRepExt::get(session(), result.resultId);
    EXPECT_TRUE(BRepExt::invalidity(made).empty());
    EXPECT_NEAR(volume(made), a * b * c - 0.5 * d * d * c, 1e-9 * a * b * c) << "d=" << d;
  }
}

// An asymmetric chamfer takes d1 along the reference face and d2 along the other: the prism
// removed has area d1 d2 / 2, whichever of the two faces is the reference.
TEST(BRepFilletExt, AsymmetricChamferRemovesTheRightTriangle)
{
  const double       a = 6, b = 4, c = 3, d1 = 1.5, d2 = 0.5;
  const TopoDS_Shape box  = BRepPrimAPI_MakeBox(a, b, c).Shape();
  const TopoDS_Edge  edge = uprightAtFarCorner(box, a, b);
  ASSERT_FALSE(edge.IsNull());
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    faces;
  TopExp::MapShapesAndAncestors(box, TopAbs_EDGE, TopAbs_FACE, faces);
  const auto& adjacent = faces.FindFromKey(edge);
  ASSERT_EQ(adjacent.Extent(), 2);
  for (const TopoDS_Shape& reference : adjacent)
  {
    const uint32_t body = BRepExt::store(session(), box), picked = BRepExt::store(session(), edge),
                   ref         = BRepExt::store(session(), reference);
    const auto          result = BRepExt::chamfer(session(),
                                         body,
                                                  {picked},
                                         d1,
                                         d2,
                                         ref,
                                                  {},
                                         BRepExt::failureHashBound,
                                         0,
                                         false);
    const TopoDS_Shape& made   = BRepExt::get(session(), result.resultId);
    EXPECT_TRUE(BRepExt::invalidity(made).empty());
    EXPECT_NEAR(volume(made), a * b * c - 0.5 * d1 * d2 * c, 1e-9 * a * b * c);
  }
}

TEST(BRepFilletExt, DistanceAngleChamferStartsOnTheReferenceAndEndsOnTheSphere)
{
  const gp_Ax2 axes(gp_Pnt(7, -9, 11), gp_Dir(1, 2, -3));
  for (const double angle : {.31, .72, 1.08})
  {
    const double r = 6.25, setback = 1.4, start = r - setback;
    const auto   body = BRepPrimAPI_MakeSphere(axes, r, 0., M_PI / 2).Shape();
    TopoDS_Face  cap;
    for (TopExp_Explorer it(body, TopAbs_FACE); it.More(); it.Next())
      if (BRepAdaptor_Surface(TopoDS::Face(it.Current())).GetType() == GeomAbs_Plane)
        cap = TopoDS::Face(it.Current());
    ASSERT_FALSE(cap.IsNull());
    const auto   edge   = TopExp_Explorer(cap, TopAbs_EDGE).Current();
    const auto   result = BRepExt::chamfer(session(),
                                         BRepExt::store(session(), body),
                                           {BRepExt::store(session(), edge)},
                                         setback,
                                         setback,
                                         BRepExt::store(session(), cap),
                                           {},
                                         BRepExt::failureHashBound,
                                         angle,
                                         true);
    const auto&  made   = BRepExt::get(session(), result.resultId);
    const double c = std::cos(angle), s = std::sin(angle);
    // Intersect the chamfer's line in a meridian with the sphere. Add the
    // frustum below the contact to the spherical cap above it.
    const double length = -start * c + std::sqrt(r * r - start * start * s * s);
    const double z = length * s, end = start + length * c;
    const double expected =
      M_PI / 3 * (z * (start * start + start * end + end * end) + (r - z) * (r - z) * (2 * r + z));
    EXPECT_TRUE(BRepExt::invalidity(made).empty());
    EXPECT_NEAR(volume(made), expected, 1e-7 * r * r * r) << angle;
  }
}

TEST(BRepFilletExt, ChamferOfRoundedCapStopsOrFollowsItsRim)
{
  const double             width = 12, depth = 9, height = 6, corner = .8, d = 1.2;
  const auto               box = BRepPrimAPI_MakeBox(width, depth, height).Shape();
  BRepFilletAPI_MakeFillet round(box);
  for (const auto& edge :
       edgesWhere(box, [&](const double* b) { return near(b[5] - b[2], height); }))
    round.Add(corner, edge);
  round.Build();
  ASSERT_TRUE(round.IsDone());
  const auto body     = round.Shape();
  const auto straight = edgesWhere(body, [&](const double* b) {
    return near(b[2], height) && near(b[5], height) && near(b[1], 0) && near(b[4], 0);
  });
  ASSERT_EQ(straight.size(), 1u);
  const auto source = BRepExt::store(session(), body);
  const auto edge   = BRepExt::store(session(), straight.front());
  for (bool propagate : {false, true})
  {
    const auto  result = BRepExt::chamfer(session(),
                                         source,
                                          {edge},
                                         d,
                                         d,
                                         0,
                                          {},
                                         BRepExt::failureHashBound,
                                         0,
                                         propagate);
    const auto& made   = BRepExt::get(session(), result.resultId);
    // At inset t the rounded rectangle has corner radius max(corner - t, 0).
    const double whole =
      (width + depth) * d * d - 4 * d * d * d / 3 - (4 - M_PI) * corner * corner * (d - corner / 3);
    const double segment = .5 * d * d * (width - 2 * corner);
    EXPECT_TRUE(BRepExt::invalidity(made).empty());
    EXPECT_NEAR(volume(body) - volume(made), propagate ? whole : segment, 1e-6);
  }
}

TEST(BRepFilletExt, IsolatedChamferStopsNormalToAnEdgeWithSlopingEnds)
{
  const double width = 5, depth = 7, height = 4, d = 1.2;
  for (const double slope : {-.6, .35})
  {
    BRepBuilderAPI_MakePolygon outline(gp_Pnt(0, 0, 0),
                                       gp_Pnt(width, 0, slope * width),
                                       gp_Pnt(width, depth, slope * width),
                                       gp_Pnt(0, depth, 0),
                                       true);
    const auto                 body =
      BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(outline.Wire()).Face(), gp_Vec(0, 0, height))
        .Shape();
    const auto edge = uprightAtFarCorner(body, 0, 0);
    ASSERT_FALSE(edge.IsNull());
    const auto  result = BRepExt::chamfer(session(),
                                         BRepExt::store(session(), body),
                                          {BRepExt::store(session(), edge)},
                                         d,
                                         d,
                                         0,
                                          {},
                                         BRepExt::failureHashBound,
                                         0,
                                         false);
    const auto& made   = BRepExt::get(session(), result.resultId);
    // Normal ends bound the wedge to [0, height]. Its overlap with the body at x has
    // height - |slope| x, and the triangle's centroid is at x = d / 3.
    const double removed = .5 * d * d * (height - std::abs(slope) * d / 3);
    EXPECT_TRUE(BRepExt::invalidity(made).empty());
    EXPECT_NEAR(volume(body) - volume(made), removed, 1e-8);
  }
}

TEST(BRepFilletExt, IsolatedDistanceAngleChamferOfAnObliquePrism)
{
  const double side = 8., height = 4., setback = .7, angle = .53;
  for (double theta : {.78, M_PI / 2, 2.12})
  {
    const gp_Pnt corner(0, 0, 0), along(side, 0, 0),
      other(side * std::cos(theta), side * std::sin(theta), 0);
    const auto section =
      BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakePolygon(corner, along, other, true).Wire()).Face();
    const auto body  = BRepPrimAPI_MakePrism(section, gp_Vec(0, 0, height)).Shape();
    const auto edges = edgesWhere(body, [](const double* b) {
      return near(b[0], 0) && near(b[3], 0) && near(b[1], 0) && near(b[4], 0);
    });
    const auto faces =
      facesWhere(body, [](const double* b) { return near(b[1], 0) && near(b[4], 0); });
    ASSERT_EQ(edges.size(), 1u);
    ASSERT_EQ(faces.size(), 1u);
    const auto   result  = BRepExt::chamfer(session(),
                                         BRepExt::store(session(), body),
                                            {BRepExt::store(session(), edges.front())},
                                         setback,
                                         setback,
                                         BRepExt::store(session(), faces.front()),
                                            {},
                                         BRepExt::failureHashBound,
                                         angle,
                                         false);
    const auto&  made    = BRepExt::get(session(), result.resultId);
    const double toOther = setback * std::sin(angle) / std::sin(theta + angle);
    EXPECT_TRUE(BRepExt::invalidity(made).empty());
    EXPECT_NEAR(volume(made),
                height / 2 * std::sin(theta) * (side * side - setback * toOther),
                1e-8);
  }
}

TEST(BRepFilletExt, IsolatedChamferFillsTheReentrantCornerOfAPrism)
{
  BRepBuilderAPI_MakePolygon outline;
  for (const gp_Pnt& p : {gp_Pnt(0, 0, 0),
                          gp_Pnt(8, 0, 0),
                          gp_Pnt(8, 3, 0),
                          gp_Pnt(3, 3, 0),
                          gp_Pnt(3, 7, 0),
                          gp_Pnt(0, 7, 0)})
    outline.Add(p);
  outline.Close();
  const auto body =
    BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(outline.Wire()).Face(), gp_Vec(0, 0, 5)).Shape();
  const auto edges = edgesWhere(body, [](const double* b) {
    return near(b[0], 3) && near(b[3], 3) && near(b[1], 3) && near(b[4], 3);
  });
  const auto faces =
    facesWhere(body, [](const double* b) { return near(b[1], 3) && near(b[4], 3); });
  ASSERT_EQ(edges.size(), 1u);
  ASSERT_EQ(faces.size(), 1u);
  const auto source = BRepExt::store(session(), body);
  for (const double angle : {0., .49})
  {
    const auto   result = BRepExt::chamfer(session(),
                                         source,
                                           {BRepExt::store(session(), edges.front())},
                                         1.,
                                         1.3,
                                         BRepExt::store(session(), faces.front()),
                                           {},
                                         BRepExt::failureHashBound,
                                         angle,
                                         false);
    const auto&  made   = BRepExt::get(session(), result.resultId);
    const double second = angle > 0. ? std::tan(angle) : 1.3;
    EXPECT_TRUE(BRepExt::invalidity(made).empty());
    EXPECT_NEAR(volume(made), 180. + 2.5 * second, 1e-8);
    EXPECT_EQ(BRepClass3d_SolidClassifier(made, gp_Pnt(3.2, 3. + .2 * second, 2.5), 1e-7).State(),
              TopAbs_IN);
    EXPECT_EQ(BRepClass3d_SolidClassifier(made, gp_Pnt(3.8, 3. + .8 * second, 2.5), 1e-7).State(),
              TopAbs_OUT);
    EXPECT_NEAR(volume(body), 180., 1e-8);
  }
  EXPECT_THROW(BRepExt::chamfer(session(),
                                source,
                                {BRepExt::store(session(), edges.front())},
                                1.,
                                6.,
                                BRepExt::store(session(), faces.front()),
                                {},
                                BRepExt::failureHashBound,
                                0.,
                                false),
               BRepExt::Failure);
}

// A variable fillet whose law is constant is the circular fillet: the quarter-disc complement of
// area r^2 (1 - pi/4). It exercises the variable-radius path (law points, sections along the
// spine) on a case whose answer does not depend on it.
TEST(BRepFilletExt, ConstantLawVariableFilletIsTheCircularFillet)
{
  const double       a = 6, b = 4, c = 3, r = 0.5;
  const TopoDS_Shape box  = BRepPrimAPI_MakeBox(a, b, c).Shape();
  const TopoDS_Edge  edge = uprightAtFarCorner(box, a, b);
  ASSERT_FALSE(edge.IsNull());
  const uint32_t body = BRepExt::store(session(), box), picked = BRepExt::store(session(), edge);
  const auto     result    = BRepExt::filletVariable(session(),
                                              body,
                                                     {picked},
                                                     {3},
                                                     {0, r, 0.5, r, 1, r},
                                                     {},
                                              BRepExt::failureHashBound);
  const TopoDS_Shape& made = BRepExt::get(session(), result.resultId);
  EXPECT_TRUE(BRepExt::invalidity(made).empty());
  EXPECT_NEAR(volume(made), a * b * c - r * r * (1 - M_PI / 4) * c, 1e-6 * r * r * c);
}

// A law that grows along the edge removes more material than its smaller end alone and less than
// its larger end alone, since every cross-section of the blend lies between the two circular
// ones: the volume lies between the two constant-radius closed forms. A law ignored, or a radius
// taken from the wrong parameter range, leaves it outside.
TEST(BRepFilletExt, GrowingLawRemovesBetweenTheTwoConstantRadiusVolumes)
{
  const double       a = 6, b = 4, c = 3, r0 = 0.3, r1 = 0.9;
  const TopoDS_Shape box  = BRepPrimAPI_MakeBox(a, b, c).Shape();
  const TopoDS_Edge  edge = uprightAtFarCorner(box, a, b);
  ASSERT_FALSE(edge.IsNull());
  const uint32_t body = BRepExt::store(session(), box), picked = BRepExt::store(session(), edge);
  const auto     result    = BRepExt::filletVariable(session(),
                                              body,
                                                     {picked},
                                                     {2},
                                                     {0, r0, 1, r1},
                                                     {},
                                              BRepExt::failureHashBound);
  const TopoDS_Shape& made = BRepExt::get(session(), result.resultId);
  EXPECT_TRUE(BRepExt::invalidity(made).empty());
  const double removed = a * b * c - volume(made), k = (1 - M_PI / 4) * c;
  EXPECT_GT(removed, k * r0 * r0);
  EXPECT_LT(removed, k * r1 * r1);
}

// A chamfer, like every operation, refuses what it cannot do with a typed failure instead of
// returning a wrong body: an asymmetric chamfer without a reference face has no side to take d1 on.
TEST(BRepFilletExt, AsymmetricChamferWithoutReferenceIsRefused)
{
  const TopoDS_Shape box  = BRepPrimAPI_MakeBox(6, 4, 3).Shape();
  const TopoDS_Edge  edge = uprightAtFarCorner(box, 6, 4);
  ASSERT_FALSE(edge.IsNull());
  const uint32_t body = BRepExt::store(session(), box), picked = BRepExt::store(session(), edge);
  EXPECT_THROW(BRepExt::chamfer(session(),
                                body,
                                {picked},
                                1.5,
                                0.5,
                                0,
                                {},
                                BRepExt::failureHashBound,
                                0,
                                false),
               std::exception);
}

// A chamfer, and one whose setback grows linearly along the edge, kept between the planes square
// to the edge at 0.2 and 0.7 of it: the prism removed there only, of section d^2 / 2, or of
// d(z)^2 / 2 integrated over the range for d = d0 + (d1 - d0) z / c. Ranges for every section a
// blend takes go through the blend of the edge alone (blendRange).
TEST(BRepFilletExt, ChamferInARangeRemovesThePrismThereOnly)
{
  const double       a = 6, b = 4, c = 10, d0 = 0.5, d1 = 1.5, z0 = 0.2 * c, z1 = 0.7 * c;
  const TopoDS_Shape box  = BRepPrimAPI_MakeBox(a, b, c).Shape();
  const TopoDS_Edge  edge = uprightAtFarCorner(box, a, b);
  ASSERT_FALSE(edge.IsNull());
  // The integral of (d0 + k z)^2 / 2 over [z0, z1], k the law's slope.
  const double k        = (d1 - d0) / c;
  const auto   integral = [&](double z) { return std::pow(d0 + k * z, 3) / (6 * k); };
  for (const bool grows : {false, true})
  {
    const uint32_t body = BRepExt::store(session(), box), picked = BRepExt::store(session(), edge);
    const auto     result =
      BRepExt::blendRange(session(),
                          body,
                          picked,
                          d0,
                          0,
                          BRepExt::blending::Law::Chamfer,
                          0.5,
                          0,
                          0,
                          0.2,
                          0.7,
                          {},
                          BRepExt::failureHashBound,
                          grows ? std::vector<double>{0, d0, 1, d1} : std::vector<double>{});
    const TopoDS_Shape& made = BRepExt::get(session(), result.resultId);
    EXPECT_TRUE(BRepExt::invalidity(made).empty());
    const double removed = grows ? integral(z1) - integral(z0) : 0.5 * d0 * d0 * (z1 - z0);
    EXPECT_NEAR(volume(made), a * b * c - removed, 1e-9 * a * b * c) << (grows ? "grows" : "");
  }
}

TEST(BRepFilletExt, EndLimitedChamferPreservesTheSignedChange)
{
  const double height = 9, setback = .65;
  for (bool reentrant : {false, true})
  {
    TopoDS_Shape body = BRepPrimAPI_MakeBox(12, 10, height).Shape();
    if (reentrant)
      body =
        BRepAlgoAPI_Cut(body, BRepPrimAPI_MakeBox(gp_Pnt(5, 5, -1), gp_Pnt(14, 12, 11))).Shape();
    const auto edge = uprightAtFarCorner(body, reentrant ? 5 : 12, reentrant ? 5 : 10);
    ASSERT_FALSE(edge.IsNull());
    const auto source = BRepExt::store(session(), body), picked = BRepExt::store(session(), edge);
    for (const auto& [start, end] : {std::pair{0., .37}, std::pair{.23, 1.}})
    {
      const auto   output = BRepExt::blendRange(session(),
                                              source,
                                              picked,
                                              setback,
                                              0,
                                              BRepExt::blending::Law::Chamfer,
                                              .5,
                                              0,
                                              0,
                                              start,
                                              end,
                                                {},
                                              BRepExt::failureHashBound);
      const auto&  made   = BRepExt::get(session(), output.resultId);
      const double wedge  = .5 * setback * setback * height * (end - start);
      EXPECT_TRUE(BRepExt::invalidity(made).empty());
      EXPECT_NEAR(volume(made) - volume(body), reentrant ? wedge : -wedge, 1e-8);
    }
  }
}

// A blend kept between the planes square to the edge at 0.17 and 0.63 of it, on a box edge and on
// a cylinder's rim, convex and in a cavity, conic and chamfer (G2 takes the section policy of
// BRepBlendExt_Policy), at two scales. The
// sections are the same all along, so the change within the range is that share of the change the
// blend of the whole edge makes (of length along the box edge, of angle round the rim; volumes of
// NURBS copies, as OpenCascade's volume of extrusion faces is off by 1e-3 here), and no vertex of
// the result is looser than the body's.
TEST(BRepFilletExt, LimitedBlendTakesTheRangeShareOfTheChange)
{
  const auto exactVolume = [](const TopoDS_Shape& shape) {
    GProp_GProps properties;
    BRepGProp::VolumeProperties(BRepBuilderAPI_NurbsConvert(shape).Shape(), properties, 1e-12);
    return properties.Mass();
  };
  for (bool rim : {false, true})
    for (bool cavity : {false, true})
      for (const auto law : {BRepExt::blending::Law::Conic, BRepExt::blending::Law::Chamfer})
        for (double scale : {1., 100.})
        {
          SCOPED_TRACE(testing::Message() << "rim " << rim << " cavity " << cavity << " law "
                                          << static_cast<int>(law) << " scale " << scale);
          TopoDS_Shape body   = rim ? BRepPrimAPI_MakeCylinder(10, 20).Shape()
                                    : BRepPrimAPI_MakeBox(20, 20, 20).Shape();
          const auto   onEdge = [&](const double* b) {
            return rim ? b[2] > 19.999 && b[5] < 20.001
                         : near(b[0], 0) && near(b[3], 0) && near(b[1], 0) && near(b[4], 0)
                           && b[5] - b[2] > 19;
          };
          if (cavity)
            body = BRepAlgoAPI_Cut(
                     BRepPrimAPI_MakeBox(gp_Pnt(-30, -30, -10), gp_Pnt(30, 30, 30)).Shape(),
                     body)
                     .Shape();
          const auto edges = edgesWhere(body, onEdge);
          ASSERT_EQ(edges.size(), 1u);
          gp_Trsf scaling;
          scaling.SetScale(gp_Pnt(0, 0, 0), scale);
          BRepBuilderAPI_Transform transform(body, scaling, true);
          body               = transform.Shape();
          const auto edge    = transform.ModifiedShape(edges[0]);
          double     loosest = 0;
          for (TopExp_Explorer v(body, TopAbs_VERTEX); v.More(); v.Next())
            loosest = std::max(loosest, BRep_Tool::Tolerance(TopoDS::Vertex(v.Current())));
          const uint32_t id     = BRepExt::store(session(), body),
                         picked = BRepExt::store(session(), edge);
          const double before   = exactVolume(body);
          const auto   whole    = BRepExt::blendRange(session(),
                                                 id,
                                                 picked,
                                                 scale,
                                                 0,
                                                 law,
                                                 .5,
                                                 0,
                                                 0,
                                                 0,
                                                 1,
                                                      {},
                                                 BRepExt::failureHashBound);
          const double change   = exactVolume(BRepExt::get(session(), whole.resultId)) - before;
          // The quarter points land exactly at endpoints of the sampled brackets.
          for (const auto [first, last] : {std::pair{.17, .63}, std::pair{.25, .75}})
          {
            SCOPED_TRACE(testing::Message() << "range " << first << " to " << last);
            BRepExt::EvolutionData ranged;
            ASSERT_NO_THROW(ranged = BRepExt::blendRange(session(),
                                                         id,
                                                         picked,
                                                         scale,
                                                         0,
                                                         law,
                                                         .5,
                                                         0,
                                                         0,
                                                         first,
                                                         last,
                                                         {},
                                                         BRepExt::failureHashBound));
            const TopoDS_Shape& made = BRepExt::get(session(), ranged.resultId);
            EXPECT_TRUE(BRepExt::invalidity(made).empty());
            EXPECT_NEAR(exactVolume(made) - before,
                        (last - first) * change,
                        1e-6 * std::abs(change));
            for (TopExp_Explorer v(made, TopAbs_VERTEX); v.More(); v.Next())
              EXPECT_LE(BRep_Tool::Tolerance(TopoDS::Vertex(v.Current())), loosest);
          }
        }
}

// A chamfer at 30 degrees off a reference face whose setback on it grows along the edge, over the
// whole edge and over a range: on a right angle the other setback is d tan 30, and the section
// removed d^2 tan 30 / 2, integrated as above.
TEST(BRepFilletExt, AngleChamferWhoseSetbackGrowsRemovesItsSections)
{
  const double       a = 6, b = 4, c = 10, d0 = 0.5, d1 = 1.5, angle = M_PI / 6;
  const TopoDS_Shape box  = BRepPrimAPI_MakeBox(a, b, c).Shape();
  const TopoDS_Edge  edge = uprightAtFarCorner(box, a, b);
  ASSERT_FALSE(edge.IsNull());
  const auto faces =
    facesWhere(box, [&](const double* l) { return near(l[0], a) && near(l[3], a); });
  ASSERT_EQ(faces.size(), 1u);
  const double k        = (d1 - d0) / c;
  const auto   integral = [&](double z) {
    return std::tan(angle) * std::pow(d0 + k * z, 3) / (6 * k);
  };
  for (const auto& [start, end] : {std::pair{0.0, 1.0}, std::pair{0.2, 0.7}})
  {
    const uint32_t body = BRepExt::store(session(), box), picked = BRepExt::store(session(), edge),
                   reference   = BRepExt::store(session(), faces[0]);
    const auto          result = BRepExt::blendRange(session(),
                                            body,
                                            picked,
                                            d0,
                                            0,
                                            BRepExt::blending::Law::Chamfer,
                                            0.5,
                                            reference,
                                            angle,
                                            start,
                                            end,
                                                     {},
                                            BRepExt::failureHashBound,
                                                     {0, d0, 1, d1});
    const TopoDS_Shape& made   = BRepExt::get(session(), result.resultId);
    EXPECT_TRUE(BRepExt::invalidity(made).empty());
    EXPECT_NEAR(volume(made),
                a * b * c - (integral(end * c) - integral(start * c)),
                1e-9 * a * b * c)
      << start << " " << end;
  }
}

TEST(BRepFilletExt, StationLimitsClipConvexAndReentrantRounds)
{
  const double height = 8, radius = .6, lo = 1.5, hi = 6.25;
  for (bool reentrant : {false, true})
  {
    TopoDS_Shape body = BRepPrimAPI_MakeBox(6, 6, height).Shape();
    if (reentrant)
      body = BRepAlgoAPI_Cut(body, BRepPrimAPI_MakeBox(gp_Pnt(3, 3, -1), gp_Pnt(7, 7, 9))).Shape();
    const double xy   = reentrant ? 3 : 6;
    const auto   edge = uprightAtFarCorner(body, xy, xy);
    ASSERT_FALSE(edge.IsNull());
    const auto   id = BRepExt::store(session(), body), picked = BRepExt::store(session(), edge);
    const auto   result = BRepExt::filletStations(session(),
                                                id,
                                                  {picked},
                                                radius,
                                                  {picked, picked},
                                                  {xy, xy, 2., radius, xy, xy, 5., radius},
                                                  {picked, picked},
                                                  {xy, xy, hi, 0, 0, -3, xy, xy, lo, 0, 0, 2},
                                                  {},
                                                BRepExt::failureHashBound);
    const auto&  made   = BRepExt::get(session(), result.resultId);
    const double change = radius * radius * (1 - M_PI / 4) * (hi - lo);
    EXPECT_TRUE(BRepExt::invalidity(made).empty());
    EXPECT_NEAR(volume(made) - volume(body), reentrant ? change : -change, 1e-8);
  }
}

// An open parabolic rim has both ends in y>5 and its middle outside it.
// The retained portions are two runs, although there are only two crossings.
TEST(BRepFilletExt, OpenLimitedContourCannotRetainTwoRuns)
{
  for (double level : {1.0, 5.0, 9.0})
  {
    SCOPED_TRACE(level);
    NCollection_Array1<gp_Pnt> poles(1, 3);
    poles(1)                             = gp_Pnt(0, 10, 0);
    poles(2)                             = gp_Pnt(10, -10, 0);
    poles(3)                             = gp_Pnt(20, 10, 0);
    const Handle(Geom_BezierCurve) curve = new Geom_BezierCurve(poles);
    BRepBuilderAPI_MakeWire        wire;
    wire.Add(BRepBuilderAPI_MakeEdge(curve).Edge());
    wire.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(20, 10, 0), gp_Pnt(20, 20, 0)).Edge());
    wire.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(20, 20, 0), gp_Pnt(0, 20, 0)).Edge());
    wire.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 20, 0), gp_Pnt(0, 10, 0)).Edge());
    const TopoDS_Shape body =
      BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(wire.Wire()).Face(), gp_Vec(0, 0, 10));
    const auto selected = edgesWhere(body, [](const double* b) {
      return near(b[2], 10) && near(b[5], 10) && b[1] < 1;
    });
    ASSERT_EQ(selected.size(), 1);
    const auto id = BRepExt::store(session(), body), edge = BRepExt::store(session(), selected[0]);
    try
    {
      BRepExt::filletStations(session(),
                              id,
                              {edge},
                              .5,
                              {},
                              {},
                              {edge},
                              {10 * (1 - std::sqrt(level / 10)), level, 10, 0, 1, 0},
                              {},
                              BRepExt::failureHashBound);
      ADD_FAILURE() << "an open limited contour retained two disconnected runs";
    }
    catch (const BRepExt::Failure& failure)
    {
      EXPECT_EQ(failure.reason, BRepExt::unsupported_geometry) << failure.what();
    }
  }
}

TEST(BRepFilletExt, ReplacingAnUprightRoundChangesItsMeasuredRadiusAndVolume)
{
  auto&                    k   = session();
  const auto               box = BRepPrimAPI_MakeBox(8, 6, 4).Shape();
  BRepFilletAPI_MakeFillet round(box);
  round.Add(1., uprightAtFarCorner(box, 8, 6));
  round.Build();
  ASSERT_TRUE(round.IsDone());
  const auto body = BRepExt::store(k, round.Shape());
  for (TopExp_Explorer f(round.Shape(), TopAbs_FACE); f.More(); f.Next())
  {
    if (BRepAdaptor_Surface(TopoDS::Face(f.Current())).GetType() != GeomAbs_Cylinder)
      continue;
    const auto face       = BRepExt::store(k, f.Current());
    const auto dimensions = BRepExt::filletDimension(k, body, face, 1e-7);
    ASSERT_EQ(dimensions.size(), 7u);
    EXPECT_NEAR(dimensions[0], 1., 1e-9);
    const auto changed = BRepExt::refillet(k, body, face, 2., 1e-7, {}, BRepExt::failureHashBound);
    EXPECT_NEAR(volume(BRepExt::get(k, changed.resultId)), 192. - 16. * (1. - M_PI / 4.), 1e-7);
    return;
  }
  FAIL() << "Missing cylindrical blend";
}
