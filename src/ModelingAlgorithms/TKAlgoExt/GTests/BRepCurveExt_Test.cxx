// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

// Curve operations of BRepCurveExt against closed forms: location by arc length on a polyline and a
// circle, shape-preserving degree elevation, the cells of overlapping and nested loops, and the
// outline of a sphere and a cylinder, and a curve carried from one plane to another.

#include "BRepExtTest_Support.hxx"

#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>

#include <BRepAdaptor_CompCurve.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <Geom_Plane.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <TopExp_Explorer.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <TopoDS.hxx>
#include <GeomAbs_CurveType.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Circle.hxx>
#include <NCollection_Array1.hxx>

#include <BRepAdaptor_Curve.hxx>
#include <algorithm>
#include <Geom_BSplineCurve.hxx>
#include <utility>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <Geom_BezierSurface.hxx>
#include <NCollection_Array2.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopExp.hxx>
#include <BRep_Tool.hxx>
#include <gp_Circ.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <GeomConvert.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <NCollection_HArray1.hxx>
#include <IntCurvesFace_ShapeIntersector.hxx>
#include <gp_Lin.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <gtest/gtest.h>

using namespace BRepExtTest;

namespace
{

TopoDS_Wire polyline(const std::vector<gp_Pnt>& points, bool closed)
{
  BRepBuilderAPI_MakeWire maker;
  const size_t            n = points.size();
  for (size_t i = 0; i + (closed ? 0 : 1) < n; ++i)
    maker.Add(BRepBuilderAPI_MakeEdge(points[i], points[(i + 1) % n]).Edge());
  return maker.Wire();
}

Handle(Geom_BSplineCurve) interpolatedSpline(const std::vector<gp_Pnt>& points,
                                             bool                       periodic = false)
{
  Handle(NCollection_HArray1<gp_Pnt>) sites =
    new NCollection_HArray1<gp_Pnt>(1, int(points.size()));
  for (size_t i = 0; i < points.size(); ++i)
    (*sites)(int(i) + 1) = points[i];
  GeomAPI_Interpolate fit(sites, periodic, 1e-6);
  fit.Perform();
  return fit.Curve();
}

} // namespace

// Locations are by arc length, not by parameter. On a two-segment polyline of lengths 1 and 3 the
// point at a fraction f of the length is at distance 4 f along it, so f = 1/2 is one unit into the
// second segment (parameter-uniform stations would put it at the join), and the tangent is that
// segment's direction.
TEST(BRepCurveExt, LocationsAreByArcLength)
{
  const uint32_t id =
    BRepExt::store(session(), polyline({gp_Pnt(0, 0, 0), gp_Pnt(1, 0, 0), gp_Pnt(1, 3, 0)}, false));
  const auto v = BRepExt::curveLocations(session(), id, {0.0, 0.5, 1.0}, false);
  ASSERT_EQ(v.size(), 36u);
  EXPECT_NEAR(v[0], 0, 1e-9);
  EXPECT_NEAR(v[12], 1, 1e-7);
  EXPECT_NEAR(v[13], 1, 1e-7);
  EXPECT_NEAR(v[15], 0, 1e-7);
  EXPECT_NEAR(v[16], 1, 1e-7);
  EXPECT_NEAR(v[24], 1, 1e-9);
  EXPECT_NEAR(v[25], 3, 1e-9);
}

// On a circle of radius R in the xy-plane at fraction f the point is R (cos 2 pi f, sin 2 pi f),
// the tangent (-sin, cos), the Frenet normal points to the centre (-cos, -sin) and the binormal is
// the plane's normal. The rotation-minimising frame of a planar curve keeps its normal on the
// plane's normal: no twist is added where the curve has none.
TEST(BRepCurveExt, FramesOnACircleAreFrenetAndTwistFree)
{
  const double      R = 7;
  const TopoDS_Wire circle =
    BRepBuilderAPI_MakeWire(
      BRepBuilderAPI_MakeEdge(new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), R)).Edge())
      .Wire();
  const uint32_t            id          = BRepExt::store(session(), circle);
  const std::vector<double> fractions   = {0.0, 0.125, 0.3, 0.7};
  const auto                frenet      = BRepExt::curveLocations(session(), id, fractions, false);
  const auto                transported = BRepExt::curveLocations(session(), id, fractions, true);
  for (size_t i = 0; i < fractions.size(); ++i)
  {
    const double  th = 2 * M_PI * fractions[i];
    const double* f  = &frenet[12 * i];
    EXPECT_NEAR(f[0], R * std::cos(th), 1e-6);
    EXPECT_NEAR(f[1], R * std::sin(th), 1e-6);
    EXPECT_NEAR(f[3], -std::sin(th), 1e-6);
    EXPECT_NEAR(f[4], std::cos(th), 1e-6);
    EXPECT_NEAR(f[6], -std::cos(th), 1e-6);
    EXPECT_NEAR(f[7], -std::sin(th), 1e-6);
    EXPECT_NEAR(std::abs(f[11]), 1, 1e-6);
    const double* g = &transported[12 * i];
    EXPECT_NEAR(std::abs(g[8]), 1, 1e-6) << "fraction " << fractions[i];
    EXPECT_NEAR(g[6], 0, 1e-6);
    EXPECT_NEAR(g[7], 0, 1e-6);
  }
}

// Raising the degree of a cubic Bezier by k re-expresses the same curve: the degree grows by k and
// every point is where it was (degree elevation is exact, so the distance is rounding only).
TEST(BRepCurveExt, DegreeElevationKeepsTheCurve)
{
  NCollection_Array1<gp_Pnt> poles(1, 4);
  poles(1) = gp_Pnt(0, 0, 0);
  poles(2) = gp_Pnt(2, 5, 1);
  poles(3) = gp_Pnt(6, 4, -1);
  poles(4) = gp_Pnt(8, 0, 2);
  const TopoDS_Wire wire =
    BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(new Geom_BezierCurve(poles)).Edge()).Wire();
  const uint32_t id = BRepExt::store(session(), wire);
  const auto     result =
    BRepExt::refineCurve(session(), id, BRepExt::CurveRefinement::RaiseDegree, 2, 1e-9);
  const TopoDS_Shape&         raised = BRepExt::get(session(), result.resultId);
  const BRepAdaptor_CompCurve before(wire), after(TopoDS::Wire(raised));
  for (int k = 0; k <= 40; ++k)
  {
    const gp_Pnt p = before.Value(before.FirstParameter()
                                  + (before.LastParameter() - before.FirstParameter()) * k / 40);
    const gp_Pnt q = after.Value(after.FirstParameter()
                                 + (after.LastParameter() - after.FirstParameter()) * k / 40);
    EXPECT_LT(p.Distance(q), 1e-7) << "k=" << k;
  }
  // Lengths by adaptive quadrature: the fixed rule of BRepGProp differs by 1e-5 between degrees 3
  // and 5.
  const auto arc = [](const BRepAdaptor_CompCurve& curve) {
    return GCPnts_AbscissaPoint::Length(curve,
                                        curve.FirstParameter(),
                                        curve.LastParameter(),
                                        1e-10);
  };
  EXPECT_NEAR(arc(after), arc(before), 1e-8);
}

namespace
{

TopoDS_Wire rectangle(double x0, double y0, double x1, double y1)
{
  return polyline({gp_Pnt(x0, y0, 0), gp_Pnt(x1, y0, 0), gp_Pnt(x1, y1, 0), gp_Pnt(x0, y1, 0)},
                  true);
}

std::vector<double> areasOfFaces(const TopoDS_Shape& shape)
{
  std::vector<double> areas;
  for (TopExp_Explorer it(shape, TopAbs_FACE); it.More(); it.Next())
    areas.push_back(area(it.Current()));
  std::sort(areas.begin(), areas.end());
  return areas;
}

} // namespace

// Two overlapping rectangles, [0,6] x [0,4] and [4,10] x [2,6], cut the plane into three bounded
// cells: A alone (24 - 4 = 20), B alone (20) and the overlap [4,6] x [2,4] (4). A cell lost at an
// intersection, or one counted twice, changes the number or the areas at first order.
TEST(BRepCurveExt, RegionsOfTwoOverlappingRectanglesAreTheThreeCells)
{
  const std::vector<uint32_t> curves = {BRepExt::store(session(), rectangle(0, 0, 6, 4)),
                                        BRepExt::store(session(), rectangle(4, 2, 10, 6))};
  const auto result = BRepExt::regions(session(), curves, {0, 0, 0}, {0, 0, 1}, 1e-7);
  const auto areas  = areasOfFaces(BRepExt::get(session(), result.resultId));
  ASSERT_EQ(areas.size(), 3u);
  EXPECT_NEAR(areas[0], 4, 1e-9);
  EXPECT_NEAR(areas[1], 20, 1e-9);
  EXPECT_NEAR(areas[2], 20, 1e-9);
}

// A rectangle with a loop inside it that touches nothing gives two cells, the inner one and the
// ring between: 3 x 2 and 10 x 8 - 3 x 2. Treating the inner loop as a hole of nothing, or
// dropping the ring's hole, gives areas 6 and 80 or 6 and 6.
TEST(BRepCurveExt, RegionsOfANestedLoopAreTheInnerCellAndTheRing)
{
  const std::vector<uint32_t> curves = {BRepExt::store(session(), rectangle(0, 0, 10, 8)),
                                        BRepExt::store(session(), rectangle(3.5, 3, 6.5, 5))};
  const auto result = BRepExt::regions(session(), curves, {0, 0, 0}, {0, 0, 1}, 1e-7);
  const auto areas  = areasOfFaces(BRepExt::get(session(), result.resultId));
  ASSERT_EQ(areas.size(), 2u);
  EXPECT_NEAR(areas[0], 6, 1e-9);
  EXPECT_NEAR(areas[1], 74, 1e-9);
}

// Curves that are not in the plane asked for are refused rather than projected.
TEST(BRepCurveExt, RegionsRefuseCurvesOutsideThePlane)
{
  const std::vector<uint32_t> curves = {BRepExt::store(session(), rectangle(0, 0, 6, 4))};
  EXPECT_THROW(BRepExt::regions(session(), curves, {0, 0, 1}, {0, 0, 1}, 1e-7), std::exception);
}

// The outline of a sphere of radius R seen from any direction is its great circle of radius R
// about the centre, in the plane through the centre normal to the view: length 2 pi R, every
// point at distance R from the centre.
TEST(BRepCurveExt, OutlineOfASphereIsItsGreatCircle)
{
  const double       R = 5;
  const gp_Pnt       centre(1, 2, 3);
  const TopoDS_Shape sphere = BRepPrimAPI_MakeSphere(centre, R).Shape();
  const uint32_t     id     = BRepExt::store(session(), sphere);
  const auto result        = BRepExt::outline(session(), id, {0, 0, 3}, {0, 0, 1}, {1, 0, 0}, true);
  const TopoDS_Shape& made = BRepExt::get(session(), result.resultId);
  EXPECT_NEAR(length(made), 2 * M_PI * R, 1e-6 * 2 * M_PI * R);
  for (TopExp_Explorer it(made, TopAbs_EDGE); it.More(); it.Next())
  {
    BRepAdaptor_Curve edge(TopoDS::Edge(it.Current()));
    for (int k = 0; k <= 8; ++k)
    {
      const gp_Pnt p =
        edge.Value(edge.FirstParameter() + (edge.LastParameter() - edge.FirstParameter()) * k / 8);
      EXPECT_NEAR(p.Distance(centre), R, 1e-7);
      EXPECT_NEAR(p.Z(), centre.Z(), 1e-7);
    }
  }
}

// A cylinder of radius 3 and length 10 along x, seen along z, has the outline of a rectangle
// 10 x 6: the two generators at y = +-3 and the end circles seen edge on. Its box is
// [0,10] x [-3,3] and the two long sides are 10 each.
TEST(BRepCurveExt, OutlineOfACylinderSeenSideOnIsItsTwoGenerators)
{
  const TopoDS_Shape cylinder =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)), 3, 10).Shape();
  const auto          result = BRepExt::outline(session(),
                                       BRepExt::store(session(), cylinder),
                                                {0, 0, 0},
                                                {0, 0, 1},
                                                {1, 0, 0},
                                       true);
  const TopoDS_Shape& made   = BRepExt::get(session(), result.resultId);
  Bnd_Box             box;
  BRepBndLib::Add(made, box);
  double b[6];
  box.Get(b[0], b[1], b[2], b[3], b[4], b[5]);
  EXPECT_NEAR(b[0], 0, 1e-6);
  EXPECT_NEAR(b[3], 10, 1e-6);
  EXPECT_NEAR(b[1], -3, 1e-6);
  EXPECT_NEAR(b[4], 3, 1e-6);
  int generators = 0;
  for (TopExp_Explorer it(made, TopAbs_EDGE); it.More(); it.Next())
    if (std::abs(length(it.Current()) - 10) < 1e-6)
      ++generators;
  EXPECT_EQ(generators, 2);
}

namespace
{

TopoDS_Face squarePlane(double z, double side)
{
  return BRepBuilderAPI_MakeFace(
           new Geom_Plane(gp_Ax3(gp_Pnt(0, 0, z), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0))),
           0,
           side,
           0,
           side,
           1e-7)
    .Face();
}

//! The largest distance from the points of `shape`'s edges to the segment from `a` to `b`, and the
//! farthest the edges' ends reach from them.
double offSegment(const TopoDS_Shape& shape, const gp_Pnt& a, const gp_Pnt& b)
{
  const gp_Lin line(a, gp_Dir(gp_Vec(a, b)));
  double       worst = 0;
  for (TopExp_Explorer it(shape, TopAbs_EDGE); it.More(); it.Next())
  {
    BRepAdaptor_Curve curve(TopoDS::Edge(it.Current()));
    for (int k = 0; k <= 16; ++k)
    {
      const gp_Pnt p     = curve.Value(curve.FirstParameter()
                                   + (curve.LastParameter() - curve.FirstParameter()) * k / 16);
      worst              = std::max(worst, line.Distance(p));
      const double along = gp_Vec(a, p).Dot(gp_Vec(a, b)) / gp_Vec(a, b).SquareMagnitude();
      worst              = std::max(worst, std::max(-along, along - 1.0));
    }
  }
  return worst;
}

} // namespace

// A line from (1, 1, 0) to (9, 1, 3) over a 10 x 10 reference square, carried to a 20 x 20 square
// at height 5 by shares of the parameters: a point (x, y) h above the reference goes to (2x, 2y)
// on the target and h along its normal. The map is linear, so the image is the straight line
// from (2, 2, 5) to (18, 2, 8). Mirroring turns u into 1 - u, so x goes to 20 - 2x; swapping
// exchanges u and v, so the line runs along y; flipping the normal puts the heights below the
// target. Each of these is a change of the shares or of the sign that a wrong order of the
// operations would not give.
TEST(BRepCurveExt, DeformCurveUvnCarriesALineToTheLineOfTheLinearMap)
{
  const uint32_t line =
    BRepExt::store(session(), polyline({gp_Pnt(1, 1, 0), gp_Pnt(9, 1, 3)}, false));
  const uint32_t source = BRepExt::store(session(), squarePlane(0, 10));
  const uint32_t target = BRepExt::store(session(), squarePlane(5, 20));
  const auto     carry  = [&](bool swap, bool mirror, bool flip) {
    return BRepExt::get(session(),
                        BRepExt::deformCurveUVN(session(),
                                                line,
                                                source,
                                                target,
                                                     {1, 1, 1},
                                                     {0, 0, 0},
                                                swap,
                                                mirror,
                                                flip,
                                                1e-7)
                          .resultId);
  };
  EXPECT_LT(offSegment(carry(false, false, false), gp_Pnt(2, 2, 5), gp_Pnt(18, 2, 8)), 1e-6);
  EXPECT_LT(offSegment(carry(false, true, false), gp_Pnt(18, 2, 5), gp_Pnt(2, 2, 8)), 1e-6);
  EXPECT_LT(offSegment(carry(true, false, false), gp_Pnt(2, 2, 5), gp_Pnt(2, 18, 8)), 1e-6);
  EXPECT_LT(offSegment(carry(false, false, true), gp_Pnt(2, 2, 5), gp_Pnt(18, 2, 2)), 1e-6);
}

TEST(BRepCurveExt, PlaneProjectionPreservesDistinctCurvesThroughFiveCommonPoints)
{
  for (const double scale : {0.1, 1.0, 10.0})
  {
    TopoDS_Compound input;
    BRep_Builder    builder;
    builder.MakeCompound(input);
    const double y[] = {0, 37.5, -81.25, 81.25, -37.5, 0};
    for (const double sign : {-1.0, 1.0})
    {
      NCollection_Array1<gp_Pnt> poles(1, 6);
      for (int i = 0; i < 6; ++i)
        poles(i + 1) = gp_Pnt(4 * i * scale, sign * y[i] * scale, sign * scale);
      builder.Add(input, BRepBuilderAPI_MakeEdge(new Geom_BezierCurve(poles)).Edge());
    }
    const auto result =
      BRepExt::projectPlane(session(), BRepExt::store(session(), input), {0, 0, 0}, {0, 0, 1});
    int edges = 0;
    for (TopExp_Explorer it(BRepExt::get(session(), result.resultId), TopAbs_EDGE); it.More();
         it.Next())
      ++edges;
    EXPECT_EQ(edges, 2);
  }
}

TEST(BRepCurveExt, PlaneProjectionStillMergesCoincidentReversedCurves)
{
  TopoDS_Compound input;
  BRep_Builder    builder;
  builder.MakeCompound(input);
  NCollection_Array1<gp_Pnt> poles(1, 4);
  poles(1)                       = gp_Pnt(0, 0, 1);
  poles(2)                       = gp_Pnt(3, 4, 1);
  poles(3)                       = gp_Pnt(6, -4, 1);
  poles(4)                       = gp_Pnt(10, 0, 1);
  Handle(Geom_BezierCurve) curve = new Geom_BezierCurve(poles);
  builder.Add(input, BRepBuilderAPI_MakeEdge(curve).Edge());
  curve = Handle(Geom_BezierCurve)::DownCast(curve->Copy());
  curve->Translate(gp_Vec(0, 0, 4));
  curve->Reverse();
  builder.Add(input, BRepBuilderAPI_MakeEdge(curve).Edge());
  const auto result =
    BRepExt::projectPlane(session(), BRepExt::store(session(), input), {0, 0, 0}, {0, 0, 1});
  int edges = 0;
  for (TopExp_Explorer it(BRepExt::get(session(), result.resultId), TopAbs_EDGE); it.More();
       it.Next())
    ++edges;
  EXPECT_EQ(edges, 1);
}

TEST(BRepCurveExt, FixedCountRebuildInterpolatesOpenAndPeriodicSites)
{
  const std::vector<gp_Pnt> vertices{{-2, 1, 0}, {1, 4, 2}, {5, -1, 1}, {7, 2, -2}};
  for (bool closed : {false, true})
  {
    const auto            wire = polyline(vertices, closed);
    const auto            id   = BRepExt::store(session(), wire);
    BRepAdaptor_CompCurve source(wire, true);
    for (int degree : {1, 2, 3, 4, 6, 9})
      for (int count : {degree + 1, degree + 5})
      {
        SCOPED_TRACE(::testing::Message()
                     << "closed=" << closed << " degree=" << degree << " count=" << count);
        const auto      result = BRepExt::rebuildCurve(session(),
                                                  id,
                                                  BRepExt::CurveRebuild::Count,
                                                  1e-7,
                                                  false,
                                                  degree,
                                                  count);
        TopExp_Explorer edges(BRepExt::get(session(), result.resultId), TopAbs_EDGE);
        ASSERT_TRUE(edges.More());
        BRepAdaptor_Curve fit(TopoDS::Edge(edges.Current()));
        ASSERT_EQ(fit.GetType(), GeomAbs_BSplineCurve);
        EXPECT_EQ(fit.Degree(), degree);
        EXPECT_EQ(fit.NbPoles(), count);
        EXPECT_EQ(fit.IsPeriodic(), closed);
        for (int i = 0; i < count; ++i)
        {
          double u = 0;
          if (closed)
            u = (i + (degree % 2 == 0 ? 0.5 : 0.0)) / count;
          else
            for (int k = 1; k <= degree; ++k)
              u +=
                double(std::clamp(i + k - degree, 0, count - degree)) / (count - degree) / degree;
          const gp_Pnt expected = source.Value(
            source.FirstParameter() + u * (source.LastParameter() - source.FirstParameter()));
          EXPECT_LT(fit.Value(u).Distance(expected), 1e-9) << "site " << i;
        }
        edges.Next();
        EXPECT_FALSE(edges.More());
      }
  }
}

TEST(BRepCurveExt, PeriodicInterpolationUsesChordKnotsThroughTheSeam)
{
  const std::vector<gp_Pnt> points{{2, -3, 1}, {4, -1, 2}, {3, 7, -1}, {-2, 5, 4}, {-4, -2, 2}};
  for (int count : {3, 5})
  {
    std::vector<double> coordinates;
    for (int i = 0; i < count; ++i)
      coordinates.insert(coordinates.end(), {points[i].X(), points[i].Y(), points[i].Z()});
    const auto        result = BRepExt::interpolateClosed(session(), coordinates);
    BRepAdaptor_Curve curve(TopoDS::Edge(BRepExt::get(session(), result.resultId)));
    EXPECT_TRUE(curve.IsPeriodic());
    EXPECT_EQ(curve.Degree(), 3);
    EXPECT_EQ(curve.NbPoles(), count);
    double knot = 0;
    for (int i = 0; i < count; ++i)
    {
      EXPECT_LT(curve.Value(knot).Distance(points[i]), 1e-10);
      knot += points[i].Distance(points[(i + 1) % count]);
    }
    EXPECT_NEAR(curve.LastParameter(), knot, 1e-12);
    gp_Pnt p, q;
    gp_Vec left, right, left2, right2;
    curve.D2(knot - 1e-10, p, left, left2);
    curve.D2(1e-10, q, right, right2);
    EXPECT_LT((left - right).Magnitude(), 1e-8);
    EXPECT_LT((left2 - right2).Magnitude(), 1e-8);
  }
}

TEST(BRepCurveExt, WeightedRebuildBalancesFidelityAndCurvatureWithFixedEnds)
{
  NCollection_Array1<gp_Pnt> poles(1, 3);
  poles(1) = gp_Pnt(-4, 0, 0);
  poles(2) = gp_Pnt(0, 5, 2);
  poles(3) = gp_Pnt(4, 0, 0);
  const auto wire =
    BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(new Geom_BezierCurve(poles)).Edge()).Wire();
  const auto id = BRepExt::store(session(), wire);
  // The middle pole of a quadratic has coefficient 2t(1-t) and second difference -2.
  double meanSquare = 0;
  for (int i = 0; i <= 24; ++i)
  {
    const double t = i / 24.0;
    meanSquare += std::pow(2 * t * (1 - t), 2) / 25;
  }
  for (double weight : {0.1, 0.6, 1.0})
  {
    const auto      made = BRepExt::rebuildCurveWeighted(session(), id, 2, 3, weight);
    TopExp_Explorer edges(BRepExt::get(session(), made.resultId), TopAbs_EDGE);
    ASSERT_TRUE(edges.More());
    const auto spline = BRepAdaptor_Curve(TopoDS::Edge(edges.Current())).BSpline();
    ASSERT_EQ(spline->NbPoles(), 3);
    const double share = weight * meanSquare / (weight * meanSquare + 4 * (1 - weight));
    EXPECT_LT(spline->Pole(1).Distance(poles(1)), 1e-10);
    EXPECT_LT(spline->Pole(2).Distance(gp_Pnt(0, 5 * share, 2 * share)), 1e-10);
    EXPECT_LT(spline->Pole(3).Distance(poles(3)), 1e-10);
  }
  for (int count : {2, 8})
  {
    const int       degree = count == 2 ? 1 : 3;
    const auto      made   = BRepExt::rebuildCurveWeighted(session(), id, degree, count, 1.0);
    TopExp_Explorer edges(BRepExt::get(session(), made.resultId), TopAbs_EDGE);
    ASSERT_TRUE(edges.More());
    BRepAdaptor_Curve fit(TopoDS::Edge(edges.Current()));
    for (int i = 0; i <= 20; ++i)
    {
      const double t = i / 20.0, bend = count == 2 ? 0.0 : t * (1 - t);
      EXPECT_LT(fit.Value(t).Distance(gp_Pnt(8 * t - 4, 10 * bend, 4 * bend)), 1e-10);
    }
  }
}

TEST(BRepCurveExt, PlanarOffsetsDistinguishCornerJoinsAndVanishingLoops)
{
  const auto       wire = rectangle(-2, -1, 4, 3);
  const auto       id   = BRepExt::store(session(), wire);
  constexpr double d    = 0.5;
  for (auto gap :
       {BRepExt::OffsetGap::Round, BRepExt::OffsetGap::Linear, BRepExt::OffsetGap::Natural})
  {
    const double extra = gap == BRepExt::OffsetGap::Round    ? 2 * M_PI
                         : gap == BRepExt::OffsetGap::Linear ? 4 * std::sqrt(2.0)
                                                             : 8;
    const auto   grown = BRepExt::offsetCurve(session(), id, d, gap);
    EXPECT_NEAR(length(BRepExt::get(session(), grown.resultId)), 20 + d * extra, 1e-6);
    const auto inner = BRepExt::offsetCurve(session(), id, -d, gap);
    EXPECT_NEAR(length(BRepExt::get(session(), inner.resultId)), 20 - d * 8, 1e-6);
    EXPECT_THROW(BRepExt::offsetCurve(session(), id, -2.5, gap), BRepExt::Failure);
  }
}

TEST(BRepCurveExt, OffsetRegionPreservesClipsAndClosesAnEccentricHole)
{
  BRepBuilderAPI_MakeFace region(rectangle(0, 0, 10, 8));
  region.Add(TopoDS::Wire(rectangle(1, 2, 3, 6).Reversed()));
  const auto id = BRepExt::store(session(), region.Face());
  for (const auto& [distance, expected] : {std::pair{0.25, 10.5 * 8.5 - 1.5 * 3.5},
                                           std::pair{-0.6, 8.8 * 6.8 - 3 * 5.2},
                                           std::pair{1.1, 12.2 * 10.2}})
  {
    const auto result =
      BRepExt::offsetRegion(session(), id, distance, BRepExt::OffsetGap::Natural, 1e-7);
    const auto areas = areasOfFaces(BRepExt::get(session(), result.resultId));
    ASSERT_EQ(areas.size(), 1u) << distance;
    EXPECT_NEAR(areas.front(), expected, 1e-6) << distance;
  }
}

TEST(BRepCurveExt, OutlineFollowsTheTurningLineOfAQuadraticSheet)
{
  // z = (v - a - bu)^2 has its lower silhouette along v = a + bu when viewed along y.
  constexpr double           a = 0.21, b = 0.47;
  NCollection_Array2<gp_Pnt> poles(1, 3, 1, 3);
  for (int i = 0; i <= 2; ++i)
    for (int j = 0; j <= 2; ++j)
    {
      const double u = i / 2.0, v = j / 2.0;
      const double z = (j == 2 ? 1.0 : 0.0) - 2 * a * v - 2 * b * u * v + a * a + 2 * a * b * u
                       + (i == 2 ? b * b : 0.0);
      poles(i + 1, j + 1) = gp_Pnt(u, v, z);
    }
  const auto  face   = BRepBuilderAPI_MakeFace(new Geom_BezierSurface(poles), 1e-7).Face();
  const auto  result = BRepExt::outline(session(),
                                       BRepExt::store(session(), face),
                                        {0, 0, 0},
                                        {0, 1, 0},
                                        {1, 0, 0},
                                       true);
  const auto& shape  = BRepExt::get(session(), result.resultId);
  for (double u : {0.15, 0.52, 0.85})
  {
    const auto                 vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(u, a + b * u, 0)).Vertex();
    BRepExtrema_DistShapeShape gap(vertex, shape);
    ASSERT_TRUE(gap.IsDone());
    EXPECT_LT(gap.Value(), 1e-6);
  }
}

TEST(BRepCurveExt, AxialOutlinesKeepTheFrontCapOfPolygonalAndRoundPrisms)
{
  const gp_Dir viewing(0, 0, 1);
  const auto   circle =
    BRepBuilderAPI_MakeWire(
      BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(1, 2, 0), viewing), 3)).Edge())
      .Wire();
  auto rim =
    polyline({gp_Pnt(-2, -1, 0), gp_Pnt(5, -1, 0), gp_Pnt(4, 3, 0), gp_Pnt(-1, 4, 0)}, true);
  for (const auto& wire : {circle, rim})
  {
    const auto prism =
      BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(wire).Face(), gp_Vec(0, 0, 7)).Shape();
    const auto id = BRepExt::store(session(), prism);
    for (double sign : {-1.0, 1.0})
    {
      const auto result = BRepExt::outline(session(), id, {0, 0, 0}, {0, 0, sign}, {1, 0, 0}, true);
      const auto& shape = BRepExt::get(session(), result.resultId);
      EXPECT_NEAR(length(shape), length(wire), 1e-6);
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> vertices, original;
      TopExp::MapShapes(shape, TopAbs_VERTEX, vertices);
      TopExp::MapShapes(wire, TopAbs_VERTEX, original);
      EXPECT_EQ(vertices.Extent(), original.Extent());
      for (const auto& v : vertices)
        EXPECT_NEAR(BRep_Tool::Pnt(TopoDS::Vertex(v)).Z(), sign > 0 ? 7 : 0, 1e-6);
    }
  }
}

TEST(BRepCurveExt, OutlineSeparatesDisjointShadowsAndClipsOverlappingOnes)
{
  constexpr double radius = 3;
  for (double halfSpacing : {1.0, 3.5})
  {
    TopoDS_Compound shapes;
    BRep_Builder    builder;
    builder.MakeCompound(shapes);
    for (double side : {-1.0, 1.0})
      builder.Add(
        shapes,
        BRepPrimAPI_MakeSphere(gp_Pnt(17 + side * halfSpacing, -9, side * 4), radius).Shape());
    const auto   made        = BRepExt::outline(session(),
                                       BRepExt::store(session(), shapes),
                                                {0, 0, 0},
                                                {0, 0, 1},
                                                {1, 0, 0},
                                       true);
    const double hiddenAngle = halfSpacing < radius ? std::acos(halfSpacing / radius) : 0.0;
    EXPECT_NEAR(length(BRepExt::get(session(), made.resultId)),
                4 * radius * (M_PI - hiddenAngle),
                1e-5);
  }
}

TEST(BRepCurveExt, PlaneProjectionRecognizesIndependentKnotRefinements)
{
  NCollection_Array1<gp_Pnt> poles(1, 4);
  poles(1)             = gp_Pnt(0, 0, 0);
  poles(2)             = gp_Pnt(1, 0.4, 0);
  poles(3)             = gp_Pnt(2, -0.3, 0);
  poles(4)             = gp_Pnt(3, 0.2, 0);
  const auto      base = GeomConvert::CurveToBSplineCurve(new Geom_BezierCurve(poles));
  TopoDS_Compound input;
  BRep_Builder    builder;
  builder.MakeCompound(input);
  for (int i = 0; i < 4; ++i)
  {
    const auto curve = Handle(Geom_BSplineCurve)::DownCast(base->Copy());
    curve->IncreaseDegree(3 + i);
    curve->InsertKnot(0.13 + 0.08 * i, 1 + i, 0, false);
    curve->InsertKnot(0.57 + 0.07 * i, 2, 0, false);
    curve->Translate(gp_Vec(0, 0, i));
    if (i % 2)
      curve->Reverse();
    builder.Add(input, BRepBuilderAPI_MakeEdge(curve).Edge());
  }
  const auto result =
    BRepExt::projectPlane(session(), BRepExt::store(session(), input), {0, 0, 0}, {0, 0, 1});
  TopExp_Explorer edges(BRepExt::get(session(), result.resultId), TopAbs_EDGE);
  ASSERT_TRUE(edges.More());
  edges.Next();
  EXPECT_FALSE(edges.More());
}

TEST(BRepCurveExt, SplineProjectionCoversBothSidesOfASpherePole)
{
  const auto spline =
    interpolatedSpline({gp_Pnt(-3, -1, 0), gp_Pnt(-1, 1, 0), gp_Pnt(1, -1, 0), gp_Pnt(3, 1, 0)});
  const auto wire   = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(spline).Edge()).Wire();
  const auto source = BRepExt::store(session(), wire);
  const auto sphere = BRepExt::store(session(), BRepPrimAPI_MakeSphere(5).Shape());
  for (bool both : {false, true})
  {
    BRepExt::EvolutionData made;
    ASSERT_NO_THROW(made = BRepExt::projectCurve(session(), source, sphere, {0, 0, 1}, both))
      << both;
    const auto& result = BRepExt::get(session(), made.resultId);
    for (int i = 0; i <= 24; ++i)
    {
      const gp_Pnt p = spline->Value(
        spline->FirstParameter() + (spline->LastParameter() - spline->FirstParameter()) * i / 24);
      const double z = std::sqrt(25 - p.X() * p.X() - p.Y() * p.Y());
      for (int side : {1, -1})
      {
        if (side < 0 && !both)
          continue;
        const auto q = BRepBuilderAPI_MakeVertex(gp_Pnt(p.X(), p.Y(), side * z)).Vertex();
        BRepExtrema_DistShapeShape gap(q, result);
        ASSERT_TRUE(gap.IsDone());
        EXPECT_LT(gap.Value(), 1e-5) << "sample " << i << ", side " << side;
      }
    }
  }
}

TEST(BRepCurveExt, CurveCurtainHonoursOneAndTwoSidedSweepDirections)
{
  const auto wire   = polyline({{2, -1, 0}, {5, -1, 0}}, false);
  const auto source = BRepExt::store(session(), wire);
  for (bool both : {false, true})
  {
    const auto result = BRepExt::curveCurtain(session(), source, {0, 0, 1}, both);
    IntCurvesFace_ShapeIntersector rays;
    rays.Load(BRepExt::get(session(), result.resultId), 1e-7);
    for (double z : {-4., 4.})
    {
      rays.Perform(gp_Lin(gp_Pnt(3, -2, z), gp_Dir(0, 1, 0)), 0, 2);
      ASSERT_TRUE(rays.IsDone());
      EXPECT_EQ(rays.NbPnt(), (both || z > 0) ? 1 : 0);
    }
  }
}

TEST(BRepCurveExt, ExtensionKeepsOriginalEdgesAndUsesTheNearestForwardTarget)
{
  const TopoDS_Wire wire   = polyline({gp_Pnt(-2, 0, 0), gp_Pnt(0, 0, 0), gp_Pnt(1, 0, 0)}, false);
  const auto        source = BRepExt::store(session(), wire);
  constexpr double  tolerance = 1e-7;
  // The nearer target rises one unit per three along the wire. Its normal tolerance projects
  // onto the wire by 1 / sin(atan(1/3)).
  const double alongTolerance = tolerance * std::sqrt(10.0);
  for (bool atStart : {false, true})
  {
    const double    sign = atStart ? -1 : 1, end = atStart ? -2 : 1;
    TopoDS_Compound targets;
    BRep_Builder    builder;
    builder.MakeCompound(targets);
    for (double reach : {8., 3.})
      builder.Add(
        targets,
        BRepBuilderAPI_MakeEdge(gp_Pnt(end, 1, 0), gp_Pnt(end + 2 * sign * reach, -1, 0)).Edge());
    const auto target = BRepExt::store(session(), targets);
    for (auto mode : {BRepExt::CurveExtension::Linear,
                      BRepExt::CurveExtension::Natural,
                      BRepExt::CurveExtension::Soft,
                      BRepExt::CurveExtension::Arc})
      for (double distance : {0., 10.})
      {
        const auto made =
          BRepExt::extendCurve(session(), source, atStart, mode, distance, target, tolerance);
        const auto& shape = BRepExt::get(session(), made.resultId);
        EXPECT_NEAR(length(shape), 6, alongTolerance);
        NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> edges;
        TopExp::MapShapes(shape, TopAbs_EDGE, edges);
        ASSERT_EQ(edges.Extent(), 3);
        for (TopExp_Explorer it(wire, TopAbs_EDGE); it.More(); it.Next())
          EXPECT_TRUE(edges.Contains(it.Current()));
        BRepAdaptor_CompCurve curve(TopoDS::Wire(shape));
        EXPECT_LT(curve.Value(atStart ? curve.FirstParameter() : curve.LastParameter())
                    .Distance(gp_Pnt(end + sign * 3, 0, 0)),
                  alongTolerance);
      }
  }
}

TEST(BRepCurveExt, ImplicitTargetReachReportsClosedAndSingularInputs)
{
  const auto target =
    BRepExt::store(session(), BRepBuilderAPI_MakeEdge(gp_Pnt(3, -2, 0), gp_Pnt(3, 2, 0)).Edge());
  NCollection_Array1<gp_Pnt> poles(1, 4);
  poles(1) = gp_Pnt(-2, 0, 0);
  poles(2) = gp_Pnt(-1, 1, 0);
  poles(3) = poles(4) = gp_Pnt(0, 0, 0);
  const auto cusp =
    BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(new Geom_BezierCurve(poles)).Edge()).Wire();
  for (const auto& [wire, reason] :
       {std::pair{rectangle(-2, -1, 1, 1), "a closed curve has no endpoint to extend"},
        std::pair{cusp, "endpoint tangent is singular"}})
  {
    const auto id = BRepExt::store(session(), wire);
    try
    {
      BRepExt::extendCurve(session(), id, false, BRepExt::CurveExtension::Natural, 0, target, 1e-7);
      FAIL() << "Expected invalid input";
    }
    catch (const BRepExt::Failure& e)
    {
      EXPECT_EQ(e.operation, "extendCurve");
      EXPECT_EQ(e.reason, BRepExt::invalid_input);
      EXPECT_EQ(e.message, reason);
    }
  }
}

TEST(BRepCurveExt, TangentCircleFindsBothSidesOfASplineBetweenParallelLines)
{
  const auto spline = interpolatedSpline({{0.5, -1, 0}, {-0.5, 1, 0}, {0.5, 3, 0}, {-0.3, 5, 0}});
  const auto wall   = BRepExt::store(session(), BRepBuilderAPI_MakeEdge(spline).Edge());
  const auto line   = [](double y) {
    return BRepExt::store(session(),
                          BRepBuilderAPI_MakeEdge(gp_Pnt(-8, y, 0), gp_Pnt(8, y, 0)).Edge());
  };
  const auto low = line(0), high = line(4);
  for (double side : {-1., 1.})
  {
    const auto      made = BRepExt::tangentCircle(session(),
                                             low,
                                             high,
                                             wall,
                                             0,
                                                  {0, 0, 0},
                                                  {0, 0, 1},
                                                  {1, 0, 0},
                                                  {side * 5, 2, 0},
                                             1e-7);
    TopExp_Explorer edges(BRepExt::get(session(), made.resultId), TopAbs_EDGE);
    ASSERT_TRUE(edges.More());
    const auto circle = BRepAdaptor_Curve(TopoDS::Edge(edges.Current())).Circle();
    EXPECT_NEAR(circle.Radius(), 2, 1e-8);
    EXPECT_NEAR(circle.Location().Y(), 2, 1e-8);
    EXPECT_GT(side * circle.Location().X(), 1.5);
    GeomAPI_ProjectPointOnCurve foot(circle.Location(), spline);
    ASSERT_GT(foot.NbPoints(), 0);
    EXPECT_NEAR(foot.LowerDistance(), circle.Radius(), 1e-8);
  }
}

TEST(BRepCurveExt, TangentArcFindsSplineContactsAndTrimmedLineEndpoints)
{
  const auto spline =
    interpolatedSpline({{4, -6, 0}, {4.3, -3, 0}, {3.8, 0, 0}, {4.2, 3, 0}, {3.9, 6, 0}});
  const auto line = BRepBuilderAPI_MakeEdge(gp_Pnt(4, 1, 0), gp_Pnt(4, 4, 0)).Edge();
  for (const auto& edge : {line, BRepBuilderAPI_MakeEdge(spline).Edge()})
  {
    SCOPED_TRACE(edge.IsSame(line) ? "line endpoint" : "spline");
    BRepExt::EvolutionData made;
    ASSERT_NO_THROW(made = BRepExt::tangentArcToCurve(session(),
                                                      {0, 0, 0},
                                                      {1, 0, 0},
                                                      BRepExt::store(session(), edge),
                                                      {0, 0, 1},
                                                      {4, 4, 0},
                                                      1e-7));
    TopExp_Explorer it(BRepExt::get(session(), made.resultId), TopAbs_EDGE);
    ASSERT_TRUE(it.More());
    BRepAdaptor_Curve arc(TopoDS::Edge(it.Current()));
    ASSERT_EQ(arc.GetType(), GeomAbs_Circle);
    const auto end = arc.Value(arc.LastParameter());
    gp_Pnt     start;
    gp_Vec     derivative;
    arc.D1(arc.FirstParameter(), start, derivative);
    EXPECT_LT(start.Distance(gp_Pnt(0, 0, 0)), 1e-8);
    EXPECT_LT(derivative.Angle(gp_Vec(1, 0, 0)), 1e-7);
    if (edge.IsSame(line))
      EXPECT_LT(end.Distance(gp_Pnt(4, 4, 0)), 1e-7);
    else
    {
      GeomAPI_ProjectPointOnCurve foot(end, spline);
      ASSERT_GT(foot.NbPoints(), 0);
      EXPECT_LT(foot.LowerDistance(), 1e-7);
      gp_Pnt q;
      gp_Vec tangent;
      spline->D1(foot.LowerDistanceParameter(), q, tangent);
      EXPECT_LT(
        std::abs(tangent.Normalized().Dot(gp_Vec(arc.Circle().Location(), end).Normalized())),
        1e-7);
    }
  }
}

TEST(BRepCurveExt, SplineOffsetsUseTheWorkingScaleAtEveryModelSize)
{
  for (double scale : {0.125, 1., 40.})
  {
    auto point = [=](double x, double y) {
      return gp_Pnt((17 + x) * scale, (5 + y) * scale, 3 * scale);
    };
    const auto              a = point(0, 0), b = point(6, 0), c = point(6, 4), d = point(0, 4);
    const auto              spline = interpolatedSpline({a, point(1, 0), point(4, 0), b});
    BRepBuilderAPI_MakeWire wire(BRepBuilderAPI_MakeEdge(spline).Edge());
    wire.Add(BRepBuilderAPI_MakeEdge(b, c).Edge());
    wire.Add(BRepBuilderAPI_MakeEdge(c, d).Edge());
    wire.Add(BRepBuilderAPI_MakeEdge(d, a).Edge());
    const auto made = BRepExt::offsetCurve(session(),
                                           BRepExt::store(session(), wire.Wire()),
                                           0.3 * scale,
                                           BRepExt::OffsetGap::Round);
    EXPECT_NEAR(length(BRepExt::get(session(), made.resultId)) / scale, 20 + 0.6 * M_PI, 2e-6);
  }
}

TEST(BRepCurveExt, ProjectionDistinguishesMissingRaysFromAnEmptySection)
{
  const auto spline = interpolatedSpline({{-3, -1, 0}, {-1, 1, 0}, {1, -1, 0}, {3, 1, 0}});
  const auto source =
    BRepExt::store(session(),
                   BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(spline).Edge()).Wire());
  const auto      outside = BRepBuilderAPI_MakeFace(rectangle(4, 0, 4.5, .5)).Face();
  BRep_Builder    builder;
  TopoDS_Compound mixed;
  builder.MakeCompound(mixed);
  builder.Add(mixed, BRepPrimAPI_MakeSphere(5).Shape());
  builder.Add(mixed, outside);
  const std::pair<TopoDS_Shape, const char*> cases[] = {
    {mixed, "projection does not cover the source rays"},
    {outside, "no curves were produced"}};
  for (const auto& [target, message] : cases)
  {
    try
    {
      BRepExt::projectCurve(session(), source, BRepExt::store(session(), target), {0, 0, 1}, false);
      FAIL() << "Expected " << message;
    }
    catch (const BRepExt::Failure& e)
    {
      EXPECT_EQ(e.reason, BRepExt::no_solution);
      EXPECT_EQ(e.message, message);
    }
  }
}

TEST(BRepCurveExt, TrimmedPolylineKeepsItsLengthAndInsertsStationsAboutTheCorner)
{
  auto&      k    = session();
  const auto wire = polyline({{0, 0, 0}, {4, 0, 0}, {4, 8, 0}}, false);
  const auto id   = BRepExt::store(k, wire);
  const auto part = BRepExt::trimPath(k, id, .25, .75);
  EXPECT_NEAR(length(BRepExt::get(k, part.resultId)), 6., 1e-9);
  const auto corner = subShapesWhere(wire, TopAbs_VERTEX, [](const double* b) {
    return near(b[0], 4) && near(b[1], 0);
  });
  ASSERT_EQ(corner.size(), 1u);
  const auto  split = BRepExt::offsetVertex(k, id, BRepExt::store(k, corner.front()), 1., 1e-7);
  const auto& made  = BRepExt::get(k, split.resultId);
  EXPECT_NEAR(length(made), 12., 1e-9);
  for (const auto& point : {gp_Pnt(3, 0, 0), gp_Pnt(4, 1, 0)})
  {
    EXPECT_EQ(subShapesWhere(
                made,
                TopAbs_VERTEX,
                [&](const double* b) { return near(b[0], point.X()) && near(b[1], point.Y()); })
                .size(),
              1u);
  }
}

TEST(BRepCurveExt, TrimmedSplineStoresJustTheRetainedParameterInterval)
{
  auto&           k     = session();
  const auto      curve = interpolatedSpline({{0, 0, 0}, {2, 3, 1}, {5, -1, 2}, {8, 2, 0}});
  const double    lo = curve->FirstParameter(), span = curve->LastParameter() - lo;
  const double    first = lo + .2 * span, last = lo + .7 * span;
  const auto      edge = BRepBuilderAPI_MakeEdge(curve, first, last).Edge();
  const auto      wire = BRepBuilderAPI_MakeWire(edge).Wire();
  const auto      made = BRepExt::untrimCurve(k, BRepExt::store(k, wire));
  TopExp_Explorer it(BRepExt::get(k, made.resultId), TopAbs_EDGE);
  ASSERT_TRUE(it.More());
  double     a, b;
  const auto part = BRep_Tool::Curve(TopoDS::Edge(it.Current()), a, b);
  EXPECT_NEAR(part->FirstParameter(), first, 1e-12);
  EXPECT_NEAR(part->LastParameter(), last, 1e-12);
  for (double t : {first, .5 * (first + last), last})
    EXPECT_NEAR(part->Value(t).Distance(curve->Value(t)), 0., 1e-9);
}

TEST(BRepCurveExt, StraightSlotAndOrientedOffsetHaveTheirAnalyticLengths)
{
  auto&      k    = session();
  const auto wire = polyline({{0, 0, 0}, {5, 0, 0}}, false);
  const auto slot = BRepExt::slot(k, BRepExt::store(k, wire), 2., {0, 0, 1});
  EXPECT_NEAR(length(BRepExt::get(k, slot.resultId)), 10. + 2. * M_PI, 1e-7);
  const auto ring = BRepExt::store(k, rectangle(0, 0, 5, 3));
  const auto out  = BRepExt::offsetCurveOn(k, ring, 1., BRepExt::OffsetGap::Round, {0, 0, 1});
  EXPECT_NEAR(length(BRepExt::get(k, out.resultId)), 16. + 2. * M_PI, 1e-7);
  TopExp_Explorer segment(wire, TopAbs_EDGE);
  const auto      sample = BRepExt::curvature(k, BRepExt::store(k, segment.Current()), {.4});
  ASSERT_EQ(sample.size(), 9u);
  EXPECT_EQ(sample, (std::vector<double>{2, 0, 0, 1, 0, 0, 0, 0, 0}));
}

TEST(BRepCurveExt, VisibleProjectionKeepsOnlyTheNearBoxFace)
{
  auto&       k     = session();
  const auto  wire  = BRepExt::store(k, polyline({{1, 2, 7}, {4, 2, 7}}, false));
  const auto  box   = BRepExt::store(k, BRepPrimAPI_MakeBox(5, 4, 3).Shape());
  const auto  made  = BRepExt::projectCurveVisible(k, wire, box, {0, 0, -1}, false);
  const auto& shape = BRepExt::get(k, made.resultId);
  EXPECT_NEAR(length(shape), 3., 1e-8);
  EXPECT_EQ(
    edgesWhere(shape, [](const double* b) { return near(b[2], 3) && near(b[5], 3); }).size(),
    1u);
}
