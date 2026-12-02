// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

// Non-uniform scaling of BRepSurfaceExt on bodies with curved faces: the volume is multiplied by
// the product of the factors and the bounding box follows the factors exactly. Bridging and
// alignment of surfaces against the definition of G1: the normals of the two sides agree along the
// shared boundary, and the proofs of face separation against distances.

#include "BRepExtTest_Support.hxx"

#include <BRepToolsExt_Checks.hxx>
#include <BRepSurfaceExt_Tools.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <GeomAlgoExt_ParameterRectangle.hxx>

#include <BRepAdaptor_Curve.hxx>
#include <BRep_Tool.hxx>
#include <gp_Ax1.hxx>
#include <limits>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepLib.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepSurfaceExt_FaceSeparation.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopExp.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Plane.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>

#include <gp_Circ.hxx>
#include <BRepSurfaceExt_Polyspline.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <Geom2d_Circle.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_Ellipse.hxx>
#include <NCollection_HArray1.hxx>
#include <BRepSurfaceExt_DeformUvn.hxx>
#include <gp_Cylinder.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <gtest/gtest.h>
#include <algorithm>

using namespace BRepExtTest;

TEST(BRepSurfaceExt, ReplacingAPrismCapRetainsItsExactPlanarIntersectionCurves)
{
  constexpr int    du = 5, dv = 7;
  constexpr double width = 17., depth = 9.;
  gp_Trsf          pose;
  pose.SetRotation(gp_Ax1(gp_Pnt(), gp_Dir(-2, 3, 1)), .73);
  pose.SetTranslationPart(gp_Vec(41, -15, 7));
  BRepPrimAPI_MakeBox box(gp::XOY().Transformed(pose), width, depth, 14.);
  const auto          body = BRepExt::store(session(), box.Shape());
  const auto          face = BRepExt::store(session(), box.TopFace());
  for (bool rational : {false, true})
  {
    std::vector<double>
           net{du, dv, 2, 2, du + 1, dv + 1, 0, 1, du + 1, du + 1, 0, 1, dv + 1, dv + 1};
    double sum = 0.;
    for (int i = 0; i <= du; ++i)
      for (int j = 0; j <= dv; ++j)
      {
        const double z = 5. + 1.4 * std::sin(.93 * i) + std::cos(1.32 * j) + .022 * i * j;
        const auto   p = gp_Pnt(width * i / du, depth * j / dv, z).Transformed(pose);
        // Geometric-progressive Bernstein weights reparametrize each axis while
        // preserving the polynomial surface as a point set.
        const double w = rational ? std::pow(1.1, i) * std::pow(.85, j) : 1.;
        net.insert(net.end(), {p.X(), p.Y(), p.Z(), w});
        sum += z;
      }
    const auto result =
      BRepExt::replaceFaceSupport(session(), body, face, net, 1.e-6, {}, BRepExt::failureHashBound);
    const auto& made = BRepExt::get(session(), result.resultId);
    EXPECT_TRUE(BRepExt::invalidity(made).empty());
    // Integrating a tensor-product Bernstein graph averages the pole heights.
    GProp_GProps measured;
    BRepGProp::VolumePropertiesGK(made, measured, 1.e-11, false, true);
    EXPECT_NEAR(measured.Mass(), width * depth * sum / ((du + 1) * (dv + 1)), 1.e-5);
    std::vector<int> degrees;
    for (TopExp_Explorer f(made, TopAbs_FACE); f.More(); f.Next())
      if (BRepAdaptor_Surface(TopoDS::Face(f.Current())).GetType() == GeomAbs_BSplineSurface)
        for (TopExp_Explorer e(f.Current(), TopAbs_EDGE); e.More(); e.Next())
        {
          BRepAdaptor_Curve rim(TopoDS::Edge(e.Current()));
          ASSERT_TRUE(rim.GetType() == GeomAbs_BSplineCurve
                      || rim.GetType() == GeomAbs_BezierCurve);
          degrees.push_back(rim.Degree());
          EXPECT_EQ(rim.NbPoles(), rim.Degree() + 1);
        }
    std::sort(degrees.begin(), degrees.end());
    EXPECT_EQ(degrees, (std::vector<int>{du, du, dv, dv}));
  }
}

TEST(BRepSurfaceExt, ScaledBoxTopNetExtendsExactlyToItsFourEdges)
{
  BRepPrimAPI_MakeBox box(12., 8., 5.);
  // A bilinear top scaled by one half about (6, 4, 5).
  std::vector<double> net{1, 1, 2, 2, 2, 2, 0, 1, 2, 2, 0, 1, 2, 2};
  for (double x : {3., 9.})
    for (double y : {2., 6.})
      net.insert(net.end(), {x, y, 5., 1.});

  const auto result = BRepExt::replaceFaceSupport(session(),
                                                  BRepExt::store(session(), box.Shape()),
                                                  BRepExt::store(session(), box.TopFace()),
                                                  net,
                                                  1.e-6,
                                                  {},
                                                  BRepExt::failureHashBound);
  const auto tops   = facesWhere(BRepExt::get(session(), result.resultId),
                               [](const double* bounds) { return bounds[2] > 4.99; });
  ASSERT_EQ(tops.size(), 1u);
  double u0, u1, v0, v1;
  BRep_Tool::Surface(tops[0])->Bounds(u0, u1, v0, v1);
  EXPECT_TRUE(GeomAlgoExt::parameterRectangle(tops[0], u0, u1, v0, v1));
}

TEST(BRepSurfaceExt, CanReadThePolesOfAReplacedFaceWithNaturalSides)
{
  BRepPrimAPI_MakeBox box(12., 8., 5.);
  // The quadratic U coordinate runs at a different speed from the straight box edges.
  std::vector<double> net{2, 1, 2, 2, 3, 2, 2, 5, 3, 3, -3, 1, 2, 2};
  for (double x : {0., 4., 12.})
    for (double y : {0., 8.})
      net.insert(net.end(), {x, y, 5., 1.});
  const auto replaced = BRepExt::replaceFaceSupport(session(),
                                                    BRepExt::store(session(), box.Shape()),
                                                    BRepExt::store(session(), box.TopFace()),
                                                    net,
                                                    1.e-6,
                                                    {},
                                                    BRepExt::failureHashBound);
  const auto tops     = facesWhere(BRepExt::get(session(), replaced.resultId),
                               [](const double* bounds) { return bounds[2] > 4.99; });
  ASSERT_EQ(tops.size(), 1u);
  const auto poles = BRepExt::surfacePoles(session(), BRepExt::store(session(), tops.front()));
  ASSERT_GE(poles.size(), 2u);
  EXPECT_EQ(poles[0], 3.);
  EXPECT_EQ(poles[1], 2.);
}

// A pole on the boundary of a face is moved 1 mm away from the neighbour's plane, so the new
// support ends short of it. The neighbour keeps its plane and the new edge lies in it. The
// support reaches the plane along its boundary tangent, S(1,v) + t S_u(1,v).
// The expected edge points are from a reference export of the same edit.
TEST(BRepSurfaceExt, ReplacedSupportReachesItsNeighbourAlongTheBoundaryTangent)
{
  const auto pole = [](int i, int j) {
    return gp_Pnt(10. * i / 3, 10. * j / 3, i + (i == 1 && j == 2 ? 1.5 : 0.));
  };
  NCollection_Array2<gp_Pnt> poles(1, 4, 1, 4);
  std::vector<double>        net{3, 3, 2, 2, 4, 4, 0, 1, 4, 4, 0, 1, 4, 4};
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j)
    {
      const gp_Pnt p      = pole(i, j);
      poles(i + 1, j + 1) = p;
      net.insert(net.end(), {p.X() - (i == 3 && j == 1 ? 1. : 0.), p.Y(), p.Z(), 1.});
    }
  NCollection_Array1<double> knots(1, 2);
  knots(1) = 0.;
  knots(2) = 1.;
  NCollection_Array1<int> mults(1, 2);
  mults.Init(4);
  const auto wall = [](const gp_Pnt& p0, const gp_Pnt& p1, const gp_Pnt& p2, const gp_Pnt& p3) {
    return BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakePolygon(p0, p1, p2, p3, true).Wire()).Face();
  };
  const gp_Pnt          a(0, 0, 0), b(10, 0, 3), c(10, 10, 3), d(0, 10, 0);
  const gp_Pnt          a0(0, 0, -4), b0(10, 0, -4), c0(10, 10, -4), d0(0, 10, -4);
  BRepBuilderAPI_Sewing sew(1.e-7);
  sew.Add(
    BRepBuilderAPI_MakeFace(new Geom_BSplineSurface(poles, knots, knots, mults, mults, 3, 3), 1.e-7)
      .Face());
  for (const TopoDS_Face& face : {wall(a, b, b0, a0),
                                  wall(b, c, c0, b0),
                                  wall(c, d, d0, c0),
                                  wall(d, a, a0, d0),
                                  wall(a0, b0, c0, d0)})
    sew.Add(face);
  sew.Perform();
  ASSERT_EQ(sew.SewedShape().ShapeType(), TopAbs_SHELL);
  TopoDS_Solid solid = BRepBuilderAPI_MakeSolid(TopoDS::Shell(sew.SewedShape())).Solid();
  BRepLib::OrientClosedSolid(solid);
  ASSERT_TRUE(BRepExt::invalidity(solid).empty());
  TopoDS_Face edited;
  for (TopExp_Explorer f(solid, TopAbs_FACE); f.More(); f.Next())
    if (BRepAdaptor_Surface(TopoDS::Face(f.Current())).GetType() == GeomAbs_BSplineSurface)
      edited = TopoDS::Face(f.Current());
  ASSERT_FALSE(edited.IsNull());
  const auto          result = BRepExt::replaceFaceSupport(session(),
                                                  BRepExt::store(session(), solid),
                                                  BRepExt::store(session(), edited),
                                                  net,
                                                  1.e-6,
                                                           {},
                                                  BRepExt::failureHashBound);
  const TopoDS_Shape& made   = BRepExt::get(session(), result.resultId);
  EXPECT_TRUE(BRepExt::invalidity(made).empty());
  const auto sides = facesWhere(made, [](const double* box) { return box[0] > 10. - 1.e-3; });
  ASSERT_EQ(sides.size(), 1u);
  EXPECT_EQ(BRepAdaptor_Surface(sides[0]).GetType(), GeomAbs_Plane);
  const auto rims =
    edgesWhere(made, [](const double* box) { return box[0] > 10. - 1.e-3 && box[2] > 2.9; });
  ASSERT_EQ(rims.size(), 1u);
  const double measured[][2] = {{0.90424132, 3.07218981},
                                {1.24982476, 3.09424067},
                                {1.89579928, 3.12620378},
                                {2.49991035, 3.14489961},
                                {2.91373801, 3.15165210},
                                {4.02078056, 3.14859676},
                                {5.02117968, 3.12615323},
                                {6.25000143, 3.08589602},
                                {7.76119184, 3.03628135},
                                {9.11303234, 3.00649428}};
  for (const auto& yz : measured)
    EXPECT_LT(
      BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(10., yz[0], yz[1])), rims[0])
        .Value(),
      5.e-6)
      << "y = " << yz[0];
}

TEST(BRepSurfaceExt, RationalQuadraticSupportReachesThePlaneBeforeItsVBoundary)
{
  BRepPrimAPI_MakeBox box(12., 7., 8.);
  // An unclamped V start and unequal knot spans. Pull the middle pole of the
  // near edge into the box, leaving its two corners on the plane y = 0.
  std::vector<double> net{2, 2, 2, 4, 3, 4, 0, 1, 3, 3, -2, 1, 2, 5, 1, 2, 1, 3};
  const double        y[] = {0., 2., 5., 7.};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 4; ++j)
      net.insert(net.end(),
                 {6. * i,
                  y[j] + (i == 1 && j == 0 ? .8 : 0.),
                  j == 1 ? 9. + .25 * i : 8.,
                  i == 1 ? 1. + .18 * (j + 1) : 1.});

  const auto  wanted = BRepExt::splineFromData("test", net);
  const auto  result = BRepExt::replaceFaceSupport(session(),
                                                  BRepExt::store(session(), box.Shape()),
                                                  BRepExt::store(session(), box.TopFace()),
                                                  net,
                                                  1.e-6,
                                                   {},
                                                  BRepExt::failureHashBound);
  const auto& made   = BRepExt::get(session(), result.resultId);
  EXPECT_TRUE(BRepExt::invalidity(made).empty());
  const auto rims =
    edgesWhere(made, [](const double* bounds) { return bounds[4] < 1.e-3 && bounds[2] > 6.; });
  ASSERT_EQ(rims.size(), 1u);
  for (int i = 0; i < 19; ++i)
  {
    const double u = (i + .5) / 19;
    gp_Pnt       point;
    gp_Vec       du, dv;
    wanted->D1(u, 1., point, du, dv);
    const double t = -point.Y() / dv.Y();
    ASSERT_LT(t, 0.);
    const gp_Pnt onPlane = point.Translated(t * dv);
    EXPECT_LT(BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(onPlane), rims[0]).Value(),
              5.e-6)
      << "u = " << u;
  }
  const auto caps = facesWhere(made, [](const double* bounds) { return bounds[2] > 6.; });
  ASSERT_EQ(caps.size(), 1u);
  const auto support = BRep_Tool::Surface(caps[0]);
  for (double u : {.13, .57, .92})
    for (double v : {1., 1.4, 2., 3.8, 5.})
      EXPECT_LT(support->Value(u, v).Distance(wanted->Value(u, v)), 1.e-10);
}

// Scaling x, y, z by (fx, fy, fz) about a centre multiplies every volume by fx fy fz and every
// point of every face lands where the factors put it. A sphere becomes an ellipsoid of volume 4/3
// pi fx fy fz R^3, a cylinder an elliptic one: faces that are no longer analytic must still be
// valid.
TEST(BRepSurfaceExt, NonUniformScaleMultipliesVolumeByTheProductOfFactors)
{
  const double        R = 6;
  const BRepExt::Vec3 factors{2.0, 0.5, 3.0}, centre{1.0, -2.0, 4.0};
  const TopoDS_Shape  bodies[2] = {
    BRepPrimAPI_MakeSphere(gp_Pnt(1, -2, 4), R).Shape(),
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), R, 10).Shape()};
  for (const TopoDS_Shape& body : bodies)
  {
    const auto          result = BRepExt::scaleAxes(session(),
                                           BRepExt::store(session(), body),
                                           factors,
                                           centre,
                                                    {},
                                           BRepExt::failureHashBound);
    const TopoDS_Shape& made   = BRepExt::get(session(), result.resultId);
    EXPECT_TRUE(BRepExt::invalidity(made).empty());
    EXPECT_NEAR(volume(made),
                volume(body) * factors.x * factors.y * factors.z,
                1e-8 * volume(body) * 3);
    // Every point of the result, mapped back by the inverse of the scaling, lies on the original
    // body's skin: the faces were scaled, not approximated.
    TopoDS_Compound skin;
    BRep_Builder    builder;
    builder.MakeCompound(skin);
    for (TopExp_Explorer f(body, TopAbs_FACE); f.More(); f.Next())
      builder.Add(skin, f.Current());
    double worst = 0;
    for (TopExp_Explorer f(made, TopAbs_FACE); f.More(); f.Next())
    {
      const TopoDS_Face face = TopoDS::Face(f.Current());
      double            u0, u1, v0, v1;
      BRepTools::UVBounds(face, u0, u1, v0, v1);
      const BRepAdaptor_Surface surface(face);
      for (int i = 1; i < 12; ++i)
        for (int j = 1; j < 12; ++j)
        {
          const double u = u0 + (u1 - u0) * i / 12, v = v0 + (v1 - v0) * j / 12;
          if (BRepClass_FaceClassifier(face, gp_Pnt2d(u, v), 1e-7).State() != TopAbs_IN)
            continue;
          const gp_Pnt                     p = surface.Value(u, v);
          const gp_Pnt                     original(centre.x + (p.X() - centre.x) / factors.x,
                                centre.y + (p.Y() - centre.y) / factors.y,
                                centre.z + (p.Z() - centre.z) / factors.z);
          const BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(original).Vertex(), skin);
          ASSERT_TRUE(d.IsDone());
          worst = std::max(worst, d.Value());
        }
    }
    EXPECT_LE(worst, 1e-7);
  }
}

namespace
{

TopoDS_Face planeFace(const gp_Pnt& origin,
                      const gp_Dir& normal,
                      const gp_Dir& xDirection,
                      double        u0,
                      double        u1,
                      double        v0,
                      double        v1)
{
  return BRepBuilderAPI_MakeFace(new Geom_Plane(gp_Ax3(origin, normal, xDirection)),
                                 u0,
                                 u1,
                                 v0,
                                 v1,
                                 1e-7)
    .Face();
}

//! The unit normal of the face at its parameter (u, v), with the face's own orientation ignored.
gp_Vec normalAt(const TopoDS_Face& face, double u, double v)
{
  BRepAdaptor_Surface surface(face);
  gp_Pnt              p;
  gp_Vec              du, dv;
  surface.D1(u, v, p, du, dv);
  return du.Crossed(dv).Normalized();
}

} // namespace

// A G1 bridge between the edge of a floor and the edge of a wall, both along y: the floor z = 0
// ends at x = 10, the wall x = 16 begins at z = 3 and rises. The bridge must start on the floor's
// edge with the floor's normal (0, 0, 1) and arrive on the wall's edge with the wall's normal
// (1, 0, 0), up to sign, and stay inside the box between the two edges, which holds for a Hermite
// blend because its control polygon does. A bridge that is only G0 meets both edges but not these
// normals; the tangent of a wrong end shows as an angle of order one.
TEST(BRepSurfaceExt, G1BridgeBetweenFloorAndWallHasTheNormalsOfBothAtTheirEdges)
{
  const TopoDS_Face floor =
    planeFace(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0), 0, 10, 0, 6);
  const TopoDS_Face wall =
    planeFace(gp_Pnt(16, 0, 3), gp_Dir(1, 0, 0), gp_Dir(0, 1, 0), 0, 6, 0, 10);
  const auto floorEdge =
    edgesWhere(floor, [](const double* l) { return near(l[0], 10) && near(l[3], 10); });
  const auto wallEdge =
    edgesWhere(wall, [](const double* l) { return near(l[2], 3) && near(l[5], 3); });
  ASSERT_EQ(floorEdge.size(), 1u);
  ASSERT_EQ(wallEdge.size(), 1u);
  const auto          result = BRepExt::bridgeSurface(session(),
                                             BRepExt::store(session(), floorEdge[0]),
                                             BRepExt::store(session(), floor),
                                             BRepExt::store(session(), wallEdge[0]),
                                             BRepExt::store(session(), wall),
                                             1,
                                             1,
                                             1.0,
                                             1.0,
                                             1e-7,
                                             BRepExt::BridgeShape::Smooth);
  const TopoDS_Shape& made   = BRepExt::get(session(), result.resultId);
  TopExp_Explorer     it(made, TopAbs_FACE);
  ASSERT_TRUE(it.More());
  const TopoDS_Face   bridge = TopoDS::Face(it.Current());
  BRepAdaptor_Surface surface(bridge);
  const double        u0 = surface.FirstUParameter(), u1 = surface.LastUParameter(),
               v0 = surface.FirstVParameter(), v1 = surface.LastVParameter();
  // The blend runs along u or v; find the direction in which it reaches the wall by its ends.
  const bool alongU = surface.Value(u0, 0.5 * (v0 + v1)).Distance(gp_Pnt(10, 3, 0)) < 1e-6
                      || surface.Value(u1, 0.5 * (v0 + v1)).Distance(gp_Pnt(10, 3, 0)) < 1e-6;
  const auto at = [&](double t, double s) {
    return alongU ? surface.Value(u0 + (u1 - u0) * t, v0 + (v1 - v0) * s)
                  : surface.Value(u0 + (u1 - u0) * s, v0 + (v1 - v0) * t);
  };
  const auto normal = [&](double t, double s) {
    return alongU ? normalAt(bridge, u0 + (u1 - u0) * t, v0 + (v1 - v0) * s)
                  : normalAt(bridge, u0 + (u1 - u0) * s, v0 + (v1 - v0) * t);
  };
  for (const double s : {0.0, 0.25, 0.5, 1.0})
  {
    const bool startsOnFloor = at(0, s).Distance(gp_Pnt(10, 6 * s, 0)) < 1e-6
                               || at(0, s).Distance(gp_Pnt(10, 6 * (1 - s), 0)) < 1e-6;
    const gp_Pnt start  = startsOnFloor ? at(0, s) : at(1, s),
                 end    = startsOnFloor ? at(1, s) : at(0, s);
    const gp_Vec nStart = normal(startsOnFloor ? 0 : 1, s), nEnd = normal(startsOnFloor ? 1 : 0, s);
    EXPECT_NEAR(start.Z(), 0, 1e-6);
    EXPECT_NEAR(start.X(), 10, 1e-6);
    EXPECT_NEAR(end.X(), 16, 1e-6);
    EXPECT_NEAR(end.Z(), 3, 1e-6);
    EXPECT_NEAR(std::abs(nStart.Z()), 1, 1e-7);
    EXPECT_NEAR(std::abs(nEnd.X()), 1, 1e-7);
  }
  for (const double t : {0.1, 0.4, 0.7})
  {
    const gp_Pnt p = at(t, 0.5);
    EXPECT_GE(p.X(), 10 - 1e-9);
    EXPECT_LE(p.X(), 16 + 1e-9);
    EXPECT_GE(p.Z(), -1e-9);
    EXPECT_LE(p.Z(), 3 + 1e-9);
  }
}

// A chamfer-shaped bridge (shape 1) is the ruled strip between the two edges: here between
// (10, y, 0) and (16, y, 3) for y in 0..6, a plane of area 6 sqrt(36 + 9).
TEST(BRepSurfaceExt, ChamferBridgeIsTheRuledStripBetweenTheEdges)
{
  const TopoDS_Face floor =
    planeFace(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0), 0, 10, 0, 6);
  const TopoDS_Face wall =
    planeFace(gp_Pnt(16, 0, 3), gp_Dir(1, 0, 0), gp_Dir(0, 1, 0), 0, 6, 0, 10);
  const auto floorEdge =
    edgesWhere(floor, [](const double* l) { return near(l[0], 10) && near(l[3], 10); });
  const auto wallEdge =
    edgesWhere(wall, [](const double* l) { return near(l[2], 3) && near(l[5], 3); });
  const auto          result = BRepExt::bridgeSurface(session(),
                                             BRepExt::store(session(), floorEdge[0]),
                                             BRepExt::store(session(), floor),
                                             BRepExt::store(session(), wallEdge[0]),
                                             BRepExt::store(session(), wall),
                                             1,
                                             1,
                                             1.0,
                                             1.0,
                                             1e-7,
                                             BRepExt::BridgeShape::Chamfer);
  const TopoDS_Shape& made   = BRepExt::get(session(), result.resultId);
  EXPECT_NEAR(area(made), 6 * std::sqrt(45.0), 1e-6 * 6 * std::sqrt(45.0));
}

namespace
{
// A raked Bezier dome whose rim is a circle in its parameters, so that the rim crosses the
// parameter lines and the dome's curvature along it changes all the way, and below it a flat
// sole. `ripple` lifts the rim's curve off the dome by that much, twenty-four waves along the
// quarter from parameter 0, as the edge of a fitted face lies off its surface within the
// tolerance.
struct DomeAndSole
{
  TopoDS_Face dome, sole;
  TopoDS_Edge rim, foot;
};

DomeAndSole domeAndSole(double ripple)
{
  const double               bump[4] = {0, 1, 1, 0};
  NCollection_Array2<gp_Pnt> poles(1, 4, 1, 4);
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j)
      poles.SetValue(i + 1,
                     j + 1,
                     gp_Pnt(20 * i - 30, 12 * j - 18, 5 + 2 * i + 12 * bump[i] * bump[j]));
  const Handle(Geom_Surface)  top = new Geom_BezierSurface(poles);
  const Handle(Geom2d_Circle) circle =
    new Geom2d_Circle(gp_Ax2d(gp_Pnt2d(0.5, 0.5), gp::DX2d()), 0.4);
  const Handle(Geom_Ellipse) ellipse = new Geom_Ellipse(gp::XOY(), 28, 18);
  BRepBuilderAPI_MakeWire    rimWire;
  for (int k = 0; k < 4; ++k)
    rimWire.Add(BRepBuilderAPI_MakeEdge(circle, top, k * M_PI / 2, (k + 1) * M_PI / 2));
  DomeAndSole made;
  made.dome = BRepBuilderAPI_MakeFace(top, rimWire.Wire());
  BRepLib::BuildCurves3d(made.dome);
  made.rim  = TopoDS::Edge(TopExp_Explorer(made.dome, TopAbs_EDGE).Current());
  made.foot = BRepBuilderAPI_MakeEdge(ellipse, 0, M_PI / 2);
  made.sole = BRepBuilderAPI_MakeFace(
    BRepBuilderAPI_MakeWire(made.foot,
                            BRepBuilderAPI_MakeEdge(ellipse->Value(M_PI / 2), gp::Origin()),
                            BRepBuilderAPI_MakeEdge(gp::Origin(), ellipse->Value(0)))
      .Wire());
  if (ripple > 0)
  {
    const int                           sites      = 385;
    Handle(NCollection_HArray1<gp_Pnt>) points     = new NCollection_HArray1<gp_Pnt>(1, sites);
    Handle(NCollection_HArray1<double>) parameters = new NCollection_HArray1<double>(1, sites);
    for (int i = 1; i <= sites; ++i)
    {
      const double   t  = M_PI / 2 * (i - 1) / (sites - 1);
      const gp_Pnt2d uv = circle->Value(t);
      gp_Pnt         p;
      gp_Vec         du, dv;
      top->D1(uv.X(), uv.Y(), p, du, dv);
      points->SetValue(i, p.Translated(du.Crossed(dv).Normalized() * (ripple * std::sin(96 * t))));
      parameters->SetValue(i, t);
    }
    GeomAPI_Interpolate curve(points, parameters, false, 1e-10);
    curve.Perform();
    BRep_Builder().UpdateEdge(made.rim, curve.Curve(), 2 * ripple);
  }
  return made;
}

uint32_t bridgeToSole(const DomeAndSole& on)
{
  return BRepExt::bridgeSurface(session(),
                                BRepExt::store(session(), on.rim),
                                BRepExt::store(session(), on.dome),
                                BRepExt::store(session(), on.foot),
                                BRepExt::store(session(), on.sole),
                                2,
                                0,
                                1.0,
                                1.0,
                                1e-3)
    .resultId;
}

// How a surface bends at (u, v), from its derivatives there: its point and normal, the normal
// curvature II(d, d) / I(d, d) along a direction of space, and the larger principal curvature
// |H| + sqrt(H^2 - K).
struct Bend
{
  gp_Pnt p;
  gp_Vec su, sv, suu, svv, suv, n;

  Bend(const Handle(Geom_Surface)& surface, double u, double v)
  {
    surface->D2(u, v, p, su, sv, suu, svv, suv);
    n = su.Crossed(sv).Normalized();
  }

  double along(const gp_Vec& d) const
  {
    const double E = su.Dot(su), F = su.Dot(sv), G = sv.Dot(sv), det = E * G - F * F,
                 a = (G * d.Dot(su) - F * d.Dot(sv)) / det,
                 b = (E * d.Dot(sv) - F * d.Dot(su)) / det;
    return n.Dot(suu * (a * a) + suv * (2 * a * b) + svv * (b * b))
           / (a * a * E + 2 * a * b * F + b * b * G);
  }

  double largest() const
  {
    const double E = su.Dot(su), F = su.Dot(sv), G = sv.Dot(sv), det = E * G - F * F,
                 L = n.Dot(suu), M = n.Dot(suv), N = n.Dot(svv),
                 H = (E * N - 2 * F * M + G * L) / (2 * det), K = (L * N - M * M) / det;
    return std::abs(H) + std::sqrt(std::max(0.0, H * H - K));
  }
};
} // namespace

// A G2 bridge from a quarter of the dome's rim down to the sole bends as the dome does all along
// the rim, its two ends included: along the rim, across it and between the two, within the
// twentieth of the larger principal curvature that the operation holds itself to. The rows of the
// bridge are interpolated through sections along the rim, and with the sections that sufficed for
// the position the rim's own curvature at its ends came out a seventeenth short, which was
// refused where sections twice as dense deliver.
TEST(BRepSurfaceExt, G2BridgeBendsAsACurvedDomeDoesToTheEndsOfItsRim)
{
  const DomeAndSole on = domeAndSole(0);
  const TopoDS_Face bridge =
    TopoDS::Face(TopExp_Explorer(BRepExt::get(session(), bridgeToSole(on)), TopAbs_FACE).Current());
  const Handle(Geom_Surface) made = BRep_Tool::Surface(bridge), dome = BRep_Tool::Surface(on.dome);
  double                     first, last, u0, u1, v0, v1;
  const Handle(Geom2d_Curve) onDome = BRep_Tool::CurveOnSurface(on.rim, on.dome, first, last);
  made->Bounds(u0, u1, v0, v1);
  // The bridge starts on the rim along one of its four parameter lines.
  const gp_Pnt2d start = onDome->Value(first), end = onDome->Value(last);
  const gp_Pnt   from = dome->Value(start.X(), start.Y()), to = dome->Value(end.X(), end.Y());
  gp_Pnt2d       a, b;
  bool           found = false;
  for (const auto& [p, q] : {std::pair(gp_Pnt2d(u0, v0), gp_Pnt2d(u1, v0)),
                             std::pair(gp_Pnt2d(u0, v1), gp_Pnt2d(u1, v1)),
                             std::pair(gp_Pnt2d(u0, v0), gp_Pnt2d(u0, v1)),
                             std::pair(gp_Pnt2d(u1, v0), gp_Pnt2d(u1, v1))})
    for (const auto& [x, y] : {std::pair(p, q), std::pair(q, p)})
      if (made->Value(x.X(), x.Y()).Distance(from) < 1e-3
          && made->Value(y.X(), y.Y()).Distance(to) < 1e-3)
      {
        a     = x;
        b     = y;
        found = true;
      }
  ASSERT_TRUE(found);
  for (int i = 0; i <= 16; ++i)
  {
    const double   f  = i / 16.0;
    const gp_Pnt2d uv = onDome->Value(first + f * (last - first)),
                   st(a.X() + f * (b.X() - a.X()), a.Y() + f * (b.Y() - a.Y()));
    const Bend     theirs(dome, uv.X(), uv.Y()), mine(made, st.X(), st.Y());
    EXPECT_LT(mine.p.Distance(theirs.p), 1e-3) << f;
    const double same = mine.n.Dot(theirs.n);
    EXPECT_GT(std::abs(same), std::cos(0.1 * M_PI / 180)) << f;
    gp_Pnt2d on2d;
    gp_Vec2d d;
    onDome->D1(first + f * (last - first), on2d, d);
    const gp_Vec along  = (theirs.su * d.X() + theirs.sv * d.Y()).Normalized(),
                 across = theirs.n.Crossed(along);
    for (const gp_Vec& direction : {along, across, along + across})
      EXPECT_NEAR(std::copysign(1.0, same) * mine.along(direction),
                  theirs.along(direction),
                  0.05 * std::max(theirs.largest(), mine.largest()))
        << f;
  }
}

// The same rim with its curve rippling 0.0001 off the dome, within the tolerance of 0.001: the
// ripple bends by up to 0.0001 * 96^2 / (length per parameter)^2, a few thousandths, where the
// dome along its rim does not. A surface through that curve with the dome's tangent plane bends
// along it as the curve does, so none has the dome's curvature there. The refusal is right, and
// says where it is worst and that the support and its own edge disagree.
TEST(BRepSurfaceExt, G2BridgeOntoARimThatRipplesOffItsSupportIsRefusedNamingThePlace)
{
  try
  {
    bridgeToSole(domeAndSole(1e-4));
    FAIL() << "delivered";
  }
  catch (const BRepExt::Failure& refused)
  {
    EXPECT_STREQ(refused.reason.c_str(), BRepExt::no_solution);
    for (const char* part : {"the curvature misses most at",
                             "where the support bends by",
                             "no surface through this edge",
                             "fit the support closer to its edge"})
      EXPECT_NE(refused.message.find(part), std::string::npos) << refused.what();
  }
}

// Aligning a tilted patch to the floor along their shared edge makes the patch tangent to the
// floor there. The patch is a bicubic B-spline over x in 10..16, y in 0..6 whose height grows like
// 0.5 i + 0.1 i j along x, so it meets the floor z = 0 at an angle at x = 10 (normal tilted by
// atan 0.5). After a G1 alignment the normals along the edge are (0, 0, 1) to 1e-9 and the edge
// itself has not moved: alignment must change the second row of poles only.
TEST(BRepSurfaceExt, G1AlignmentMakesAPatchTangentToTheFloorAndKeepsTheEdge)
{
  NCollection_Array2<gp_Pnt> poles(1, 4, 1, 4);
  for (int i = 1; i <= 4; ++i)
    for (int j = 1; j <= 4; ++j)
      poles(i, j) =
        gp_Pnt(10 + 2.0 * (i - 1), 2.0 * (j - 1), 0.5 * (i - 1) + 0.1 * (i - 1) * (j - 1));
  NCollection_Array1<double> knots(1, 2);
  NCollection_Array1<int>    mult(1, 2);
  knots(1) = 0;
  knots(2) = 1;
  mult(1)  = 4;
  mult(2)  = 4;
  const TopoDS_Face patch =
    BRepBuilderAPI_MakeFace(new Geom_BSplineSurface(poles, knots, knots, mult, mult, 3, 3), 1e-7)
      .Face();
  const TopoDS_Face floor =
    planeFace(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0), 0, 10, 0, 6);
  const auto patchEdge =
    edgesWhere(patch, [](const double* l) { return near(l[0], 10) && near(l[3], 10); });
  const auto floorEdge =
    edgesWhere(floor, [](const double* l) { return near(l[0], 10) && near(l[3], 10); });
  ASSERT_EQ(patchEdge.size(), 1u);
  ASSERT_EQ(floorEdge.size(), 1u);
  const auto          result = BRepExt::alignSurface(session(),
                                            BRepExt::store(session(), patch),
                                            BRepExt::store(session(), patchEdge[0]),
                                            BRepExt::store(session(), floorEdge[0]),
                                            BRepExt::store(session(), floor),
                                            1,
                                            1e-7,
                                            0,
                                            0,
                                            0,
                                            0,
                                            0,
                                            false,
                                            0,
                                            1,
                                            false,
                                            0,
                                            0);
  const TopoDS_Shape& made   = BRepExt::get(session(), result.resultId);
  TopExp_Explorer     it(made, TopAbs_FACE);
  ASSERT_TRUE(it.More());
  const TopoDS_Face   aligned = TopoDS::Face(it.Current());
  BRepAdaptor_Surface surface(aligned);
  for (const double t : {0.0, 0.3, 0.6, 1.0})
  {
    // The edge at x = 10 is u = 0 (or u = 1 if the face was turned); find it by position.
    const double u0 = surface.FirstUParameter(), u1 = surface.LastUParameter(),
                 v0 = surface.FirstVParameter(), v1 = surface.LastVParameter();
    const bool uEdge = std::abs(surface.Value(u0, v0).X() - 10) < 1e-6
                       && std::abs(surface.Value(u0, v1).X() - 10) < 1e-6;
    const double u = uEdge ? u0 : u0 + (u1 - u0) * t, v = uEdge ? v0 + (v1 - v0) * t : v0;
    const gp_Pnt p = surface.Value(u, v);
    EXPECT_NEAR(p.X(), 10, 1e-9);
    EXPECT_NEAR(p.Z(), 0, 1e-9);
    EXPECT_NEAR(std::abs(normalAt(aligned, u, v).Z()), 1, 1e-9);
  }
}

// Two edges that meet, a line of length 10 along x and a quarter arc of radius 5 in the plane x = 0
// from the same point, are completed to a four-sided surface by translating each along the other.
// That surface is the cylinder patch swept by the arc along the line: its area is 10 times the
// arc's length 5 pi / 2, that is 25 pi, and every point is at
// distance 5 from the axis parallel to x through (0, 0, 5). A completion that closes the wrong
// corner, or a surface that bulges between the boundaries, changes the area or the radius.
TEST(BRepSurfaceExt, SquareSurfaceOfALineAndAnArcIsTheCylinderPatchTheyBound)
{
  const double  r = 5, tolerance = 1e-4;
  const gp_Ax2  frame(gp_Pnt(0, 0, r), gp_Dir(1, 0, 0), gp_Dir(0, 1, 0));
  const gp_Circ circle(frame, r);
  // From the lowest point (0, 0, 0) a quarter turn to (0, r, r).
  const TopoDS_Edge arc =
    BRepBuilderAPI_MakeEdge(
      GC_MakeArcOfCircle(circle, gp_Pnt(0, 0, 0), gp_Pnt(0, r, r), true).Value())
      .Edge();
  const TopoDS_Edge line = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0)).Edge();
  const auto        result =
    BRepExt::squareSurface(session(),
                           {BRepExt::store(session(), line), BRepExt::store(session(), arc)},
                           {0, 0},
                           {0, 0},
                           3,
                           5,
                           1,
                           2,
                           tolerance);
  const TopoDS_Shape& made = BRepExt::get(session(), result.resultId);
  EXPECT_NEAR(area(made), 25 * M_PI, 1e-3 * 25 * M_PI);
  double worst = 0;
  for (TopExp_Explorer it(made, TopAbs_FACE); it.More(); it.Next())
  {
    BRepAdaptor_Surface surface(TopoDS::Face(it.Current()));
    for (int i = 0; i <= 8; ++i)
      for (int j = 0; j <= 8; ++j)
      {
        const gp_Pnt p =
          surface.Value(surface.FirstUParameter()
                          + (surface.LastUParameter() - surface.FirstUParameter()) * i / 8,
                        surface.FirstVParameter()
                          + (surface.LastVParameter() - surface.FirstVParameter()) * j / 8);
        worst = std::max(worst, std::abs(std::hypot(p.Y(), p.Z() - r) - r));
      }
  }
  EXPECT_LT(worst, tolerance) << "radial error " << worst;
}

namespace
{

//! A bicubic B-spline face of 4 x 4 spans over a square of side `side`, its height a smooth wave
//! of amplitude `wave`, placed by `placement`.
TopoDS_Face waveFace(double side, double wave, const gp_Trsf& placement)
{
  const int                  spans = 4, count = spans + 3;
  NCollection_Array2<gp_Pnt> poles(1, count, 1, count);
  for (int i = 1; i <= count; ++i)
    for (int j = 1; j <= count; ++j)
      poles(i, j) = gp_Pnt(side * (i - 1) / (count - 1),
                           side * (j - 1) / (count - 1),
                           wave * std::sin(1.3 * i) * std::cos(0.9 * j));
  NCollection_Array1<double> knots(1, spans + 1);
  NCollection_Array1<int>    mult(1, spans + 1);
  for (int k = 1; k <= spans + 1; ++k)
  {
    knots(k) = double(k - 1) / spans;
    mult(k)  = (k == 1 || k == spans + 1) ? 4 : 1;
  }
  Handle(Geom_BSplineSurface) surface =
    new Geom_BSplineSurface(poles, knots, knots, mult, mult, 3, 3);
  surface->Transform(placement);
  return BRepBuilderAPI_MakeFace(surface, 1e-7).Face();
}

} // namespace

// The face separation pre-pass must never prove two faces clear of each other that are not: a
// pair it reports as proven has a positive minimum distance, measured by BRepExtrema. Two wavy
// 10 x 10 patches are put in 40 poses (a grid of offsets in x, z and a tilt) from far apart
// through touching to crossing; every pair declared proven is checked against the distance, and
// the poses include both proven and unproven pairs, so that neither "proves everything" nor
// "proves nothing" passes.
TEST(BRepSurfaceExt, SeparationNeverProvesFacesThatTouchOrCross)
{
  const TopoDS_Face base   = waveFace(10, 1.5, gp_Trsf());
  int               proven = 0, unproven = 0;
  for (int pose = 0; pose < 40; ++pose)
  {
    gp_Trsf tilt, shift;
    tilt.SetRotation(gp_Ax1(gp_Pnt(5, 5, 0), gp_Dir(1, 0.3, 0)), 0.15 * (pose % 5));
    shift.SetTranslation(gp_Vec(2.5 * (pose % 8) - 5, 0.7 * (pose % 3), 0.9 * (pose / 8) - 1.8));
    const TopoDS_Face other = waveFace(10, 1.5, shift * tilt);
    BRep_Builder      builder;
    TopoDS_Compound   both;
    builder.MakeCompound(both);
    builder.Add(both, base);
    builder.Add(both, other);
    BRepExt::SeparationCount count;
    BRepExt::unprovenParts(both, &count);
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> faces;
    TopExp::MapShapes(both, TopAbs_FACE, faces);
    ASSERT_EQ(faces.Extent(), 2);
    bool crossProven = false;
    for (const auto& pair : count.provenPairs)
      crossProven = crossProven || pair[0] != pair[1];
    if (crossProven)
    {
      ++proven;
      BRepExtrema_DistShapeShape distance(base, other);
      ASSERT_TRUE(distance.IsDone());
      EXPECT_GT(distance.Value(), 1e-9)
        << "pose " << pose << " proven but at distance " << distance.Value();
    }
    else
      ++unproven;
  }
  EXPECT_GT(proven, 0);
  EXPECT_GT(unproven, 0);
}

// A non-planar quintic/cubic net beside a plane. Only the first continuity rows
// and one extra row may move; compare its regularisation path at several poses/scales.
TEST(BRepSurfaceExt, AlignmentPolePriorPreservesTheInputWithoutRelaxingTheSeam)
{
  for (const double scale : {0.01, 1.0, 100.0})
    for (const bool posed : {false, true})
      for (const int order : {1, 2})
      {
        gp_Trsf pose;
        if (posed)
        {
          pose.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(1, 2, 3)), 0.7);
          pose.SetTranslationPart(gp_Vec(7 * scale, -3 * scale, 5 * scale));
        }
        const auto point = [&](double x, double y, double z) {
          return gp_Pnt(scale * x, scale * y, scale * z).Transformed(pose);
        };
        NCollection_Array2<gp_Pnt> poles(1, 6, 1, 4);
        for (int i = 1; i <= 6; ++i)
          for (int j = 1; j <= 4; ++j)
            poles(i, j) =
              point(10 + 2 * (i - 1),
                    2 * (j - 1),
                    0.3 * (i - 1) + 0.04 * (i - 1) * (i - 1) + 0.02 * (i - 1) * (j - 1));
        NCollection_Array1<double> knots(1, 2);
        NCollection_Array1<int>    mu(1, 2), mv(1, 2);
        knots(1) = 0;
        knots(2) = 1;
        mu(1) = mu(2) = 6;
        mv(1) = mv(2) = 4;
        const occ::handle<Geom_BSplineSurface> input =
          new Geom_BSplineSurface(poles, knots, knots, mu, mv, 5, 3);
        const TopoDS_Face patch  = BRepBuilderAPI_MakeFace(input, 1e-8 * scale).Face();
        const gp_Dir      normal = gp_Dir(0, 0, 1).Transformed(pose);
        const TopoDS_Face floor  = planeFace(point(0, 0, 0),
                                            normal,
                                            gp_Dir(1, 0, 0).Transformed(pose),
                                            0,
                                            10 * scale,
                                            0,
                                            6 * scale);
        const auto        seam   = [&](const TopoDS_Face& face) {
          for (TopExp_Explorer it(face, TopAbs_EDGE); it.More(); it.Next())
          {
            BRepAdaptor_Curve c(TopoDS::Edge(it.Current()));
            const gp_Pnt      mid = c.Value((c.FirstParameter() + c.LastParameter()) / 2);
            if (mid.Distance(point(10, 3, 0)) < 1e-6 * scale)
              return TopoDS::Edge(it.Current());
          }
          return TopoDS_Edge();
        };
        const auto faceId    = BRepExt::store(session(), patch),
                   edgeId    = BRepExt::store(session(), seam(patch)),
                   refId     = BRepExt::store(session(), seam(floor)),
                   supportId = BRepExt::store(session(), floor);
        const auto run       = [&](int extra, double w) {
          const auto result = BRepExt::alignSurface(session(),
                                                    faceId,
                                                    edgeId,
                                                    refId,
                                                    supportId,
                                                    order,
                                                    1e-7 * scale,
                                                    extra,
                                                    0,
                                                    0,
                                                    0,
                                                    0,
                                                    false,
                                                    0,
                                                    1,
                                                    false,
                                                    0,
                                                    0,
                                                    w);
          const auto face   = TopoDS::Face(BRepExt::get(session(), result.resultId));
          EXPECT_TRUE(BRepExt::invalidity(face).empty());
          return occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(face));
        };
        const auto baseline = run(0, 0), inert = run(0, 1);
        for (int i = 1; i <= 6; ++i)
          for (int j = 1; j <= 4; ++j)
            EXPECT_TRUE(baseline->Pole(i, j).IsEqual(inert->Pole(i, j), 0));
        double previous = std::numeric_limits<double>::infinity();
        double first = 0, last = 0;
        for (const double w : {0.0, 0.1, 0.5, 1.0})
        {
          const auto made     = run(1, w);
          double     movement = 0;
          for (int i = 1; i <= 6; ++i)
            for (int j = 1; j <= 4; ++j)
            {
              movement += made->Pole(i, j).SquareDistance(poles(i, j));
              EXPECT_TRUE(input->Pole(i, j).IsEqual(poles(i, j), 0));
              if (i > order + 2)
              {
                EXPECT_TRUE(made->Pole(i, j).IsEqual(poles(i, j), 0));
              }
            }
          EXPECT_LE(movement, previous + 1e-9 * scale * scale);
          previous = movement;
          if (w == 0)
            first = movement;
          last = movement;
          for (int j = 0; j <= 32; ++j)
          {
            gp_Pnt p;
            gp_Vec du, dv, duu, dvv, duv;
            made->D2(0, j / 32.0, p, du, dv, duu, dvv, duv);
            EXPECT_LT(std::abs(gp_Vec(point(0, 0, 0), p).Dot(gp_Vec(normal))), 1e-6 * scale);
            EXPECT_LT(du.Crossed(dv).Normalized().Crossed(gp_Vec(normal)).Magnitude(), 1e-6);
            if (order == 2)
            {
              EXPECT_LT(std::abs(duu.Dot(gp_Vec(normal))), 1e-5 * scale);
            }
          }
        }
        EXPECT_LT(last, first * 0.999);
        EXPECT_THROW(run(1, -0.1), BRepExt::Failure);
        EXPECT_THROW(run(1, std::numeric_limits<double>::quiet_NaN()), BRepExt::Failure);
        for (int i = 1; i <= 6; ++i)
          for (int j = 1; j <= 4; ++j)
            EXPECT_TRUE(input->Pole(i, j).IsEqual(poles(i, j), 0));
      }
}

namespace
{
struct CollinearPair
{
  TopoDS_Face moving, reference;
  TopoDS_Edge movingEdge, referenceEdge;
};

CollinearPair collinearPair(double scale,
                            bool   posed,
                            int    degree,
                            bool   rational,
                            bool   folded = false)
{
  gp_Trsf pose;
  if (posed)
  {
    pose.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(1, 2, 3)), 0.7);
    pose.SetTranslationPart(gp_Vec(2 * scale, -3 * scale, 4 * scale));
  }
  const auto make = [&](bool moving) {
    const int                  count = degree == 1 ? 2 : 4;
    NCollection_Array2<gp_Pnt> poles(1, count, 1, count);
    NCollection_Array2<double> weights(1, count, 1, count);
    NCollection_Array1<double> knots(1, 2);
    NCollection_Array1<int>    mult(1, 2);
    knots(1) = 0;
    knots(2) = 1;
    mult(1) = mult(2) = count;
    for (int i = 1; i <= count; ++i)
      for (int j = 1; j <= count; ++j)
      {
        const double x = (moving && !folded ? 1 : -1) * (i - 1.0);
        poles(i, j) =
          gp_Pnt(
            scale * x,
            scale * (j - 1),
            scale * (degree == 1 ? 0 : 0.1 * (j - 1) * (j - 1) + (moving && !folded ? 0.2 * x : 0)))
            .Transformed(pose);
        weights(i, j) = rational ? 1 + (moving ? 0.11 : 0.07) * j : 1;
      }
    occ::handle<Geom_BSplineSurface> s =
      new Geom_BSplineSurface(poles, weights, knots, knots, mult, mult, count - 1, count - 1);
    s->IncreaseDegree(degree, !moving && degree == 6 ? 9 : degree);
    if (degree > 1)
    {
      if (moving)
        s->InsertVKnot(0.37, 1, 1e-12);
      else
        s->InsertVKnot(0.61, 2, 1e-12);
    }
    if (posed)
      s->UReverse();
    if (!moving && posed)
      s->VReverse();
    if (degree == 9)
      s->ExchangeUV();
    auto face = BRepBuilderAPI_MakeFace(s, 1e-7).Face();
    // The same relative positional allowance at every homothetic scale.
    const double allowance = std::max(1e-7, 1e-7 * scale);
    BRep_Builder topology;
    topology.UpdateFace(face, allowance);
    for (TopExp_Explorer it(face, TopAbs_EDGE); it.More(); it.Next())
      topology.UpdateEdge(TopoDS::Edge(it.Current()), allowance);
    for (TopExp_Explorer it(face, TopAbs_VERTEX); it.More(); it.Next())
      topology.UpdateVertex(TopoDS::Vertex(it.Current()), allowance);
    return face;
  };
  CollinearPair pair;
  pair.moving     = make(true);
  pair.reference  = make(false);
  const auto edge = [&](const TopoDS_Face& f) {
    for (TopExp_Explorer it(f, TopAbs_EDGE); it.More(); it.Next())
      if (BRepExt::surfacing::boundarySide("test", f, TopoDS::Edge(it.Current()))
          == (degree == 9 ? 2 : 0) + (posed ? 1 : 0))
        return TopoDS::Edge(it.Current());
    return TopoDS_Edge();
  };
  pair.movingEdge    = edge(pair.moving);
  pair.referenceEdge = edge(pair.reference);
  return pair;
}

void checkCollinear(double scale, bool posed, int degree, bool rational, bool symmetric)
{
  SCOPED_TRACE(::testing::Message()
               << "scale=" << scale << " posed=" << posed << " degree=" << degree
               << " rational=" << rational << " symmetric=" << symmetric);
  const auto pair = collinearPair(scale, posed, degree, rational);
  ASSERT_TRUE(BRepExt::invalidity(pair.moving).empty());
  ASSERT_TRUE(BRepExt::invalidity(pair.reference).empty());
  const auto               result = BRepExt::alignCollinear(session(),
                                              BRepExt::store(session(), pair.moving),
                                              BRepExt::store(session(), pair.movingEdge),
                                              BRepExt::store(session(), pair.referenceEdge),
                                              BRepExt::store(session(), pair.reference),
                                              symmetric,
                                              true,
                                              0,
                                              1,
                                              0,
                                              0,
                                              1e-7 * scale);
  std::vector<TopoDS_Face> faces;
  for (TopExp_Explorer it(BRepExt::get(session(), result.resultId), TopAbs_FACE); it.More();
       it.Next())
    faces.push_back(TopoDS::Face(it.Current()));
  ASSERT_EQ(faces.size(), symmetric ? 2u : 1u);
  for (const auto& face : faces)
  {
    EXPECT_TRUE(BRepExt::invalidity(face).empty());
    const double allowance = std::max(1e-7, 1e-7 * scale);
    EXPECT_LE(BRep_Tool::Tolerance(face), allowance);
    for (TopExp_Explorer it(face, TopAbs_EDGE); it.More(); it.Next())
      EXPECT_LE(BRep_Tool::Tolerance(TopoDS::Edge(it.Current())), allowance);
    for (TopExp_Explorer it(face, TopAbs_VERTEX); it.More(); it.Next())
      EXPECT_LE(BRep_Tool::Tolerance(TopoDS::Vertex(it.Current())), allowance);
  }
  const auto a = BRep_Tool::Surface(faces[0]);
  const auto b = BRep_Tool::Surface(symmetric ? faces[1] : pair.reference);
  for (int j = 0; j <= 40; ++j)
  {
    gp_Pnt       pa, pb;
    gp_Vec       au, av, bu, bv;
    const double across = posed ? 1 : 0;
    const double t = j / 40.0, rt = posed ? 1 - t : t;
    a->D1(degree == 9 ? t : across, degree == 9 ? across : t, pa, au, av);
    b->D1(degree == 9 ? rt : across, degree == 9 ? across : rt, pb, bu, bv);
    const auto   input = BRep_Tool::Surface(pair.moving);
    const double far   = 1 - across;
    EXPECT_LE(a->Value(degree == 9 ? t : far, degree == 9 ? far : t)
                .Distance(input->Value(degree == 9 ? t : far, degree == 9 ? far : t)),
              scale * 1e-12);
    EXPECT_LE(pa.Distance(pb), scale * 1e-12);
    EXPECT_LE(au.Crossed(av).Normalized().Crossed(bu.Crossed(bv).Normalized()).Magnitude(), 1e-11);
  }
}
} // namespace

TEST(BRepSurfaceExt, CollinearSymmetricUsesAnAngularFoldBoundAtEveryScale)
{
  for (double scale : {0.001, 1.0, 3e9})
    for (bool posed : {false, true})
      for (int degree : {1, 3})
        EXPECT_NO_THROW(checkCollinear(scale, posed, degree, false, true))
          << "scale=" << scale << " posed=" << posed << " degree=" << degree;
}

TEST(BRepSurfaceExt, CollinearHarmonisesHigherDegreesAndRationalRowsExactly)
{
  for (double scale : {0.01, 1.0, 100.0})
    for (bool posed : {false, true})
      for (int degree : {6, 9})
        for (bool rational : {false, true})
          for (bool symmetric : {false, true})
            EXPECT_NO_THROW(checkCollinear(scale, posed, degree, rational, symmetric));
}

TEST(BRepSurfaceExt, CollinearConstantRatioChecksRationalDerivativeWeights)
{
  const auto pair = collinearPair(1, false, 6, true);
  auto       s    = occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(pair.reference)->Copy());
  s->SetWeight(2, 2, 2 * s->Weight(2, 2));
  const auto  reference = BRepBuilderAPI_MakeFace(s, 1e-7).Face();
  TopoDS_Edge edge;
  for (TopExp_Explorer it(reference, TopAbs_EDGE); it.More(); it.Next())
    if (BRepExt::surfacing::boundarySide("test", reference, TopoDS::Edge(it.Current())) == 0)
      edge = TopoDS::Edge(it.Current());
  try
  {
    BRepExt::alignCollinear(session(),
                            BRepExt::store(session(), pair.moving),
                            BRepExt::store(session(), pair.movingEdge),
                            BRepExt::store(session(), edge),
                            BRepExt::store(session(), reference),
                            false,
                            true,
                            0,
                            1,
                            0,
                            0,
                            1e-7);
    FAIL() << "a Euclidean row ratio does not certify general rational derivatives";
  }
  catch (const BRepExt::Failure& failure)
  {
    EXPECT_EQ(failure.reason, BRepExt::unsupported_geometry);
  }
  // General positive rational weights still admit the pole-collinearity option.
  // Only its boundary equality is promised when the ratio is allowed to vary.
  const auto result = BRepExt::alignCollinear(session(),
                                              BRepExt::store(session(), pair.moving),
                                              BRepExt::store(session(), pair.movingEdge),
                                              BRepExt::store(session(), edge),
                                              BRepExt::store(session(), reference),
                                              false,
                                              false,
                                              0,
                                              1,
                                              0,
                                              0,
                                              1e-7);
  const auto made   = TopoDS::Face(BRepExt::get(session(), result.resultId));
  EXPECT_TRUE(BRepExt::invalidity(made).empty());
  const auto surface = BRep_Tool::Surface(made);
  for (int j = 0; j <= 40; ++j)
    EXPECT_LE(surface->Value(0, j / 40.0).Distance(s->Value(0, j / 40.0)), 1e-12);
}

TEST(BRepSurfaceExt, CollinearStillRejectsOpposingRowsAtEveryScale)
{
  for (double scale : {0.001, 1.0, 3e9})
    for (bool posed : {false, true})
    {
      const auto pair = collinearPair(scale, posed, 3, false, true);
      EXPECT_THROW(BRepExt::alignCollinear(session(),
                                           BRepExt::store(session(), pair.moving),
                                           BRepExt::store(session(), pair.movingEdge),
                                           BRepExt::store(session(), pair.referenceEdge),
                                           BRepExt::store(session(), pair.reference),
                                           true,
                                           true,
                                           0,
                                           1,
                                           0,
                                           0,
                                           1e-7),
                   BRepExt::Failure);
    }
}

TEST(BRepSurfaceExt, ExtendSheetDoesNotDiscardSmallNotchesOnLargeFaces)
{
  for (const double size : {100.0, 1000.0, 10000.0})
  {
    const gp_Pnt            points[] = {gp_Pnt(0, 0, 0),
                                        gp_Pnt(size, 0, 0),
                                        gp_Pnt(size, size, 0),
                                        gp_Pnt(size / 2 + .01, size, 0),
                                        gp_Pnt(size / 2 + .01, size - 1, 0),
                                        gp_Pnt(size / 2, size - 1, 0),
                                        gp_Pnt(size / 2, size, 0),
                                        gp_Pnt(0, size, 0)};
    BRepBuilderAPI_MakeWire wire;
    for (int i = 0; i < 8; ++i)
      wire.Add(BRepBuilderAPI_MakeEdge(points[i], points[(i + 1) % 8]).Edge());
    const auto face = BRepBuilderAPI_MakeFace(wire.Wire(), true).Face();
    const auto id   = BRepExt::store(session(), face);
    try
    {
      BRepExt::extendSheet(session(), id, BRepExt::SheetBoundary::ULast, 1, 1, 1e-6);
      FAIL() << "nonrectangular trim accepted at size " << size;
    }
    catch (const BRepExt::Failure& failure)
    {
      EXPECT_EQ(failure.reason, BRepExt::unsupported_geometry);
    }
  }
}

TEST(BRepSurfaceExt, ExtensionStoresOnlyTheReturnedShape)
{
  const auto face =
    BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 0, 10, 0, 10).Face();
  const auto id = BRepExt::store(session(), face);
  for (const auto side : {BRepExt::SheetBoundary::UFirst,
                          BRepExt::SheetBoundary::ULast,
                          BRepExt::SheetBoundary::VFirst,
                          BRepExt::SheetBoundary::VLast})
  {
    const auto before = storedShapeCount();
    const auto result = BRepExt::extendSheet(session(), id, side, 1, 1, 1e-6);
    EXPECT_EQ(storedShapeCount(), before + 1);
    EXPECT_GT(area(BRepExt::get(session(), result.resultId)), area(face));
  }
}

TEST(BRepSurfaceExt, ChamferBridgeFollowsSeparatedCircularArcs)
{
  constexpr double radius = 17., angle = 2.3, height = 6., tolerance = 1e-6;
  const auto       rim = [&](double z) {
    const gp_Ax2  axes(gp_Pnt(0, 0, z), gp::DZ());
    const gp_Circ circle(axes, radius);
    const auto    arc = BRepBuilderAPI_MakeEdge(circle, 0., angle).Edge();
    const gp_Pnt  start(radius, 0, z), end(radius * std::cos(angle), radius * std::sin(angle), z);
    BRepBuilderAPI_MakeWire wire(arc,
                                 BRepBuilderAPI_MakeEdge(end, axes.Location()).Edge(),
                                 BRepBuilderAPI_MakeEdge(axes.Location(), start).Edge());
    const auto              face = BRepBuilderAPI_MakeFace(wire.Wire()).Face();
    return std::pair{BRepExt::store(session(), arc), BRepExt::store(session(), face)};
  };
  const auto [a, f]  = rim(0.);
  const auto [b, g]  = rim(height);
  const auto made    = BRepExt::bridgeSurface(session(),
                                           a,
                                           f,
                                           b,
                                           g,
                                           0,
                                           0,
                                           1.,
                                           1.,
                                           tolerance,
                                           BRepExt::BridgeShape::Chamfer);
  const auto surface = BRep_Tool::Surface(TopoDS::Face(BRepExt::get(session(), made.resultId)));
  for (int i = 0; i < 43; ++i)
  {
    const double u = (i + .37) / 43;
    for (double v : {0., .38, 1.})
      EXPECT_LT(surface->Value(u, v).Distance(
                  gp_Pnt(radius * std::cos(u * angle), radius * std::sin(u * angle), height * v)),
                tolerance);
  }
}

TEST(BRepSurfaceExt, RegularQuadPatchesFollowRotatedCageCoordinates)
{
  const auto point = [](double u, double v) {
    return gp_Pnt(2 * u - 3, 3 * v + 1, .2 * u * v - .4 * u + .1 * v);
  };
  std::vector<double> xyz;
  std::vector<int>    quads;
  for (int u = 0; u <= 3; ++u)
    for (int v = 0; v <= 2; ++v)
    {
      const auto p = point(u, v);
      xyz.insert(xyz.end(), {p.X(), p.Y(), p.Z()});
    }
  for (int u = 0; u < 3; ++u)
    for (int v = 0; v < 2; ++v)
    {
      const int first  = 3 * u + v;
      int       face[] = {first, first + 3, first + 4, first + 1};
      std::rotate(face, face + (u + 2 * v) % 4, face + 4);
      quads.insert(quads.end(), face, face + 4);
    }
  for (bool merge : {false, true})
  {
    const auto result =
      BRepExt::polySpline(session(), xyz, quads, 1e-6, 2, merge, false, true, false, 0);
    ASSERT_TRUE(result.regular);
    ASSERT_EQ(result.patches, merge ? 1 : 6);
    const auto& body  = BRepExt::get(session(), result.resultId);
    int         index = 0;
    for (TopExp_Explorer it(body, TopAbs_FACE); it.More(); it.Next(), ++index)
    {
      const auto surface = BRep_Tool::Surface(TopoDS::Face(it.Current()));
      const int  f       = result.provenance.at(index);
      if (merge)
        ASSERT_EQ(f, -1);
      else
      {
        ASSERT_GE(f, 0);
        ASSERT_LT(f, 6);
      }
      for (double s : {0., .23, .78, 1.})
        for (double t : {0., .31, .64, 1.})
        {
          double u = 3 * s, v = 2 * t;
          if (!merge)
          {
            const int a = quads[4 * f], b = quads[4 * f + 1], d = quads[4 * f + 3];
            u = a / 3 + s * (b / 3 - a / 3) + t * (d / 3 - a / 3);
            v = a % 3 + s * (b % 3 - a % 3) + t * (d % 3 - a % 3);
          }
          EXPECT_LT(surface->Value(s, t).Distance(point(u, v)), 1e-9);
        }
    }
    EXPECT_EQ(index, result.patches);
  }
}

TEST(BRepSurfaceExt, FittedRingPatchesKeepTheirSubdivisionBoundaryCorners)
{
  constexpr int       n = 7;
  std::vector<gp_Pnt> points;
  std::vector<double> xyz;
  std::vector<int>    quads;
  for (double radius : {3., 8.})
    for (int i = 0; i < n; ++i)
    {
      const double a = 2 * M_PI * i / n;
      points.emplace_back(radius * std::cos(a), .75 * radius * std::sin(a), 0);
      xyz.insert(xyz.end(), {points.back().X(), points.back().Y(), points.back().Z()});
    }
  for (int i = 0; i < n; ++i)
  {
    int face[] = {i, n + i, n + (i + 1) % n, (i + 1) % n};
    std::rotate(face, face + i % 4, face + 4);
    quads.insert(quads.end(), face, face + 4);
  }
  const auto result =
    BRepExt::polySpline(session(), xyz, quads, .01, 0, false, false, false, false, 0);
  ASSERT_FALSE(result.regular);
  ASSERT_EQ(result.patches, n);
  ASSERT_EQ(result.seams, n);
  int index = 0;
  for (TopExp_Explorer it(BRepExt::get(session(), result.resultId), TopAbs_FACE); it.More();
       it.Next(), ++index)
  {
    const auto surface = BRep_Tool::Surface(TopoDS::Face(it.Current()));
    const int  f       = result.provenance.at(index);
    ASSERT_GE(f, 0);
    ASSERT_LT(f, n);
    for (int corner = 0; corner < 4; ++corner)
    {
      const int  id = quads[4 * f + corner], ring = id / n * n;
      const auto expected = (4 * points[id].XYZ() + points[ring + (id + n - 1) % n].XYZ()
                             + points[ring + (id + 1) % n].XYZ())
                            / 6;
      const auto actual = surface->Value(corner == 1 || corner == 2, corner >= 2);
      EXPECT_LT(actual.Distance(gp_Pnt(expected)), 1e-8);
    }
  }
  EXPECT_EQ(index, n);
}

TEST(BRepSurfaceExt, RebuildFitsUnequalDegreesAndPreservesSourceBreaks)
{
  gp_Trsf pose;
  pose.SetRotation(gp_Ax1(gp_Pnt(), gp_Dir(2, -3, 1)), .47);
  pose.SetTranslationPart(gp_Vec(13, -4, 7));
  auto source = occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(waveFace(11., .9, pose)));
  auto uk = source->UKnots(), vk = source->VKnots();
  for (int i = 1; i <= uk.Length(); ++i)
  {
    uk(i) = -2 + 7 * uk(i);
    vk(i) = 10 + 25 * vk(i);
  }
  source->SetUKnots(uk);
  source->SetVKnots(vk);
  const double a = -.9, b = 4.5, c = 12., d = 33.;
  auto         face = BRepBuilderAPI_MakeFace(source, a, b, c, d, 1e-7).Face();
  face.Reverse();
  const auto id = BRepExt::store(session(), face);
  for (const auto& [du, dv] : {std::pair{3, 5}, std::pair{7, 4}})
  {
    const auto result = BRepExt::rebuildFace(session(), id, du, dv, 6, 1e-7);
    const auto made   = TopoDS::Face(BRepExt::get(session(), result.resultId));
    ASSERT_EQ(made.Orientation(), face.Orientation());
    const auto spline = occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(made));
    ASSERT_FALSE(spline.IsNull());
    EXPECT_EQ(spline->UDegree(), du);
    EXPECT_EQ(spline->VDegree(), dv);
    EXPECT_EQ(spline->NbUKnots(), 7);
    EXPECT_EQ(spline->NbVKnots(), 7);
    for (int i = 0; i <= 17; ++i)
      for (int j = 0; j <= 19; ++j)
      {
        const double u = i / 17., v = j / 19.;
        EXPECT_LT(spline->Value(u, v).Distance(source->Value(a + (b - a) * u, c + (d - c) * v)),
                  1e-8);
      }
  }
  EXPECT_THROW(BRepExt::rebuildFace(session(), id, 3, 3, 1, 1e-7), BRepExt::Failure);
}

TEST(BRepSurfaceExt, BodyRebuildKeepsBothSidesOfACylindricalSeam)
{
  constexpr double         radius = 3.75, height = 8., tolerance = 2e-5;
  BRepPrimAPI_MakeCylinder cylinder(radius, height);
  const auto               body   = BRepExt::store(session(), cylinder.Shape());
  const auto               side   = BRepExt::store(session(), cylinder.Face());
  const auto               result = BRepExt::rebuildBodyFace(session(),
                                               body,
                                               side,
                                               5,
                                               3,
                                               16,
                                               tolerance,
                                                             {},
                                               BRepExt::failureHashBound);
  const auto&              solid  = BRepExt::get(session(), result.resultId);
  ASSERT_EQ(solid.ShapeType(), TopAbs_SOLID);
  EXPECT_TRUE(BRepExt::invalidity(solid).empty());
  int fittedFaces = 0;
  for (TopExp_Explorer it(solid, TopAbs_FACE); it.More(); it.Next())
  {
    const auto face = TopoDS::Face(it.Current());
    const auto s    = occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(face));
    if (s.IsNull())
      continue;
    ++fittedFaces;
    int seams = 0;
    for (TopExp_Explorer e(face, TopAbs_EDGE); e.More(); e.Next())
      if (BRep_Tool::IsClosed(TopoDS::Edge(e.Current()), face))
        ++seams;
    EXPECT_EQ(seams, 2);
    for (double v : {0., .42 * height, height})
      for (int i = 0; i <= 61; ++i)
      {
        const double u = 2 * M_PI * i / 61.;
        EXPECT_LT(s->Value(u, v).Distance(gp_Pnt(radius * std::cos(u), radius * std::sin(u), v)),
                  tolerance);
      }
  }
  EXPECT_EQ(fittedFaces, 1);
}

TEST(BRepSurfaceExt, SharedSplineChartsProveACreaseAndRejectOverlappingFaces)
{
  const auto panel = [](bool second, bool overlap, bool swap, bool weighted) {
    NCollection_Array2<gp_Pnt> poles(1, 2, 1, 2);
    for (int i = 0; i <= 1; ++i)
      for (int j = 0; j <= 1; ++j)
        poles(i + 1, j + 1) = second ? gp_Pnt(4 - (overlap ? 3 * i : 0), 6 * j, overlap ? 0 : 3 * i)
                                     : gp_Pnt(4 * i, 6 * j, 0);
    NCollection_Array1<double> knots(1, 2);
    NCollection_Array1<int>    mults(1, 2);
    knots(1) = 0.;
    knots(2) = 1.;
    mults.Init(2);
    NCollection_Array2<double> weights(1, 2, 1, 2);
    for (int j = 1; j <= 2; ++j)
    {
      weights(1, j) = 1.;
      weights(2, j) = weighted ? 1.05 : 1.;
    }
    Handle(Geom_BSplineSurface) s =
      new Geom_BSplineSurface(poles, weights, knots, knots, mults, mults, 1, 1);
    for (double k : {.17, .46, .83})
      s->InsertUKnot(k, 1, 1e-12);
    for (double k : {.21, .81})
      s->InsertVKnot(k, 1, 1e-12);
    s->InsertVKnot(second ? .68 : .31, 1, 1e-12);
    if (second && swap)
    {
      s->ExchangeUV();
      s->UReverse();
    }
    return BRepBuilderAPI_MakeFace(s, 1e-7).Face();
  };
  for (bool overlap : {false, true})
    for (bool swap : {false, true})
      for (bool weighted : {false, true})
      {
        BRepBuilderAPI_Sewing sew(1e-7);
        sew.Add(panel(false, overlap, swap, weighted));
        sew.Add(panel(true, overlap, swap, weighted));
        sew.Perform();
        BRepExt::SeparationCount count;
        BRepExt::unprovenParts(sew.SewedShape(), &count);
        const std::array<int, 2> pair{0, 1};
        const bool proven = std::find(count.provenPairs.begin(), count.provenPairs.end(), pair)
                            != count.provenPairs.end();
        EXPECT_EQ(proven, !overlap)
          << "overlap=" << overlap << " swap=" << swap << " weighted=" << weighted;
      }
}

TEST(BRepSurfaceExt, PoleNormalsAndConstrainedMovesUseTheNonuniformSplineBasis)
{
  const auto pair = collinearPair(1., false, 3, false);
  const auto id   = BRepExt::store(session(), pair.moving);
  const auto data = BRepExt::surfacePoles(session(), id);
  ASSERT_EQ(data.size(), 2u + 7u * 4 * 5);
  EXPECT_EQ(data[0], 4);
  EXPECT_EQ(data[1], 5);
  const double sites[] = {0., .37 / 3, 1.37 / 3, 2.37 / 3, 1.};
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 5; ++j)
    {
      const size_t k = 2 + 4 * 4 * 5 + 3 * (5 * i + j);
      const gp_Vec reported(data[k], data[k + 1], data[k + 2]);
      EXPECT_LT((reported - normalAt(pair.moving, i / 3., sites[j])).Magnitude(), 1e-12);
    }

  const auto edited = BRepExt::moveSurfacePoles(session(),
                                                id,
                                                {0, 2, 2, 2},
                                                {0, 0, 1, 0, 0, .75},
                                                {BRepExt::store(session(), pair.movingEdge)},
                                                {BRepExt::store(session(), pair.referenceEdge)},
                                                {BRepExt::store(session(), pair.reference)},
                                                {0},
                                                1e-6);
  const auto before = occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(pair.moving));
  const auto after  = occ::down_cast<Geom_BSplineSurface>(
    BRep_Tool::Surface(TopoDS::Face(BRepExt::get(session(), edited.resultId))));
  ASSERT_FALSE(after.IsNull());
  for (int i = 1; i <= 4; ++i)
    for (int j = 1; j <= 5; ++j)
    {
      const double dz = i == 3 && j == 3 ? .75 : 0.;
      EXPECT_LT(after->Pole(i, j).Distance(before->Pole(i, j).Translated(gp_Vec(0, 0, dz))), 1e-9);
    }
}

TEST(BRepSurfaceExt, DeformCarriesARectangleOntoAnOpenCylinderChart)
{
  constexpr double radius = 11., start = .2, angle = 2.45, tolerance = 2e-5;
  const auto       face = planeFace(gp_Pnt(), gp::DZ(), gp::DX(), -2., 5., 1., 9.);
  const auto       id   = BRepExt::store(session(), face);
  const auto       target =
    BRepBuilderAPI_MakeFace(gp_Cylinder(gp_Ax3(gp::XOY()), radius), start, start + angle, -3., 4.)
      .Face();
  const auto result = BRepExt::deformBody(session(),
                                          id,
                                          id,
                                          BRepExt::store(session(), target),
                                          {1, 1, 1},
                                          {0, 0, 0},
                                          false,
                                          false,
                                          false,
                                          false,
                                          tolerance,
                                          {},
                                          BRepExt::failureHashBound);
  ASSERT_GT(result.spans, 0);
  const auto output = TopoDS::Face(BRepExt::get(session(), result.evolution.resultId));
  const auto fitted = BRep_Tool::Surface(output);
  for (int i = 0; i < 37; ++i)
    for (double v : {0., .27, .83, 1.})
    {
      const double u = (i + .43) / 37, a = start + angle * u;
      EXPECT_LT(fitted->Value(u, v).Distance(
                  gp_Pnt(radius * std::cos(a), radius * std::sin(a), -3. + 7 * v)),
                tolerance);
    }
}

TEST(BRepSurfaceExt, CurveSupportsCarryTheCentrelineByArcLength)
{
  constexpr double radius = 10., angle = 1.9, tolerance = 1e-6;
  const auto       line   = BRepBuilderAPI_MakeEdge(gp_Pnt(), gp_Pnt(10, 0, 0)).Edge();
  const auto       arc    = BRepBuilderAPI_MakeEdge(gp_Circ(gp::XOY(), radius), 0., angle).Edge();
  const auto       moving = planeFace(gp_Pnt(), gp::DZ(), gp::DX(), 0., 10., 1., 2.);
  const auto       result = BRepExt::deformSupports(session(),
                                              BRepExt::store(session(), line),
                                              BRepExt::store(session(), arc),
                                              BRepExt::store(session(), moving),
                                              tolerance);
  int              strips = 0;
  for (TopExp_Explorer it(BRepExt::get(session(), result.resultId), TopAbs_FACE); it.More();
       it.Next())
  {
    const auto surface =
      occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(TopoDS::Face(it.Current())));
    if (surface.IsNull())
      continue;
    ++strips;
    for (int i = 0; i < 37; ++i)
    {
      const double u = (i + .43) / 37, a = (1 - u) * angle;
      EXPECT_LT(
        surface->Value(u, .5).Distance(gp_Pnt(radius * std::cos(a), radius * std::sin(a), 0)),
        tolerance);
    }
  }
  EXPECT_EQ(strips, 1);
}

TEST(BRepSurfaceExt, CurveSupportsFindAReferencePlaneForASolid)
{
  const auto box =
    BRepExt::store(session(), BRepPrimAPI_MakeBox(gp_Pnt(2, 1, 1), gp_Pnt(8, 3, 4)).Shape());
  const auto line   = BRepBuilderAPI_MakeEdge(gp_Pnt(), gp_Pnt(10, 0, 0)).Edge();
  const auto ref    = BRepExt::store(session(), line);
  const auto arc    = BRepBuilderAPI_MakeEdge(gp_Circ(gp::XOY(), 10.), 0., 1.3).Edge();
  const auto curved = BRepExt::store(session(), arc);
  for (bool straight : {false, true})
  {
    const auto   target   = straight ? ref : curved;
    const auto   result   = BRepExt::deformSupports(session(), ref, target, box, 1e-5);
    const gp_Dir expected = straight ? gp_Dir(0, -2.5, 2.) : gp::DZ();
    int          planes   = 0;
    for (TopExp_Explorer it(BRepExt::get(session(), result.resultId), TopAbs_FACE); it.More();
         it.Next())
    {
      const auto surface =
        occ::down_cast<Geom_Plane>(BRep_Tool::Surface(TopoDS::Face(it.Current())));
      if (surface.IsNull())
        continue;
      ++planes;
      EXPECT_LT(surface->Pln().Axis().Direction().Angle(expected), 1e-9);
    }
    EXPECT_EQ(planes, 1);
  }
  EXPECT_THROW(BRepExt::deformSupports(session(), curved, ref, box, 1e-5), BRepExt::Failure);
  const gp_Pnt            p(10, 0, 0), q(10, 3, 0), r(12, 4, 2);
  BRepBuilderAPI_MakeWire spatial(line,
                                  BRepBuilderAPI_MakeEdge(p, q).Edge(),
                                  BRepBuilderAPI_MakeEdge(q, r).Edge());
  const auto              target = BRepExt::store(session(), spatial.Wire());
  EXPECT_THROW(BRepExt::deformSupports(session(), ref, target, box, 1e-5), BRepExt::Failure);
}

TEST(BRepSurfaceExt, UnwrapStoresOnlyTheDevelopedFace)
{
  for (double radius : {1.75, 9.})
  {
    const gp_Cylinder cylinder(gp_Ax3(gp::XOY()), radius);
    const auto        face   = BRepBuilderAPI_MakeFace(cylinder, .3, 2.3, -2., 5.).Face();
    const auto        id     = BRepExt::store(session(), face);
    const auto        before = storedShapeCount();
    const auto        made   = BRepExt::unwrapFace(session(), id, 1e-6);
    EXPECT_EQ(storedShapeCount(), before + 1);
    EXPECT_NEAR(area(BRepExt::get(session(), made.resultId)), 14 * radius, 1e-8);
  }
  const auto sphere = BRepExt::store(session(), BRepPrimAPI_MakeSphere(3.).Face());
  const auto before = storedShapeCount();
  EXPECT_THROW(BRepExt::unwrapFace(session(), sphere, 1e-6), BRepExt::Failure);
  EXPECT_EQ(storedShapeCount(), before);
}

TEST(BRepSurfaceExt, AnalyticSeparationProvesEachCircularCapMeetsOnlyItsWall)
{
  for (const TopoDS_Shape& solid :
       {BRepPrimAPI_MakeCylinder(3.5, 7.).Shape(), BRepPrimAPI_MakeCone(5., 2.5, 9.).Shape()})
  {
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> faces;
    TopExp::MapShapes(solid, TopAbs_FACE, faces);
    ASSERT_EQ(faces.Extent(), 3);
    int wall = -1;
    for (int i = 1; i <= faces.Extent(); ++i)
      if (BRepAdaptor_Surface(TopoDS::Face(faces(i))).GetType() != GeomAbs_Plane)
        wall = i - 1;
    ASSERT_GE(wall, 0);
    BRepExt::SeparationCount count;
    BRepExt::unprovenParts(solid, &count);
    for (int cap = 0; cap < faces.Extent(); ++cap)
      if (cap != wall)
      {
        const std::array<int, 2> pair{std::min(wall, cap), std::max(wall, cap)};
        EXPECT_NE(std::find(count.provenPairs.begin(), count.provenPairs.end(), pair),
                  count.provenPairs.end());
      }
    const auto audit = BRepExt::faceSeparationAudit(session(), BRepExt::store(session(), solid));
    ASSERT_EQ(audit.size(), 5u);
    EXPECT_EQ(audit[1], 0.);
    EXPECT_EQ(audit[2], 0.);
    EXPECT_EQ(audit[3], 0.);
    EXPECT_EQ(audit[4], 0.);
  }
}

TEST(BRepSurfaceExt, SplineSheetReadbackAndUntrimRecoverTheWholeSupport)
{
  auto& k = session();
  // A bilinear rectangle spanning (1,2,3) to (5,8,3), in the public net format.
  const std::vector<double> net = {1, 1, 2, 2, 2, 2, 0, 1, 2, 2, 0, 1, 2, 2, 1,
                                   2, 3, 1, 1, 8, 3, 1, 5, 2, 3, 1, 5, 8, 3, 1};
  const auto                id  = BRepExt::splineFace(k, net).resultId;
  EXPECT_EQ(BRepExt::surfaceSplineInfo(k, id), (std::vector<int>{1, 1, 1, 1}));
  EXPECT_EQ(BRepExt::faceSpline(k, id), net);
  const auto surface = BRep_Tool::Surface(TopoDS::Face(BRepExt::get(k, id)));
  const auto middle  = BRepBuilderAPI_MakeFace(surface, .25, .75, .25, .75, 1e-7).Face();
  EXPECT_NEAR(area(middle), 6., 1e-8);
  const auto whole = BRepExt::untrimFace(k, BRepExt::store(k, middle), false, 1e-7);
  EXPECT_NEAR(area(BRepExt::get(k, whole.resultId)), 24., 1e-8);
}

TEST(BRepSurfaceExt, ParameterLineAndFaceSplitsPreserveTheRectangle)
{
  auto&      k    = session();
  const auto face = BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), 0, 4, 0, 6).Face();
  const auto id   = BRepExt::store(k, face);
  const auto line = BRepExt::isoparam(k, id, true, {.25}, 1e-7).resultId;
  EXPECT_NEAR(length(BRepExt::get(k, line)), 6., 1e-8);
  constexpr int bound = BRepExt::failureHashBound;
  for (const auto& split : {BRepExt::isoparamEdges(k, id, id, true, {.25}, false, 1e-7, {}, bound),
                            BRepExt::splitFaceEdges(k, id, id, {line}, 1e-7, {}, bound),
                            BRepExt::splitOnFaces(k, id, {line}, 1e-7, {}, bound)})
  {
    std::vector<double> areas;
    for (TopExp_Explorer it(BRepExt::get(k, split.resultId), TopAbs_FACE); it.More(); it.Next())
      areas.push_back(area(it.Current()));
    std::sort(areas.begin(), areas.end());
    ASSERT_EQ(areas.size(), 2u);
    EXPECT_NEAR(areas[0], 6., 1e-7);
    EXPECT_NEAR(areas[1], 18., 1e-7);
  }
}
