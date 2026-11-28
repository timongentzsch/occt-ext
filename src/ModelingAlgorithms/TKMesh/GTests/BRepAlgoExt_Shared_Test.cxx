// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
#include <BRepAlgoExt_TrimDomain.hxx>
#include <BRepAlgoExt_Tolerance.hxx>
#include <BRepAlgoExt_Geometry.hxx>
#include <BRepAlgoExt_Properties.hxx>
#include <BRepAlgoExt_ReadBack.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRep_Builder.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Vertex.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>
#include <gtest/gtest.h>
#include <cmath>

TEST(BRepAlgoExtShared, PlaneNormalFollowsParameterAndFaceReversals)
{
  const gp_Dir direction(1, -2, 3);
  const gp_Pnt center(7, -3, 2);
  const gp_Pnt origin = center.Translated(-5 * gp_Vec(direction));
  for (bool reverseU : {false, true})
    for (bool reverseV : {false, true})
    {
      gp_Pln plane(center, direction);
      if (reverseU)
        plane.UReverse();
      if (reverseV)
        plane.VReverse();
      auto face = BRepBuilderAPI_MakeFace(plane, -1., 3., -2., 1.).Face();
      for (auto orientation : {TopAbs_FORWARD, TopAbs_REVERSED})
      {
        face.Orientation(orientation);
        const double uvSign  = reverseU == reverseV ? 1. : -1.;
        const double sign    = orientation == TopAbs_FORWARD ? uvSign : -uvSign;
        const auto   support = BRepAdaptor_Surface(face).Plane();
        EXPECT_NEAR(BRepExt::orientedPlaneNormal(support, face.Orientation()).Dot(direction),
                    sign,
                    1e-14);
        bool converged = true;
        EXPECT_NEAR(BRepExt::faceMeasure(face, true, origin, &converged), 12., 1e-12);
        EXPECT_NEAR(BRepExt::faceMeasure(face, false, origin, &converged), sign * 20., 1e-12);
        EXPECT_TRUE(converged);
      }
    }
}

// A unit rectangle with a narrow triangular tab on a single monotone trim curve.
// Its bounds and midpoint alone do not reveal the tab to a quadrature rule.
TEST(BRepAlgoExtShared, IntegratesAcrossKnotsOfAMonotoneTrim)
{
  for (double position : {.35, .73})
  {
    const double halfWidth = .002, height = .5;
    gp_Pnt       poles[]          = {{1, 0, 2},
                                     {1, position - halfWidth, 2},
                                     {1 + height, position, 2},
                                     {1, position + halfWidth, 2},
                                     {1, 1, 2}};
    double       knots[]          = {0, position - halfWidth, position, position + halfWidth, 1};
    int          multiplicities[] = {2, 1, 1, 1, 2};
    const Handle(Geom_BSplineCurve) side =
      new Geom_BSplineCurve(NCollection_Array1<gp_Pnt>(poles[0], 1, 5),
                            NCollection_Array1<double>(knots[0], 1, 5),
                            NCollection_Array1<int>(multiplicities[0], 1, 5),
                            1);
    const gp_Pnt            bottom(0, 0, 2), top(0, 1, 2);
    BRepBuilderAPI_MakeWire wire;
    wire.Add(BRepBuilderAPI_MakeEdge(bottom, poles[0]));
    wire.Add(BRepBuilderAPI_MakeEdge(side));
    wire.Add(BRepBuilderAPI_MakeEdge(poles[4], top));
    wire.Add(BRepBuilderAPI_MakeEdge(top, bottom));
    const auto   face = BRepBuilderAPI_MakeFace(gp_Pln(bottom, gp::DZ()), wire.Wire()).Face();
    const gp_Pnt origin;
    const auto   result = BRepExt::trimmedProperties(face, &origin);
    const double tab = halfWidth * height, area = 1 + tab;
    ASSERT_TRUE(result.converged);
    EXPECT_NEAR(result.area, area, 1e-10);
    EXPECT_NEAR(result.center.Y(), (.5 + tab * position) / area, 1e-10);
    EXPECT_NEAR(result.volume, area * 2 / 3, 1e-10);
  }
}

TEST(BRepAlgoExtShared, MeasuresTrimmedSplineCellsWithDifferentSlopes)
{
  // Each knot cell is a plane. Its area and first moment follow from its
  // slope and midpoint, independently of spline evaluation or quadrature.
  const double               uHeight[] = {0, 0, 2}, vHeight[] = {0, 1, -2};
  NCollection_Array2<gp_Pnt> poles(1, 3, 1, 3);
  for (int u = 0; u < 3; ++u)
    for (int v = 0; v < 3; ++v)
      poles(u + 1, v + 1) = gp_Pnt(u, v, 3 + uHeight[u] + vHeight[v]);
  double                            values[] = {0, 1, 2};
  int                               mults[]  = {2, 1, 2};
  const NCollection_Array1<double>  knots(values[0], 1, 3);
  const NCollection_Array1<int>     multiplicities(mults[0], 1, 3);
  const Handle(Geom_BSplineSurface) surface =
    new Geom_BSplineSurface(poles, knots, knots, multiplicities, multiplicities, 1, 1);
  const double uCuts[] = {.25, 1, 1.75}, vCuts[] = {.5, 1, 1.75};
  const auto   face =
    BRepBuilderAPI_MakeFace(surface, uCuts[0], uCuts[2], vCuts[0], vCuts[2], 1e-7).Face();
  double area = 0, volume = 0;
  gp_XYZ moment;
  for (int u = 0; u < 2; ++u)
    for (int v = 0; v < 2; ++v)
    {
      const double x = (uCuts[u] + uCuts[u + 1]) / 2, y = (vCuts[v] + vCuts[v + 1]) / 2;
      const double dx = uHeight[u + 1] - uHeight[u], dy = vHeight[v + 1] - vHeight[v];
      const double z         = 3 + uHeight[u] + vHeight[v] + dx * (x - u) + dy * (y - v);
      const double footprint = (uCuts[u + 1] - uCuts[u]) * (vCuts[v + 1] - vCuts[v]);
      const double weight    = footprint * std::hypot(1., dx, dy);
      area += weight;
      volume += footprint * (z - x * dx - y * dy) / 3;
      moment += gp_XYZ(x, y, z) * weight;
    }
  const gp_Pnt origin;
  const auto   result = BRepExt::trimmedProperties(face, &origin);
  ASSERT_TRUE(result.converged);
  EXPECT_NEAR(result.area, area, 1e-11);
  EXPECT_NEAR(result.center.Distance(gp_Pnt(moment / area)), 0, 1e-11);
  EXPECT_NEAR(result.volume, volume, 1e-11);
}

// Exact moments of a rectangle with an eccentric circular hole. The independent
// signed subtraction catches ignoring inner wires, wrong winding and UV Jacobian.
TEST(BRepAlgoExtShared, EccentricHoleMoments)
{
  for (double s : {.1, 1., 10.})
  {
    BRepBuilderAPI_MakeFace maker(gp_Pln(gp_Pnt(0, 0, 2 * s), gp::DZ()), 0, 4 * s, 0, 3 * s);
    const auto              hole =
      BRepBuilderAPI_MakeWire(
        BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(s, s, 2 * s), gp::DZ()), .4 * s)).Edge())
        .Wire();
    maker.Add(TopoDS::Wire(hole.Reversed()));
    const gp_Pnt origin(0, 0, 0);
    const auto   result = BRepExt::trimmedProperties(maker.Face(), &origin);
    const double disk = M_PI * .16 * s * s, area = 12 * s * s - disk;
    ASSERT_TRUE(result.converged);
    EXPECT_NEAR(result.area, area, 1e-9 * s * s);
    EXPECT_NEAR(result.center.X(), (24 * s * s * s - disk * s) / area, 1e-9 * s);
    EXPECT_NEAR(result.center.Y(), (18 * s * s * s - disk * s) / area, 1e-9 * s);
    EXPECT_NEAR(result.center.Z(), 2 * s, 1e-9 * s);
    EXPECT_NEAR(result.volume, area * 2 * s / 3, 1e-9 * s * s * s);
  }
}

// Stored tolerance is a maximum over topology, without a document floor.
// A nested vertex, not the root container or its first child, holds the maximum.
TEST(BRepAlgoExtShared, NestedToleranceMaximum)
{
  BRep_Builder    b;
  TopoDS_Compound outer, inner;
  b.MakeCompound(outer);
  b.MakeCompound(inner);
  for (double t : {1e-5, 3e-4, 2e-5})
  {
    TopoDS_Vertex v;
    b.MakeVertex(v, gp_Pnt(t, 0, 0), t);
    b.Add(inner, v);
  }
  b.Add(outer, inner);
  EXPECT_DOUBLE_EQ(BRepExt::tolerance::own(outer), 0);
  EXPECT_DOUBLE_EQ(BRepExt::tolerance::largest(outer), 3e-4);
}

// The reader normalizes coordinates again. These non-axis-aligned direction
// families catch returning an unstable input or perturbing the direction grossly.
TEST(BRepAlgoExtShared, DirectionReaderFixedPoints)
{
  for (int i = 1; i <= 128; ++i)
  {
    const gp_Dir input(std::sin(i * .37), std::cos(i * .19), std::sin(i * .11) + .4);
    const auto   settled = BRepExt::readBack(input);
    gp_Dir       read;
    read.SetCoord(settled.X(), settled.Y(), settled.Z());
    EXPECT_TRUE(BRepExt::same(settled, read));
    EXPECT_LT(gp_Vec(input).Crossed(gp_Vec(settled)).Magnitude(), 1e-12);
  }
}

#include <gp_Sphere.hxx>

// Integral r^2 cos(v) du dv on a sphere rectangle; probes both closed-form
// and adaptive paths without deriving expected values from another OCCT measure.
TEST(BRepAlgoExtShared, SphereRectangleArea)
{
  for (double r : {.1, 1., 10.})
  {
    const auto   face = BRepBuilderAPI_MakeFace(gp_Sphere(gp_Ax3(), r), .2, 1.3, -.4, .7).Face();
    const double expected = r * r * 1.1 * (std::sin(.7) - std::sin(-.4));
    EXPECT_NEAR(BRepExt::faceArea(face), expected, 1e-10 * r * r);
    bool converged = true;
    EXPECT_NEAR(BRepExt::faceMeasure(face, true, gp_Pnt(), &converged), expected, 1e-8 * r * r);
    EXPECT_TRUE(converged);
  }
}

#include <Geom_BezierCurve.hxx>
#include <Geom2d_BezierCurve.hxx>
#include <Geom2d_Line.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>

namespace
{
TopoDS_Edge trimSegment(const Handle(Geom_Surface)& surface, const gp_Pnt2d& a, const gp_Pnt2d& b)
{
  return BRepBuilderAPI_MakeEdge(new Geom2d_Line(a, gp_Dir2d(gp_Vec2d(a, b))),
                                 surface,
                                 0,
                                 a.Distance(b))
    .Edge();
}
} // namespace

// On a cylindrical wall with a helical trim, the height at angle u is h*u/angle.
// Integrate r*(r + x*cos(u) + y*sin(u))/3 against that height for the signed flux.
TEST(BRepAlgoExtShared, HelicalCylinderTrimFluxAboutAnOffAxisOrigin)
{
  const gp_Ax3               axes(gp_Pnt(7, -4, 11), gp_Dir(1, -2, 3));
  const double               r = 3.7, h = 8., x = 1.5, y = -2.25;
  const Handle(Geom_Surface) surface = new Geom_CylindricalSurface(axes, r);
  const gp_Pnt               origin =
    axes.Location().Translated(-x * gp_Vec(axes.XDirection()) - y * gp_Vec(axes.YDirection()));
  for (double angle : {.18, 2.3, 5.85})
  {
    const gp_Pnt2d a(0, 0), b(angle, 0), c(angle, h);
    const auto     wire = BRepBuilderAPI_MakeWire(trimSegment(surface, a, b),
                                                  trimSegment(surface, b, c),
                                                  trimSegment(surface, c, a))
                            .Wire();
    const auto     face = BRepBuilderAPI_MakeFace(surface, wire, true).Face();
    const double   sine = std::sin(angle), cosine = std::cos(angle);
    const double   expected =
      r * h / 3 * (r * angle / 2 + x * (sine + (cosine - 1) / angle) + y * (sine / angle - cosine));
    bool converged = true;
    EXPECT_NEAR(BRepExt::faceMeasure(face, false, origin, &converged), expected, 1e-10);
    EXPECT_TRUE(converged);
    EXPECT_NEAR(BRepExt::faceMeasure(TopoDS::Face(face.Reversed()), false, origin, nullptr),
                -expected,
                1e-10);
  }
}

// C=(u,u^2,1), D=(0,0,1) gives flux u^2/3. The curved upper
// trim v=1+u^2 gives integral (1/3+1/5)/3=8/45. Shortening that
// trim leaves a tolerance-sized endpoint gap; its closing chord changes
// the integral only cubically in the gap, below binary64 rounding here.
TEST(BRepAlgoExtShared, PolynomialExtrusionFluxWithCurvedTrim)
{
  for (bool gap : {false, true})
  {
    NCollection_Array1<gp_Pnt> poles(1, 3);
    poles(1) = gp_Pnt(0, 0, 1);
    poles(2) = gp_Pnt(.5, 0, 1);
    poles(3) = gp_Pnt(1, 1, 1);
    const Handle(Geom_SurfaceOfLinearExtrusion) surface =
      new Geom_SurfaceOfLinearExtrusion(new Geom_BezierCurve(poles), gp::DZ());
    NCollection_Array1<gp_Pnt2d> top(1, 3);
    top(1)            = gp_Pnt2d(1, 2);
    top(2)            = gp_Pnt2d(.5, 1);
    top(3)            = gp_Pnt2d(0, 1);
    const auto curved = BRepBuilderAPI_MakeEdge(new Geom2d_BezierCurve(top), surface, 0, 1).Edge();
    BRepBuilderAPI_MakeWire wire;
    wire.Add(trimSegment(surface, gp_Pnt2d(0, 0), gp_Pnt2d(1, 0)));
    wire.Add(trimSegment(surface, gp_Pnt2d(1, 0), gp_Pnt2d(1, 2)));
    wire.Add(curved);
    wire.Add(trimSegment(surface, gp_Pnt2d(0, 1), gp_Pnt2d(0, 0)));
    const auto face = BRepBuilderAPI_MakeFace(surface, wire.Wire(), true).Face();
    if (gap)
      BRep_Builder().Range(curved, face, 8.6e-10, 1);
    for (double z : {-100., 0., 100.})
    {
      bool converged = true;
      EXPECT_NEAR(BRepExt::faceMeasure(face, false, gp_Pnt(0, 0, z), &converged), 8. / 45, 3e-16);
      EXPECT_TRUE(converged);
      EXPECT_NEAR(
        BRepExt::faceMeasure(TopoDS::Face(face.Reversed()), false, gp_Pnt(0, 0, z), nullptr),
        -8. / 45,
        3e-16);
    }
  }
}

// With degree-nine Bezier poles X_8=a, X_9=Y_9=1 and all others
// zero, det(C,C',D)=9a*u^16. Its rectangle flux is exactly 3a/17.
// Eight Gauss points cannot integrate degree 16 exactly; nine can.
TEST(BRepAlgoExtShared, HighDegreePolynomialExtrusionRectangleFlux)
{
  NCollection_Array1<gp_Pnt> poles(1, 10);
  for (int i = 1; i <= 10; ++i)
    poles(i) = gp_Pnt(0, 0, 1);
  const double a = 1. / 9;
  poles(9)       = gp_Pnt(a, 0, 1);
  poles(10)      = gp_Pnt(1, 1, 1);
  const Handle(Geom_SurfaceOfLinearExtrusion) surface =
    new Geom_SurfaceOfLinearExtrusion(new Geom_BezierCurve(poles), gp::DZ());
  const auto face      = BRepBuilderAPI_MakeFace(surface, 0, 1, 0, 1, 1e-7).Face();
  bool       converged = true;
  EXPECT_NEAR(BRepExt::faceMeasure(face, false, gp_Pnt(), &converged), 3 * a / 17, 2e-17);
  EXPECT_TRUE(converged);
}

#include <Geom_BSplineCurve.hxx>
#include <BRepLib.hxx>
#include <BRepCheck_Analyzer.hxx>

// The periodic square carrier has g=1/3 on two of its four spans and
// zero on the others. The roof v=1+(u-shift)/4 integrates to one on
// these seam-crossing charts. A shortened linear trim has the same closure.
TEST(BRepAlgoExtShared, PeriodicPolynomialExtrusionFlux)
{
  NCollection_Array1<gp_Pnt> poles(1, 4);
  poles(1) = gp_Pnt(0, 0, 1);
  poles(2) = gp_Pnt(1, 0, 1);
  poles(3) = gp_Pnt(1, 1, 1);
  poles(4) = gp_Pnt(0, 1, 1);
  NCollection_Array1<double> knots(1, 5);
  NCollection_Array1<int>    mults(1, 5);
  for (int i = 1; i <= 5; ++i)
  {
    knots(i) = i - 1;
    mults(i) = 1;
  }
  const Handle(Geom_SurfaceOfLinearExtrusion) surface =
    new Geom_SurfaceOfLinearExtrusion(new Geom_BSplineCurve(poles, knots, mults, 1, true),
                                      gp::DZ());
  for (int shift : {0, 2, -2})
    for (bool gap : {false, true})
    {
      const std::array<gp_Pnt2d, 4> uv{gp_Pnt2d(shift, 0),
                                       gp_Pnt2d(shift + 4, 0),
                                       gp_Pnt2d(shift + 4, 2),
                                       gp_Pnt2d(shift, 1)};
      BRepBuilderAPI_MakeWire       wire;
      TopoDS_Edge                   top;
      for (int i = 0; i < 4; ++i)
      {
        NCollection_Array1<gp_Pnt2d> p(1, 2);
        p(1)            = uv[i];
        p(2)            = uv[(i + 1) % 4];
        const auto edge = BRepBuilderAPI_MakeEdge(new Geom2d_BezierCurve(p), surface, 0, 1).Edge();
        wire.Add(edge);
        if (i == 2)
          top = edge;
      }
      const auto face = BRepBuilderAPI_MakeFace(surface, wire.Wire(), true).Face();
      BRepLib::BuildCurves3d(face);
      if (gap)
        BRep_Builder().Range(top, face, 8.6e-10, 1);
      ASSERT_TRUE(BRepCheck_Analyzer(face).IsValid());
      bool converged = true;
      EXPECT_DOUBLE_EQ(BRepExt::faceMeasure(face, false, gp_Pnt(), &converged), 1);
      EXPECT_TRUE(converged);
    }
}
