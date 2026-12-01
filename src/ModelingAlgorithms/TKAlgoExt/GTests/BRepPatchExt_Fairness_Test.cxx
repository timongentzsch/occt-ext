// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepPatchExt_Fairness.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRep_Tool.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <GeomConvert.hxx>
#include <Geom_BezierSurface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <TopoDS.hxx>
#include <TopExp_Explorer.hxx>
#include <gtest/gtest.h>
#include <sstream>
#include <iomanip>

namespace
{
using namespace BRepExt;

FairnessRequest rim(const TopoDS_Face& face, bool supported = false)
{
  FairnessRequest r;
  r.tolerance = 1e-6;
  for (TopExp_Explorer it(face, TopAbs_EDGE); it.More(); it.Next())
  {
    const auto e = TopoDS::Edge(it.Current());
    if (!BRep_Tool::Degenerated(e) && !BRep_Tool::IsClosed(e, face))
      r.sides.push_back({e, supported ? face : TopoDS_Face(), supported ? 2 : 0});
  }
  return r;
}

int changes(const FillFairness& a)
{
  int result = 0;
  for (auto s : a.sections)
    result = std::max(result, s.changes);
  return result;
}

TopoDS_Face patch(const occ::handle<Geom_Surface>& s, double u0, double u1, double v0, double v1)
{
  return BRepBuilderAPI_MakeFace(s, u0, u1, v0, v1, 1e-7);
}

TopoDS_Face ripple()
{
  // Six complete waves. On each half-period z is a cubic smoothstep between
  // alternating heights. z'' is linear with exactly one simple zero per half.
  const int                  half = 12, n = 3 * half + 1;
  NCollection_Array2<gp_Pnt> poles(1, n, 1, 2);
  for (int i = 0; i < n; ++i)
    for (int j = 1; j <= 2; ++j)
    {
      int k           = i / 3;
      int sign        = k % 2 ? -1 : 1;
      poles(i + 1, j) = {i / (n - 1.), double(j - 1), 0.001 * sign * (i % 3 == 2 ? -1 : 1)};
    }
  NCollection_Array1<double> u(1, half + 1), v(1, 2);
  NCollection_Array1<int>    mu(1, half + 1), mv(1, 2);
  for (int i = 0; i <= half; ++i)
  {
    u(i + 1)  = double(i) / half;
    mu(i + 1) = (i == 0 || i == half) ? 4 : 3;
  }
  v(1)  = 0;
  v(2)  = 1;
  mv(1) = mv(2) = 2;
  return patch(new Geom_BSplineSurface(poles, u, v, mu, mv, 3, 1), 0, 1, 0, 1);
}

// Regular cap over a unit square. Its projection is y=v+8u(1-u)v(1-v).
// Maximum excess beyond y=1 is 1/8, attained at (u,v)=(1/2,3/4).
TopoDS_Face bulge()
{
  NCollection_Array2<gp_Pnt> p(1, 3, 1, 3);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
    {
      const double b  = i == 1 && j == 1 ? .25 : 0;
      p(i + 1, j + 1) = {i * .5, j * .5 + 8 * b, b};
    }
  return patch(new Geom_BezierSurface(p), 0, 1, 0, 1);
}

// The side at y = 1 stands on a wall: the plane y = 1 below it.
FairnessRequest shoulder(const TopoDS_Face& face)
{
  auto r = rim(face);
  for (auto& s : r.sides)
  {
    BRepAdaptor_Curve e(s.edge);
    if (e.Value((e.FirstParameter() + e.LastParameter()) / 2).Y() > .99)
      s.support = patch(new Geom_Plane(gp_Ax3({0, 1, 0}, gp::DY(), gp::DX())), 0, 1, 0, 1);
  }
  return r;
}

void record(const std::string& label, const FillFairness& r)
{
  std::ostringstream out;
  out << std::setprecision(8) << r.size << " " << r.stripeIslands << " " << r.ripplePatches << " "
      << r.rippleRms << " " << changes(r) << " " << r.skinOverhang.value_or(0) << " "
      << r.outwardDegrees.value_or(0)
      << " " << r.symmetries << " " << r.symmetryShare;
  testing::Test::RecordProperty(label, out.str());
}

TEST(BRepPatchExtFairness, ElementaryNormalFields)
{
  const gp_Ax3 axes(gp::Origin(), gp::DZ());
  auto         plane    = patch(new Geom_Plane(axes), -2, 2, -1, 1);
  auto         cylinder = patch(new Geom_CylindricalSurface(axes, 3), -1.1, 1.1, -1, 1);
  auto         cone     = patch(new Geom_ConicalSurface(axes, .35, 3), -1, 1, -1, 1);
  auto         sphere   = patch(new Geom_SphericalSurface(axes, 3), -M_PI, M_PI, .5, M_PI / 2);
  auto         torus    = patch(new Geom_ToroidalSurface(axes, 5, 2), -1.3, 1.3, -.7, 1.9);
  NCollection_Array2<gp_Pnt> poles(1, 2, 1, 2);
  for (int i : {0, 1})
    for (int j : {0, 1})
      poles(i + 1, j + 1) = {2 * i - 1., 2 * j - 1., .3 * (2 * i - 1) * (2 * j - 1)};
  auto saddle = patch(new Geom_BezierSurface(poles), 0, 1, 0, 1);
  for (const auto& [name, f] :
       std::vector<std::pair<std::string, TopoDS_Face>>{{"Plane", plane},
                                                        {"Cylinder", cylinder},
                                                        {"Cone", cone},
                                                        {"Sphere", sphere},
                                                        {"Torus", torus},
                                                        {"Saddle", saddle},
                                                        {"Ripple", ripple()}})
  {
    SCOPED_TRACE(name);
    for (int n : {256, 512})
    {
      auto request = rim(f);
      if (name == "Sphere")
        request.points.emplace_back(0, 0, 3);
      auto r = measureFillFairness(f, request, n);
      record(name + std::to_string(n), r);
      EXPECT_EQ(r.stripeIslands, 0);
      if (name == "Plane" || name == "Cylinder" || name == "Sphere")
      {
        EXPECT_EQ(r.ripplePatches, 0);
        EXPECT_LT(r.rippleRms, 1e-10);
        EXPECT_EQ(changes(r), 0);
      }
      if (name == "Ripple")
      {
        EXPECT_EQ(changes(r), 12);
        EXPECT_GT(r.rippleRms, 0.01);
        EXPECT_EQ(r.ripplePatches, 11);
      }
      EXPECT_FALSE(r.skinOverhang);
      EXPECT_FALSE(r.finerFitShare.has_value());
    }
  }
}

TEST(BRepPatchExtFairness, OverhangAndSymmetryInModelSpace)
{
  const auto f       = bulge();
  const auto request = shoulder(f);
  const auto base    = measureFillFairness(f, request, 128);
  // The cap stands 1/8 beyond the wall and leaves it outward at a slope of 4.
  ASSERT_TRUE(base.skinOverhang && base.outwardDegrees);
  EXPECT_NEAR(*base.skinOverhang, .125, .0004);
  EXPECT_NEAR(*base.outwardDegrees, std::atan(4.) * 180 / M_PI, .01);
  EXPECT_EQ(base.symmetries, 1);
  EXPECT_LT(base.symmetryShare, 1e-7);
  EXPECT_GT(base.stripeIslands, 0);
  gp_Trsf turn, scale, mirror, shift;
  turn.SetRotation(gp_Ax1(gp::Origin(), gp_Dir(1, 2, 3)), .73);
  scale.SetScale(gp::Origin(), 7);
  mirror.SetMirror(gp_Ax2(gp::Origin(), gp::DX()));
  shift.SetTranslation(gp_Vec(18, -39, 7));
  for (const auto& t : {turn, mirror, shift * scale * turn * mirror})
  {
    BRepBuilderAPI_Transform move(f, t, true);
    auto                     moved = TopoDS::Face(move.Shape());
    auto                     r     = request;
    r.tolerance *= std::abs(t.ScaleFactor());
    for (auto& side : r.sides)
    {
      side.edge = TopoDS::Edge(move.ModifiedShape(side.edge));
      if (!side.support.IsNull())
        side.support = TopoDS::Face(BRepBuilderAPI_Transform(side.support, t, true).Shape());
    }
    std::reverse(r.sides.begin(), r.sides.end());
    auto read = measureFillFairness(moved, r, 128);
    EXPECT_EQ(read.stripeIslands, base.stripeIslands);
    EXPECT_EQ(read.ripplePatches, base.ripplePatches);
    EXPECT_NEAR(read.rippleRms, base.rippleRms, 1e-8);
    EXPECT_EQ(changes(read), changes(base));
    EXPECT_EQ(read.symmetries, base.symmetries);
    EXPECT_NEAR(read.symmetryShare, base.symmetryShare, 1e-7);
    ASSERT_TRUE(read.outwardDegrees && read.skinOverhang);
    EXPECT_NEAR(*read.outwardDegrees, *base.outwardDegrees, 1e-7);
    EXPECT_NEAR(*read.skinOverhang, std::abs(t.ScaleFactor()) * *base.skinOverhang, 1e-7);
  }
}

TEST(BRepPatchExtFairness, RationalReparametrizationAndRefinementDistance)
{
  const gp_Ax3 axes(gp::Origin(), gp::DZ());
  auto         cylinder = new Geom_CylindricalSurface(axes, 3);
  auto         round    = patch(cylinder, -1.2, 1.2, -1., 1.);
  auto         rational = GeomConvert::SurfaceToBSplineSurface(
    new Geom_RectangularTrimmedSurface(cylinder, -1.2, 1.2, -1., 1.));
  rational->ExchangeUV();
  auto       spline  = BRepBuilderAPI_MakeFace(rational, 1e-8).Face();
  const auto request = rim(round, true);
  auto       a       = measureFillFairness(round, request, 64, spline),
             b       = measureFillFairness(spline, request, 64, round);
  EXPECT_EQ(a.stripeIslands, b.stripeIslands);
  EXPECT_EQ(a.ripplePatches, b.ripplePatches);
  EXPECT_NEAR(a.rippleRms, b.rippleRms, 1e-10);
  EXPECT_EQ(changes(a), changes(b));
  EXPECT_NEAR(a.symmetryShare, b.symmetryShare, 1e-7);
  EXPECT_EQ(a.symmetries, b.symmetries);
  EXPECT_EQ(a.skinOverhang, b.skinOverhang);
  ASSERT_TRUE(a.finerFitShare && b.finerFitShare);
  EXPECT_LT(*a.finerFitShare, 1e-7);
  EXPECT_LT(*b.finerFitShare, 1e-7);
  for (const auto& s : b.seams)
  {
    EXPECT_LT(s.p95, 1e-8);
    EXPECT_EQ(s.missedLengthShare, 0);
    EXPECT_EQ(s.cornerLengthShare, 0);
  }
  auto    bottom = patch(new Geom_Plane(axes), -2, 2, -1, 1);
  gp_Trsf shift;
  shift.SetTranslation(gp_Vec(0, 0, .25));
  auto top      = TopoDS::Face(BRepBuilderAPI_Transform(bottom, shift, true).Shape());
  auto separate = measureFillFairness(bottom, rim(bottom), 32, top);
  ASSERT_TRUE(separate.finerFitShare);
  EXPECT_NEAR(*separate.finerFitShare, .25 / std::sqrt(20.), 1e-10);
}

TEST(BRepPatchExtFairness, TrueSupportAndCornerFootprints)
{
  const auto f = patch(new Geom_Plane(gp::XOY()), 0, 10, 0, 4);
  auto       r = rim(f, true);
  r.tolerance  = .002;
  auto round = patch(new Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, 0, 10), gp::DX(), -gp::DZ()), 10),
                     0,
                     .4,
                     0,
                     10);
  TopoDS_Edge generator;
  for (const auto& s : rim(round).sides)
  {
    BRepAdaptor_Curve c(s.edge);
    if (c.Value((c.FirstParameter() + c.LastParameter()) / 2).Distance(gp_Pnt(5, 0, 0)) < 1e-8)
      generator = s.edge;
  }
  ASSERT_FALSE(generator.IsNull());
  for (auto& s : r.sides)
  {
    BRepAdaptor_Curve c(s.edge);
    if (c.Value((c.FirstParameter() + c.LastParameter()) / 2).Distance(gp_Pnt(5, 0, 0)) < 1e-8)
      s = {generator, round, 2};
  }
  auto result = measureFillFairness(f, r, 256);
  ASSERT_EQ(result.seams.size(), 4u);
  gp_Trsf scale, mirror;
  mirror.SetMirror(gp_Ax2({3, 7, -1}, gp_Dir(1, 2, 3)));
  scale.SetScale(gp::Origin(), 2.5);
  const gp_Trsf            transform = scale * mirror;
  BRepBuilderAPI_Transform flatMove(f, transform, true), roundMove(round, transform, true);
  auto                     movedRequest = r;
  movedRequest.tolerance *= 2.5;
  for (auto& side : movedRequest.sides)
  {
    auto& move   = side.support.IsSame(round) ? roundMove : flatMove;
    side.edge    = TopoDS::Edge(move.ModifiedShape(side.edge));
    side.support = TopoDS::Face(move.Shape());
  }
  std::reverse(movedRequest.sides.begin(), movedRequest.sides.end());
  auto moved = measureFillFairness(TopoDS::Face(flatMove.Shape()), movedRequest, 512);
  ASSERT_EQ(moved.seams.size(), result.seams.size());
  for (size_t i = 0; i < result.seams.size(); ++i)
  {
    const auto &a = result.seams[i], &b = moved.seams[result.seams.size() - 1 - i];
    EXPECT_NEAR(a.p95, b.p95, 1e-9);
    EXPECT_NEAR(a.missedLengthShare, b.missedLengthShare, 1. / 256);
    EXPECT_NEAR(a.missedInCornerShare, b.missedInCornerShare, 2. / 256);
    EXPECT_NEAR(a.easedLengthShare, b.easedLengthShare, 2. / 256);
    EXPECT_NEAR(a.missedInEaseShare, b.missedInEaseShare, 2. / 256);
  }
  for (const auto& s : result.seams)
  {
    if (r.sides[s.side].support.IsSame(round))
    {
      EXPECT_NEAR(s.p95, 1, 1e-9);
      EXPECT_NEAR(s.missedLengthShare, 1, 1e-9);
      EXPECT_NEAR(s.missedInCornerShare, .04, 2. / 256);
      EXPECT_EQ(s.missedInCornerShare, s.cornerLengthShare);
    }
    else
    {
      EXPECT_LT(s.p95, 1e-10);
      EXPECT_EQ(s.missedLengthShare, 0);
    }
  }
  gp_Trsf up;
  up.SetTranslation(gp_Vec(0, 0, .25));
  const auto shifted = TopoDS::Face(BRepBuilderAPI_Transform(f, up, true).Shape());
  auto       skew    = measureFillFairness(shifted, rim(f), 64);
  EXPECT_NEAR(skew.symmetryShare, .5 / std::sqrt(116.), 1e-8);
}

TEST(BRepPatchExtFairness, SupportStationOutsideTrimReadsTheBoundaryJet)
{
  // z = x^3 has zero curvature at x = 0. Its continuation changes curvature
  // immediately outside the delivered face, within the positional tolerance.
  NCollection_Array2<gp_Pnt> poles(1, 4, 1, 2);
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 2; ++j)
      poles(i + 1, j + 1) = {i / 3. - .5, double(j), i % 2 ? .125 : -.125};
  auto face         = patch(new Geom_BezierSurface(poles), .5, 1, 0, 1);
  auto plane        = patch(new Geom_Plane(gp::XOY()), -1, -.001, 0, 1);
  auto request      = rim(face);
  request.tolerance = .002;
  for (auto& side : request.sides)
  {
    BRepAdaptor_Curve c(side.edge);
    if (c.Value((c.FirstParameter() + c.LastParameter()) / 2).Distance({0, .5, 0}) > 1e-8)
      continue;
    for (const auto& adjacent : rim(plane).sides)
    {
      BRepAdaptor_Curve a(adjacent.edge);
      if (a.Value((a.FirstParameter() + a.LastParameter()) / 2).Distance({-.001, .5, 0}) < 1e-8)
        side = {adjacent.edge, plane, 2};
    }
  }
  auto result = measureFillFairness(face, request, 32);
  ASSERT_EQ(result.seams.size(), 1u);
  EXPECT_LT(result.seams.front().p95, 1e-6);
  EXPECT_EQ(result.seams.front().missedLengthShare, 0);
}

TEST(BRepPatchExtFairness, NonlinearParametersPreserveInteriorDefects)
{
  const auto                 f = bulge();
  const auto                 s = occ::down_cast<Geom_BezierSurface>(BRep_Tool::Surface(f));
  NCollection_Array2<double> weights(1, 3, 1, 3);
  for (int i = 1; i <= 3; ++i)
    for (int j = 1; j <= 3; ++j)
      weights(i, j) = std::pow(2., i - 1) * std::pow(.65, j - 1);
  // The rational weights compose the original two parameters with independent
  // fractional-linear maps. All points of the face and its four edges stay put.
  auto rational = new Geom_BezierSurface(s->Poles(), weights);
  auto changed  = patch(rational, 0, 1, 0, 1);
  auto request  = shoulder(f);
  auto a        = measureFillFairness(f, request, 512);
  auto b        = measureFillFairness(changed, request, 512);
  record("Polynomial512", a);
  record("Rational512", b);
  EXPECT_LE(std::abs(a.stripeIslands - b.stripeIslands), 1);
  EXPECT_EQ(a.ripplePatches, b.ripplePatches);
  EXPECT_NEAR(a.rippleRms, b.rippleRms, .001);
  EXPECT_EQ(changes(a), changes(b));
  EXPECT_EQ(a.symmetries, b.symmetries);
  ASSERT_TRUE(a.skinOverhang && b.skinOverhang);
  EXPECT_NEAR(*a.skinOverhang, *b.skinOverhang, .0004);
  EXPECT_NEAR(a.symmetryShare, b.symmetryShare, 1e-7);
}

TEST(BRepPatchExtFairness, FullLengthGuidePrescribesTheSectionInflections)
{
  const auto f = ripple();
  auto       r = rim(f);
  r.guides.push_back(BRepBuilderAPI_MakeEdge(BRep_Tool::Surface(f)->VIso(.5), 0, 1));
  auto read  = measureFillFairness(f, r, 256);
  bool found = false;
  for (const auto& section : read.sections)
    if (section.plane.Distance(gp_Pnt(.1, .5, 0)) < 1e-8
        && section.plane.Distance(gp_Pnt(.9, .5, 0)) < 1e-8)
    {
      found = true;
      EXPECT_EQ(section.changes, 12);
      EXPECT_EQ(section.forced, 12);
    }
  EXPECT_TRUE(found);
}

TEST(BRepPatchExtFairness, SectionChangeOnStraightArms)
{
  // (x^4-6 h^2 x^2+5 h^4)/(8 h^3) on [-h,h]. These Bernstein ordinates
  // give slopes +1,-1, zero endpoint curvature, and middle curvature -3/(2h).
  const double               h = 15 / std::sqrt(2.);
  NCollection_Array2<gp_Pnt> poles(1, 5, 1, 2);
  for (int j = 0; j < 2; ++j)
    for (int i = 0; i < 5; ++i)
    {
      const double heights[] = {0, .5, 1., .5, 0};
      poles(i + 1, j + 1)    = {-h + i * h / 2, 50. * j, h * heights[i]};
    }
  auto arm = patch(new Geom_BezierSurface(poles), 0, 1, 0, 1);
  EXPECT_NEAR(fillSectionChange(arm, {-h, 20, 0}, {h, 20, 0}, {0, 10, 0}), 0, 1e-8);
  auto slope =
    patch(new Geom_Plane(gp_Ax3(gp::Origin(), gp_Dir(0, -1, 1), gp::DX())), -20, 20, -20, 20);
  EXPECT_NEAR(fillSectionChange(slope, {-4, 2, 0}, {4, 2, 0}, {0, 3, 0}),
              3 / std::sqrt(2.) / 8,
              1e-8);
}
} // namespace
