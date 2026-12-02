// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepPatchExt_Fairness.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepLib.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <GeomAPI_PointsToBSplineSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <GCE2d_MakeSegment.hxx>
#include <NCollection_HArray1.hxx>
#include <gtest/gtest.h>
#include <iomanip>
#include <sstream>

namespace
{
using namespace BRepExt;
using BRepExtTest::session;
using Sheet = std::function<gp_Pnt(double, double)>;
using Curve = std::function<gp_Pnt(double)>;

TopoDS_Face onlyFace(const TopoDS_Shape& s)
{
  return TopoDS::Face(TopExp_Explorer(s, TopAbs_FACE).Current());
}

TopoDS_Edge through(const Curve& f, int count = 13)
{
  occ::handle<NCollection_HArray1<gp_Pnt>> pts = new NCollection_HArray1<gp_Pnt>(1, count);
  for (int i = 0; i < count; ++i)
    pts->SetValue(i + 1, f(i / (count - 1.0)));
  GeomAPI_Interpolate fit(pts, false, 1e-7);
  fit.Perform();
  return BRepBuilderAPI_MakeEdge(fit.Curve());
}

TopoDS_Face sheet(const Sheet& f, int rows)
{
  std::vector<double> data;
  for (int i = 0; i < rows; ++i)
    for (int j = 0; j < 5; ++j)
    {
      auto p = f(i / (rows - 1.0), j / 4.);
      data.insert(data.end(), {p.X(), p.Y(), p.Z()});
    }
  return onlyFace(get(session(), surfaceThroughGrid(session(), data, rows, 5, 1e-7).resultId));
}

TopoDS_Edge nearestEdge(const TopoDS_Face& f, const gp_Pnt& middle)
{
  double      best = HUGE_VAL;
  TopoDS_Edge result;
  for (TopExp_Explorer it(f, TopAbs_EDGE); it.More(); it.Next())
  {
    auto              edge = TopoDS::Edge(it.Current());
    BRepAdaptor_Curve curve(edge);
    const double      distance =
      middle.Distance(curve.Value((curve.FirstParameter() + curve.LastParameter()) / 2));
    if (distance < best)
    {
      best   = distance;
      result = edge;
    }
  }
  return result;
}

TopoDS_Face rectangle(const Sheet& f)
{
  NCollection_Array2<gp_Pnt> points(1, 41, 1, 41);
  for (int i = 0; i < 41; ++i)
    for (int j = 0; j < 41; ++j)
      points(i + 1, j + 1) = f(i / 40., j / 40.);
  GeomAPI_PointsToBSplineSurface interp;
  interp.Interpolate(points, Approx_IsoParametric);
  return BRepBuilderAPI_MakeFace(interp.Surface(), 1e-7);
}

TopoDS_Face polygonMaster(const std::vector<gp_XY>&                    plan,
                          const std::function<double(double, double)>& height)
{
  double x0 = plan[0].X(), x1 = x0, y0 = plan[0].Y(), y1 = y0;
  for (auto p : plan)
  {
    x0 = std::min(x0, p.X());
    x1 = std::max(x1, p.X());
    y0 = std::min(y0, p.Y());
    y1 = std::max(y1, p.Y());
  }
  NCollection_Array2<double> z(1, 49, 1, 49);
  const double               dx = (x1 - x0) / 48, dy = (y1 - y0) / 48;
  for (int i = 0; i < 49; ++i)
    for (int j = 0; j < 49; ++j)
      z(i + 1, j + 1) = height(x0 + dx * i, y0 + dy * j);
  GeomAPI_PointsToBSplineSurface interp;
  interp.Interpolate(z, x0, dx, y0, dy);
  auto                    s = interp.Surface();
  BRepBuilderAPI_MakeWire wire;
  for (size_t i = 0; i < plan.size(); ++i)
    wire.Add(BRepBuilderAPI_MakeEdge(
      GCE2d_MakeSegment(gp_Pnt2d(plan[i]), gp_Pnt2d(plan[(i + 1) % plan.size()])).Value(),
      s));
  TopoDS_Face result = BRepBuilderAPI_MakeFace(s, wire.Wire(), true);
  BRepLib::BuildCurves3d(result);
  return result;
}

struct Example
{
  FairnessRequest request;
  PatchControls   controls;
  double          flatness = -1;
  TopoDS_Face     reference;

  void strip(const Sheet& f, int count, int order = 2)
  {
    const auto support = sheet(f, count);
    request.sides.push_back({nearestEdge(support, f(0.5, 0)), support, order});
  }

  void rim(const Curve& c, int n = 13) { request.sides.push_back({through(c, n), {}, 0}); }

  void guide(const Curve& c, int n = 13) { request.guides.push_back(through(c, n)); }

  TopoDS_Face fill() const
  {
    std::vector<uint32_t> edges, supports, guides;
    std::vector<int>      orders;
    std::vector<double>   points;
    for (const auto& side : request.sides)
    {
      edges.push_back(store(session(), side.edge));
      supports.push_back(side.support.IsNull() ? 0 : store(session(), side.support));
      orders.push_back(side.order);
    }
    for (const auto& g : request.guides)
      guides.push_back(store(session(), g));
    for (const auto& p : request.points)
      points.insert(points.end(), {p.X(), p.Y(), p.Z()});
    auto options = controls;
    options.open = true;
    auto made    = patch(session(),
                         edges,
                         supports,
                         orders,
                         guides,
                         points,
                         0.001,
                         0.1,
                         0.05,
                         PatchMethod::Auto,
                         flatness,
                         options);
    return onlyFace(get(session(), made.evolution.resultId));
  }
};

Example wing(bool cambered)
{
  Example      e;
  const double chord = cambered ? 70 : 80, thick = cambered ? .15 : .12, bow = cambered ? .04 : 0;
  const double split = std::acos(1 - 2 * (cambered ? .7 : .72)), span = cambered ? 60 : 90,
               reach = cambered ? 10 : 8;
  for (int sign : {1, -1})
    for (int tail : {0, 1})
      e.strip(
        [=](double s, double t) {
          const double a = tail ? split + (M_PI - split) * s : split * s, x = (1 - std::cos(a)) / 2;
          const double h = 5 * thick * chord
                           * (.2969 * std::sqrt(x) - .126 * x - .3516 * x * x + .2843 * x * x * x
                              - .1036 * std::pow(x, 4));
          return gp_Pnt(chord * x * (1 - .25 * t),
                        -span * t,
                        (4 * bow * chord * x * (1 - x) + sign * h) * (1 - .25 * t));
        },
        25,
        tail ? 0 : 2);
  e.guide(
    [=](double s) {
      const double x = .1 + .8 * s;
      return gp_Pnt(chord * x, reach * std::sin(M_PI * x), 4 * bow * chord * x * (1 - x));
    },
    9);
  return e;
}

gp_Pnt cycle(int i, double x, double y, double z)
{
  return i == 0 ? gp_Pnt(x, y, z) : i == 1 ? gp_Pnt(y, z, x) : gp_Pnt(z, x, y);
}

Example junction()
{
  Example e;
  for (int i = 0; i < 3; ++i)
  {
    e.strip(
      [=](double s, double t) {
        return cycle(i, 50 * std::cos(s * M_PI / 2), 50 * std::sin(s * M_PI / 2), 100 + 60 * t);
      },
      17);
    e.strip(
      [=](double s, double t) {
        return cycle(i,
                     100 - 50 * std::cos(s * M_PI / 2),
                     -60 * t,
                     100 - 50 * std::sin(s * M_PI / 2));
      },
      17);
  }
  return e;
}

Example lifted(bool seat)
{
  Example            e;
  std::vector<gp_XY> plan;
  std::vector<gp_XY> dirs;
  for (int d : {90, 210, 330})
    dirs.emplace_back(std::cos(d * M_PI / 180), std::sin(d * M_PI / 180));
  if (seat)
    plan =
      {{0, -31}, {49.5, -31}, {68.2, -10}, {110, -10}, {110, 10}, {68.2, 10}, {49.5, 31}, {0, 31}};
  else
    for (const auto& a : dirs)
      for (int sign : {-1, 1})
        plan.push_back(a * 26 + gp_XY(-a.Y(), a.X()) * (12 * sign));
  auto height = [&](double x, double y) {
    if (seat)
    {
      double s = x / 110, w = 10 + 10.5 * (1 - std::tanh((s - .55) * 6));
      return 26 * (1 - .35 * std::pow(y / (1.5 * w), 2)) * (1 - .25 * std::pow(2 * s - 1, 2));
    }
    double value = 1;
    for (const auto& a : dirs)
      value *= 1
               - .5 * (1 + std::tanh((a.X() * x + a.Y() * y) / 14))
                   * std::exp(-std::pow((a.X() * y - a.Y() * x) / 14, 2));
    return 30 * std::sqrt(std::max(1e-9, 1 - value));
  };
  for (size_t i = 0; i < plan.size(); ++i)
  {
    const auto a = plan[i], d = plan[(i + 1) % plan.size()] - a;
    e.strip(
      [&](double s, double t) {
        auto p = a + d * s + gp_XY(d.Y(), -d.X()).Normalized() * ((seat ? 4 : 3.6) * t);
        return gp_Pnt(p.X(), p.Y(), height(p.X(), p.Y()));
      },
      seat ? 13 : 17);
  }
  e.reference = polygonMaster(plan, height);
  return e;
}

Example window()
{
  Example      e;
  const double h = 100 * M_PI / 180;
  auto on        = [](double a, double z) { return gp_Pnt(15 * std::sin(a), 15 * std::cos(a), z); };
  e.strip([&](double s, double t) { return on(-h + 2 * h * s, 20 + 10 * t); }, 25);
  e.strip([&](double s, double t) { return on(-h + 2 * h * s, 8 - 8 * t); }, 25);
  for (int sign : {1, -1})
    e.strip([&](double s, double t) { return on(sign * (h + .3 * t), 8 + 12 * s); }, 25);
  e.reference = BRepBuilderAPI_MakeFace(
    new Geom_CylindricalSurface(gp_Ax3(gp::Origin(), gp::DZ(), gp::DX()), 15),
    M_PI / 2 - h,
    M_PI / 2 + h,
    8,
    20,
    1e-7);
  return e;
}

Example canopy()
{
  Example e;
  auto    height = [](double x, double y) { return 22 * std::exp(-(x * x + y * y) / 2500); };
  std::vector<gp_XY> plan;
  for (int i = 0; i < 3; ++i)
  {
    const double a = 2 * M_PI * i / 3 + .4, c = std::cos(a), s = std::sin(a);
    auto         sheet = [&](double u, double t) {
      const double x = (50 + 14 * t) * c - 26 * (u - .5) * s,
                   y = (50 + 14 * t) * s + 26 * (u - .5) * c;
      return gp_Pnt(x, y, height(x, y));
    };
    e.strip(sheet, 9);
    for (double u : {0., 1.})
    {
      auto p = sheet(u, 0);
      plan.emplace_back(p.X(), p.Y());
    }
    e.guide(
      [&](double t) {
        const double r = 50 * (.08 + .8 * t);
        return gp_Pnt(r * c, r * s, height(r * c, r * s));
      },
      7);
  }
  const double x = 22.5 * std::cos(1.45), y = 22.5 * std::sin(1.45);
  e.request.points.emplace_back(x, y, height(x, y));
  e.reference = polygonMaster(plan, height);
  return e;
}

Example panel(const std::string& name)
{
  Example e;
  bool    bumper = name == "Bumper", network = name == "Network";
  auto    master = [=](double s, double t) {
    if (bumper)
      return gp_Pnt(120 * s, 50 * t, 14 * std::sin(M_PI * s) * (1 - .6 * t * t) + 6 * t);
    return gp_Pnt(100 * (s - .5),
                  60 * (t - .5) * (1 + .15 * std::cos(M_PI * s)),
                  30 * (1 - .45 * std::pow(2 * s - 1, 2)) * (1 - .6 * std::pow(2 * t - 1, 2))
                    * (1 + .1 * (2 * s - 1)));
  };
  const double end = bumper ? .5 : 1;
  auto         rim = [&](Example& r, double a, double b) {
    r.rim([&](double u) { return master(a + (b - a) * u, 0); });
    r.rim([&](double u) { return master(b, u); });
    r.rim([&](double u) { return master(b + (a - b) * u, 1); });
    r.rim([&](double u) { return master(a, 1 - u); });
  };
  rim(e, 0, end);
  e.guide([&](double u) { return master(end * .5, u); });
  e.guide([&](double u) { return master(end * u, .5); });
  if (network)
  {
    e.guide([&](double u) { return master(.25, .5 * u); }, 7);
    e.request.points.push_back(master(.75, .25));
    e.flatness      = .95;
    e.controls.quad = PatchQuad::On;
  }
  if (bumper)
  {
    auto first = e.fill();
    e          = Example();
    rim(e, .5, 1);
    auto edge              = nearestEdge(first, master(.5, .5));
    e.request.sides.back() = {edge, first, 2};
  }
  e.reference = rectangle([&](double s, double t) { return master(bumper ? .5 + .5 * s : s, t); });
  return e;
}

Example sidePanel()
{
  Example e;
  e.strip(
    [](double s, double t) {
      return gp_Pnt(90 * s,
                    10 * std::sin(M_PI * s) - 22 * t,
                    -.015 * std::pow(22 * t, 2) + 6.6 * t);
    },
    17);
  auto master = [](double s, double t) {
    return gp_Pnt(90 * s,
                  10 * std::sin(M_PI * s) + 11 * t,
                  -3.3 * t - .015 * std::pow(11 * t, 2) - (32 - 3.3 - .015 * 121) * t * t * t);
  };
  e.rim([&](double s) { return master(s, 1); });
  e.guide([&](double t) { return master(.5, .1 + .8 * t); }, 9);
  e.reference = rectangle(master);
  return e;
}

Example hull()
{
  Example e;
  auto    master = [](double s, double t) {
    const double w = std::sin(M_PI / 2 * s);
    return gp_Pnt(200 * s,
                  30 * std::pow(w, .8) * t,
                  18 * (t * t - 1) * std::sqrt(w) + 12 * (1 - s) * (1 - s));
  };
  for (int sign : {1, -1})
    e.rim([&](double s) { return master(s, sign); }, 17);
  e.guide([&](double s) { return master(.15 + .7 * s, 0); }, 17);
  e.request.points.push_back(master(.5, .5));
  e.reference = rectangle([&](double s, double t) { return master(s, 2 * t - 1); });
  return e;
}

TopoDS_Face plate(const gp_Pnt& a, const gp_Pnt& b, const gp_Pnt& c, const gp_Pnt& d)
{
  return BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakePolygon(a, b, c, d, true).Wire());
}

Example lip()
{
  Example e;
  e.strip(
    [](double s, double t) {
      return gp_Pnt(20 * std::cos(M_PI * (1 + s)), 20 * std::sin(M_PI * (1 + s)), -20 * t);
    },
    25);
  auto face = plate({-13, 0, 50}, {13, 0, 50}, {13, 22, 50}, {-13, 22, 50});
  e.request.sides.push_back({nearestEdge(face, {0, 0, 50}), face, 2});
  e.controls.quad = PatchQuad::On;
  return e;
}

Example plates()
{
  Example e;
  for (int i = 0; i < 3; ++i)
    for (int hand : {0, 1})
    {
      auto at = [&](double y, double w) { return hand ? cycle(i, w, y, 15) : cycle(i, 15, y, w); };
      const double end = i == 0 ? 76 : 46;
      auto         f   = plate(at(30, 0), at(end, 0), at(end, -15), at(30, -15));
      for (const auto& p : {at(30, -7.5), at((30 + end) / 2, 0)})
        e.request.sides.push_back({nearestEdge(f, p), f, 2});
    }
  return e;
}

struct Case
{
  const char* name;
  Example (*make)();
};

class FillExample : public testing::TestWithParam<Case>
{
};

TEST_P(FillExample, TrimmedFace)
{
  const std::string name     = GetParam().name;
  const Example     e        = GetParam().make();
  const bool        accepted = name != "Wing" && name != "Cambered" && name != "Junction";
  TopoDS_Face       face;
  try
  {
    face = e.fill();
  }
  catch (const Failure& failure)
  {
    if (accepted || (failure.reason != no_solution && failure.reason != unsupported_geometry))
      throw;
    RecordProperty("refusal", failure.message);
    return;
  }
  TopoDS_Face tangentReference;
  if (e.reference.IsNull()
      && std::any_of(e.request.sides.begin(), e.request.sides.end(), [](const auto& s) {
           return s.order == 2;
         }))
  {
    Example tangent = e;
    for (auto& s : tangent.request.sides)
      s.order = std::min(s.order, 1);
    try
    {
      tangentReference = tangent.fill();
    }
    catch (const Failure& failure)
    {
      RecordProperty("tangentRefusal", failure.message);
    }
  }
  std::optional<FillFairness> coarse;
  for (int grid : {256, 512})
  {
    const auto r       = measureFillFairness(face, e.request, grid);
    int        changes = 0, forced = 0, excess = -1;
    for (const auto& sec : r.sections)
      if (sec.changes - sec.forced > excess)
      {
        changes = sec.changes;
        forced  = sec.forced;
        excess  = changes - forced;
      }
    std::ostringstream row;
    row << std::setprecision(8) << r.size << " " << r.stripeIslands << " ";
    if (e.reference.IsNull())
      row << "NA";
    else
      row << fillStripeIslands(e.reference, face, grid);
    row << " " << r.ripplePatches << " " << r.rippleRms << " " << changes << " " << forced << " "
        << r.skinOverhang.value_or(0) << " " << r.symmetries << " " << r.symmetryShare << " ";
    if (r.finerFitShare)
      row << *r.finerFitShare;
    else
      row << "NA";
    if (r.outwardDegrees)
      row << " " << *r.outwardDegrees;
    else
      row << " NA";
    for (auto s : r.seams)
      row << " | " << s.side + 1 << " " << s.p95 << " " << s.missedLengthShare << " "
          << s.missedInCornerShare << " " << s.cornerLengthShare << " " << s.easedLengthShare << " "
          << s.missedInEaseShare;
    RecordProperty("grid" + std::to_string(grid), row.str());
    if (!tangentReference.IsNull())
      RecordProperty("tangentIslands" + std::to_string(grid),
                     fillStripeIslands(tangentReference, face, grid));
    if (e.request.guides.size() == 1)
    {
      BRepAdaptor_Curve guide(e.request.guides.front());
      for (const auto& section : r.sections)
      {
        bool longitudinal = true;
        for (int i = 0; i <= 8; ++i)
          longitudinal &=
            section.plane.Distance(guide.Value(
              guide.FirstParameter() + (guide.LastParameter() - guide.FirstParameter()) * i / 8))
            <= e.request.tolerance;
        if (longitudinal)
          RecordProperty("guideSection" + std::to_string(grid),
                         std::to_string(section.changes) + " " + std::to_string(section.forced));
      }
    }

    // A face that is delivered is within the two limits it is accepted on: nothing of it
    // leaves a supported positional edge outward, and its curvature is the supports' wherever
    // the bend asked is not released towards a corner.
    EXPECT_LE(r.outwardDegrees.value_or(0), e.request.g1Degrees);
    EXPECT_LE(r.skinOverhang.value_or(0), e.request.tolerance);
    for (const auto& seam : r.seams)
      EXPECT_LE(seam.missedLengthShare - seam.missedInEaseShare, 1. / grid) << seam.side;
    EXPECT_LT(r.symmetryShare, .001);
    if (coarse)
    {
      EXPECT_LE(std::abs(coarse->stripeIslands - r.stripeIslands), 1);
      EXPECT_LE(std::abs(coarse->ripplePatches - r.ripplePatches), 2);
      EXPECT_NEAR(coarse->rippleRms, r.rippleRms, .004);
      EXPECT_NEAR(coarse->skinOverhang.value_or(0), r.skinOverhang.value_or(0), .0002);
      EXPECT_NEAR(coarse->symmetryShare, r.symmetryShare, 2e-6);
    }
    coarse = r;
  }
}

const Case cases[] = {{"Wing", []() { return wing(false); }},
                      {"Cambered", []() { return wing(true); }},
                      {"Junction", junction},
                      {"Y", []() { return lifted(false); }},
                      {"Seat", []() { return lifted(true); }},
                      {"Cylinder", window},
                      {"Canopy", canopy},
                      {"Cover", []() { return panel("Cover"); }},
                      {"Network", []() { return panel("Network"); }},
                      {"Bumper", []() { return panel("Bumper"); }},
                      {"Side", sidePanel},
                      {"Hull", hull},
                      {"Lip", lip}};
INSTANTIATE_TEST_SUITE_P(BRepPatchExtFairness,
                         FillExample,
                         testing::ValuesIn(cases),
                         [](const auto& info) { return info.param.name; });

TEST(BRepPatchExtFairness, SixPlateArmSection)
{
  const auto  e = plates();
  TopoDS_Face face;
  try
  {
    face = e.fill();
  }
  catch (const Failure& failure)
  {
    EXPECT_TRUE(failure.reason == no_solution || failure.reason == unsupported_geometry);
    RecordProperty("sixPlateRefusal", failure.message);
    return;
  }
  const double along  = 30 + .45 * 46;
  const double change = fillSectionChange(face, {0, along, 15}, {15, along, 0}, {0, .2 * 46, 0});
  RecordProperty("armChangeShare", std::to_string(change));
  EXPECT_LE(change * std::hypot(15., 15.), .15);
}
} // namespace
