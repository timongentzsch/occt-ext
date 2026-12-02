// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

// Over a chart of the loop's own: a fill that is a height over no plane, fitted over the loop
// spanned by a disc and laid flat (see BRepPatchExt_Chart.hxx).

#include <BRepPatchExt_Fill.hxx>
#include <GeomAlgoExt_ModelTolerance.hxx>
#include <GeomAlgoExt_PatchRim.hxx>

#include <BRepAlgoExt_PatchFlow.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <GeomAlgoExt_Phase.hxx>

#include <BRepAdaptor_Surface.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <BRepTools.hxx>
#include <Geom2dAPI_Interpolate.hxx>
#include <Geom2d_BSplineCurve.hxx>

#include <tuple>

namespace BRepExt::patch_fill
{
namespace
{

//! How far beside an edge, as a share of the diagonal of its face's parameters, the face is
//! looked for on either side of it. Chosen.
constexpr double sideProbe = 1e-4;

//! The places along a guide that the loop's chart is drawn through (see proxyChart).
constexpr int guidePins = 32;
// Active contacts can move after solving on the preceding contacts.
constexpr int placeRoundsEnvelope = 10;

//! The places the loop is spanned by round it for its chart (see proxyChart): the disc inside
//! has about a tenth of the square of that many nodes.
constexpr int chartPlaces = 160;

//! How full a section stands on a tangent side of a planar rim that its neighbours stand on as
//! walls: the bend of the fill across the side, as a share of the bend of the largest ball that
//! touches the neighbour there and lies inside the rim. One is a half revolution's. Chosen:
//! the section of the rounded reference caps, a cubic's half circle.
constexpr double fullness = 0.75;

//! The places along a side that its leaving speed is read at, the most that the speed is
//! changed by either way, and how nearly two nets of the ladder must agree on it before it is
//! used: a twentieth of the speed is a tenth of the bend.
constexpr int    pacePlaces = 256;
constexpr double mostPace = 2, pacedWithin = 0.05;

//! Which way along N x T, N the face's normal and T the side's tangent, a fill leaves a side it
//! is to be tangent to: away from the face, which lies to one side of the edge in the face's own
//! parameters. Zero where nothing is asked or that side is not found.
double leaving(const Side& side)
{
  if (side.free || side.order < 1 || side.support.IsNull())
    return 0;
  double     first, last;
  const auto onFace = BRep_Tool::CurveOnSurface(side.edge, side.support, first, last);
  if (onFace.IsNull())
    return 0;
  gp_Pnt2d uv;
  gp_Vec2d along;
  onFace->D1(side.parameter(0.5), uv, along);
  if (!(along.Magnitude() > 0))
    return 0;
  double u0, u1, v0, v1;
  BRepTools::UVBounds(side.support, u0, u1, v0, v1);
  const gp_Vec2d left =
    gp_Vec2d(-along.Y(), along.X()).Normalized() * (sideProbe * std::hypot(u1 - u0, v1 - v0));
  gp_Pnt point;
  gp_Vec su, sv;
  BRepAdaptor_Surface(side.support).D1(uv.X(), uv.Y(), point, su, sv);
  const gp_Vec across = side.faceJet(0.5).n.Crossed(side.tangent(0.5));
  for (const double sign : {1.0, -1.0})
  {
    const gp_Vec2d way = left * sign;
    if (BRepClass_FaceClassifier(side.support, uv.Translated(way), Precision::PConfusion()).State()
        == TopAbs_IN)
      return (su * way.X() + sv * way.Y()).Dot(across) > 0 ? -1 : 1;
  }
  return 0;
}

//! The fractions of a side at `pieces` even steps of its length, from its start to its end.
std::vector<double> evenSteps(const Side& side, int pieces)
{
  const int           fine = 16 * pieces;
  std::vector<double> length(fine + 1, 0);
  gp_Pnt              before = side.at(0);
  for (int i = 1; i <= fine; ++i)
  {
    const gp_Pnt here = side.at(static_cast<double>(i) / fine);
    length[i]         = length[i - 1] + before.Distance(here);
    before            = here;
  }
  std::vector<double> out{0};
  for (int k = 1; k < pieces; ++k)
  {
    const double want = length[fine] * k / pieces;
    const size_t i    = std::upper_bound(length.begin(), length.end(), want) - length.begin() - 1;
    const double part =
      length[i + 1] > length[i] ? (want - length[i]) / (length[i + 1] - length[i]) : 0;
    out.push_back((i + part) / fine);
  }
  out.push_back(1);
  return out;
}

//! A pcurve through the chart stations, retaining their parameters.
occ::handle<Geom2d_BSplineCurve> chartCurve(const std::vector<gp_XY>&  places,
                                            const std::vector<double>& parameters,
                                            double                     tolerance)
{
  const int                                        count = static_cast<int>(places.size());
  const occ::handle<NCollection_HArray1<gp_Pnt2d>> points =
    new NCollection_HArray1<gp_Pnt2d>(1, count);
  const occ::handle<NCollection_HArray1<double>> at = new NCollection_HArray1<double>(1, count);
  for (int i = 0; i < count; ++i)
  {
    points->SetValue(i + 1, gp_Pnt2d(places[i]));
    at->SetValue(i + 1, parameters[i]);
  }
  Geom2dAPI_Interpolate through(points, at, false, tolerance);
  through.Perform();
  if (!through.IsDone())
    fail(op, no_solution, "a side of the loop has no curve in its chart");
  return through.Curve();
}

//! The Favard constant that bounds the best approximation of degree p splines on even knots of span
//! h: no more than K (h / pi)^(p + 1 - k) |f^(p + 1)| for the k-th derivative, K between 1 and
//! pi / 2 (Favard 1937; de Boor, A Practical Guide to Splines, 2001, XII). The larger is taken.
constexpr double favard = M_PI / 2;

//! A cost forecast using the higher derivatives of the osculating circle as a surrogate.
//! Those derivatives are not bounded by curvature for a general surface or chart. This is
//! a computation policy, not an approximation theorem or a necessary pole-count bound.
double netSpacing(double bend, int order, int degree, const Limits& limits)
{
  if (!(bend > 0))
    return HUGE_VAL;
  double span =
    M_PI * std::pow(fitShare * limits.g0 / (favard * std::pow(bend, degree)), 1.0 / (degree + 1));
  if (order > 0)
    span = std::min(
      span,
      M_PI * std::pow(fitShare * std::sin(limits.g1 * M_PI / 180) / favard, 1.0 / degree) / bend);
  if (order > 1)
    span =
      std::min(span, M_PI * std::pow(fitShare * limits.g2 / favard, 1.0 / (degree - 1)) / bend);
  return span;
}

//! The span each node of `chart` asks of a net (netSpacing): inside, by how the disc bends
//! there; along the rim, by how the side's curve and its face bend, to the order the side asks.
//! `steps` are the fractions of each side at the rim's nodes, from `firstNode` of the side on.
std::vector<double> nodeSpacing(const Asked&                            asked,
                                const ConformalChart&                   chart,
                                const std::vector<std::vector<double>>& steps,
                                const std::vector<size_t>&              firstNode,
                                int                                     degree)
{
  const size_t              count = asked.sides.size();
  const std::vector<double> bends = nodeBends(chart);
  std::vector<double>       spacing(chart.point.size());
  for (size_t i = 0; i < spacing.size(); ++i)
    spacing[i] = std::min(asked.size, netSpacing(bends[i], 0, degree, asked.limits));
  for (size_t s = 0; s < count; ++s)
  {
    const Side& side = asked.sides[s];
    for (size_t j = 0; j < steps[s].size(); ++j)
    {
      const size_t node = j + 1 < steps[s].size() ? firstNode[s] + j : firstNode[(s + 1) % count];
      const double f    = steps[s][j];
      // The side's bend from the circle through its places beside this one, at even steps of its
      // length: its parameter may slow to nothing (a trailing edge) where its derivatives say
      // nothing of the bend, and a corner, at a side's end, is no bend.
      double curve = 0;
      if (steps[s].size() >= 3)
      {
        const size_t middle = std::clamp<size_t>(j, 1, steps[s].size() - 2);
        const gp_Pnt before = side.at(steps[s][middle - 1]), here = side.at(steps[s][middle]),
                     after = side.at(steps[s][middle + 1]);
        const double product =
          before.Distance(here) * here.Distance(after) * before.Distance(after);
        if (product > 0)
          curve = 2 * gp_Vec(here, before).Crossed(gp_Vec(here, after)).Magnitude() / product;
      }
      const double face =
        side.order > 0 ? sharpest(side.faceJet(std::clamp(f, cornerInset, 1 - cornerInset))) : 0;
      spacing[node] =
        std::min({spacing[node],
                  netSpacing(std::max({curve, face, bends[node]}), 0, degree, asked.limits),
                  netSpacing(std::max(face, bends[node]), side.order, degree, asked.limits)});
    }
  }
  return spacing;
}

//! Whether the spans a net over the chart needs at least make more poles than a net free in
//! space is let have: each way, over the chart's extent, the span each node asks as the chart
//! stretches it there, the finest across the other way.
bool tooManyPoles(const ConformalChart& chart, const std::vector<double>& spacing, int degree)
{
  const std::vector<double> stretch = nodeStretch(chart);
  constexpr int             bins    = 256;
  const auto                needed  = [&](int way, double from, double to) {
    std::vector<double> span(bins, HUGE_VAL);
    for (size_t i = 0; i < chart.flat.size(); ++i)
    {
      const int bin =
        std::clamp(static_cast<int>((chart.flat[i].Coord(way) - from) / (to - from) * bins),
                   0,
                   bins - 1);
      span[bin] = std::min(span[bin], spacing[i] * stretch[i]);
    }
    double spans = 0;
    for (const double one : span)
      if (std::isfinite(one))
        spans += (to - from) / bins / one;
    return std::max(fewestSpans, static_cast<int>(std::ceil(spans)));
  };
  const auto [low, high] = boundsOf(chart.flat);
  const gp_XY margin     = (high - low) * marginShare;
  const int   spansU     = needed(1, low.X() - margin.X(), high.X() + margin.X()),
              spansV     = needed(2, low.Y() - margin.Y(), high.Y() + margin.Y());
  const int   limit      = std::end(ladder)[-1] + degree;
  return (static_cast<double>(spansU) + degree) * (static_cast<double>(spansV) + degree)
         > limit * limit;
}

// Blow up a pointed end in the long direction of the rim chart. Over each
// section, physical y = apex.y + (v - apex.y) * w(u). The scale vanishes
// linearly at the tip and approaches one without a transition station.
struct ConeEnd
{
  size_t side;
  gp_XY  apex;
  gp_Pnt point;
  double reach, sense;

  std::array<double, 3> scale(double u) const
  {
    const double d = (u - apex.X()) * sense / reach;
    const double q = 1 / (1 + d);
    return {d * q, sense * q * q / reach, -2 * q * q * q / (reach * reach)};
  }

  gp_XY map(const gp_XY& at, double slope = 0) const
  {
    const auto [w, first, second] = scale(at.X());
    return {at.X(), apex.Y() + (std::abs(w) > vanishing ? (at.Y() - apex.Y()) / w : slope / first)};
  }
};

std::optional<ConeEnd> pointedEnd(const Asked&              asked,
                                  const Frame&              frame,
                                  const std::vector<gp_XY>& loop)
{
  const auto [low, high] = boundsOf(loop);
  for (size_t i = 0; i < asked.sides.size(); ++i)
  {
    const auto& a = asked.sides[(i + asked.sides.size() - 1) % asked.sides.size()];
    const auto& b = asked.sides[i];
    if (a.free || b.free || (a.order > 0) != (b.order > 0))
      continue;
    if (a.order > 0
        && a.faceJet(1 - cornerInset).n.Crossed(b.faceJet(cornerInset).n).Magnitude()
             <= std::sin(asked.limits.g1 * M_PI / 180))
      continue;
    const gp_Pnt point = b.at(0);
    const gp_XY  apex  = frame.project(point);
    // Measure the opening at the distance the input tolerance resolves.
    const double f = std::sqrt(asked.limits.g0 / std::max(a.length, b.length));
    const gp_Vec l(point, a.at(1 - f)), r(point, b.at(f));
    if (l.Dot(r) <= 0
        || l.Crossed(r).Magnitude()
             <= std::sin(asked.limits.g1 * M_PI / 180) * l.Magnitude() * r.Magnitude())
      continue;
    const double sense = std::abs(apex.X() - low.X()) < std::abs(apex.X() - high.X()) ? 1 : -1;
    if (std::abs(apex.X() - (sense > 0 ? low.X() : high.X())) > asked.limits.g0)
      continue;
    const double reach =
      sense
      * (sense > 0 ? std::min(frame.project(a.at(0)).X(), frame.project(b.at(1)).X()) - apex.X()
                   : std::max(frame.project(a.at(0)).X(), frame.project(b.at(1)).X()) - apex.X());
    if (reach <= asked.limits.g0)
      continue;
    const auto leaves = [&](const gp_Pnt& q) {
      const gp_Vec delta(point, q);
      const double d = delta.Dot(frame.x) * sense;
      return d > 0 && d < reach
             && std::abs(delta.Dot(frame.z))
                  > std::max(asked.limits.g0,
                             delta.Magnitude() * std::sin(asked.limits.g1 * M_PI / 180));
    };
    bool outside = std::any_of(asked.points.begin(), asked.points.end(), leaves);
    for (const Side& guide : asked.guides)
      outside |= leaves(guide.at(0)) || leaves(guide.at(1));
    if (outside)
      return ConeEnd{i, apex, point, reach, sense};
  }
  return {};
}

//! The fill over a chart of the loop's own once the chart is made: the sides, guides and points
//! laid into it, and a net that starts as the coarsest of the ladder over the chart.
class DiscFill
{
public:
  DiscFill(const Asked&                            asked,
           const Frame&                            frame,
           const ConformalChart&                   chart,
           const std::vector<std::vector<double>>& steps,
           const std::vector<size_t>&              firstNode,
           const std::vector<double>&              sign,
           size_t                                  rimNodes,
           int                                     degree,
           bool                                    planar,
           std::optional<ConeEnd>                  end)
      : asked(asked),
        frame(frame),
        chart(chart),
        count(asked.sides.size()),
        sign(sign),
        degree(degree),
        planar(planar),
        layout(count),
        endTraces(count),
        loop(chart.flat.begin(), chart.flat.begin() + rimNodes),
        cone(std::move(end)),
        within(loop, 0)
  {
    for (size_t s = 0; s < count; ++s)
    {
      if (planar)
      {
        const Side& side = asked.sides[s];
        layout[s]        = [this, &side, &frame, &asked](double t) {
          const auto at = frame.project(side.curve->Value(t));
          if (!cone)
            return at;
          if (std::abs(at.X() - cone->apex.X()) > vanishing * asked.size)
            return cone->map(at);
          const double into  = std::abs(t - side.from) < std::abs(t - side.to) ? 1.e-4 : 1 - 1.e-4;
          const gp_XY  delta = frame.project(side.at(into)) - cone->apex;
          return cone->map(cone->apex, delta.Y() / delta.X());
        };
        continue;
      }
      std::vector<gp_XY> places;
      for (size_t k = 0; k + 1 < steps[s].size(); ++k)
        places.push_back(chart.flat[firstNode[s] + k]);
      places.push_back(chart.flat[firstNode[(s + 1) % count]]);
      const auto  curve = chartCurve(places, steps[s], tolerance::exactLength * asked.size);
      const Side& side  = asked.sides[s];
      layout[s]         = [curve, &side](double t) {
        return curve->Value((t - side.from) / (side.to - side.from)).XY();
      };
    }
    if (cone)
    {
      // At a collapsed end, distance in space cannot distinguish neighbouring
      // angular parameters. Keep both incident traces in the fitting chart.
      for (size_t s : {cone->side, (cone->side + count - 1) % count})
      {
        const auto&  side  = asked.sides[s];
        const double first = std::min(side.from, side.to), last = std::max(side.from, side.to);
        for (int samples = 2 * (places - 1);; samples *= 2)
        {
          std::vector<gp_XY>  points;
          std::vector<double> parameters;
          for (int i = 0; i <= samples; ++i)
          {
            const double t = first + (last - first) * i / samples;
            parameters.push_back(t);
            points.push_back(layout[s](t));
          }
          endTraces[s] = chartCurve(points, parameters, Precision::PConfusion());
          double error = 0;
          for (int i = 0; i < samples; ++i)
          {
            const double t = .5 * (parameters[i] + parameters[i + 1]);
            error = std::max(error, (endTraces[s]->Value(t).XY() - layout[s](t)).Modulus());
          }
          if (error <= fitShare * asked.limits.g0 || samples >= mostRimPlaces)
            break;
        }
      }
      loop.clear();
      for (size_t s = 0; s < count; ++s)
        for (double f : steps[s])
          loop.push_back(layout[s](asked.sides[s].parameter(f)));
    }
    for (const Side& guide : asked.guides)
    {
      constexpr int guidePlaces = 64;
      if (planar)
      {
        guideLayout.push_back([this, &guide](double f) { return onDisc(guide.at(f)); });
        continue;
      }
      std::vector<gp_XY>  places;
      std::vector<double> fractions;
      for (int i = 0; i <= guidePlaces; ++i)
      {
        fractions.push_back(static_cast<double>(i) / guidePlaces);
        places.push_back(onDisc(guide.at(fractions.back())));
      }
      const auto curve = chartCurve(places, fractions, tolerance::exactLength * asked.size);
      guideLayout.push_back([curve](double f) { return curve->Value(f).XY(); });
    }
    for (const gp_Pnt& point : asked.points)
      pointPlaces.push_back(onDisc(point));

    std::tie(low, high) = boundsOf(cone ? loop : chart.flat);
  }

  DiscFill(const DiscFill&)            = delete;
  DiscFill& operator=(const DiscFill&) = delete;

  //! Refine both chart axes on the same schedule in every pose.
  std::optional<Built> run();

private:
  //! Where a guide or a point lies on the disc in space; fails where that is outside the loop.
  gp_XY onDisc(const gp_Pnt& point) const;

  //! `surface` trimmed by the loop, measured along its edges and checked to be regular, valid
  //! and one to keep where the face uses it.
  Built certify(const occ::handle<Geom_BSplineSurface>& surface,
                bool                                    corrected,
                std::vector<Target>&                    contacts) const;

  //! One-sided contacts at the rim and on the continuation of its neighbouring face.
  std::vector<Target> outsideSkin(const occ::handle<Geom_BSplineSurface>& surface,
                                  Built&                                  built,
                                  const std::vector<Rim>&                 rims) const;

  std::vector<Target> placeTargets(double smallest) const;

  //! Length of a rim-to-guide-to-rim section relative to its projected width.
  double sectionStretch(const Side& guide, double f) const;

  //! Over a planar rim whose tangent neighbours all stand on it as walls, the fill is folded
  //! over the rim in the chart, and its bend across a side is the rate at which the fold opens
  //! over the square of the speed it leaves at. The energy opens the fold slowly round a blunt
  //! end and quickly between two near sides, so one speed for the whole rim gives sections of
  //! a different fullness along it. Reads on `surface`, a net fitted at one speed that meets
  //! the rim, the factor on each tangent place's speed that brings its section to `fullness`.
  //! Along a side that runs into a collapsed end the factor is the one at the side's other
  //! end: there the sections are similar by the chart itself, and a speed that changes along
  //! such a side was not regular in any trial. Empty where a side cannot be read.
  std::vector<std::vector<double>> pace(const occ::handle<Geom_BSplineSurface>& surface) const;

  //! Whether the rim is of that kind: planar, nothing asked beyond tangency, and every
  //! tangent neighbour standing on it as steeply as a trimmed surface may not.
  bool walled() const;

  //! A pair of longitudinal inflections inside a guided section beyond those on its
  //! banks. No reading where the guide or the banks do not span the section.
  std::optional<bool> extraTurns(const occ::handle<Geom_BSplineSurface>& surface) const;

  //! The factor at a share `f` of side `s`; one where none was read.
  double paceAt(size_t s, double f) const
  {
    if (paces.empty() || paces[s].empty())
      return 1;
    const double at = std::clamp(f, 0., 1.) * pacePlaces;
    const int    k  = std::min(static_cast<int>(at), pacePlaces - 1);
    return paces[s][k] + (paces[s][k + 1] - paces[s][k]) * (at - k);
  }

  const Asked&                                  asked;
  const Frame&                                  frame;
  const ConformalChart&                         chart;
  const size_t                                  count;
  const std::vector<double>&                    sign;
  const int                                     degree;
  const bool                                    planar;
  std::vector<std::function<gp_XY(double)>>     layout;
  std::vector<occ::handle<Geom2d_BSplineCurve>> endTraces;
  std::vector<gp_XY>                            loop;
  const std::optional<ConeEnd>                  cone;
  const Inside                                  within;
  std::vector<std::function<gp_XY(double)>>     guideLayout;
  std::vector<gp_XY>                            pointPlaces;
  gp_XY                                         low, high;
  std::vector<std::vector<double>>              paces;
};

std::optional<Built> DiscFill::run()
{
  std::optional<Built>      best, refused;
  occ::handle<Geom_Surface> previous;
  int                       idle    = 0;
  double                    stretch = 1;
  if (planar && asked.guides.size() == 1)
  {
    double sum = 0;
    for (int i = 0; i < guidePins; ++i)
      sum += sectionStretch(asked.guides.front(), (i + .5) / guidePins);
    stretch = sum / guidePins;
  }
  std::vector<double> u, v;
  initialChartBreaks({low.X(), low.Y() * stretch}, {high.X(), high.Y() * stretch}, u, v);
  if (cone)
    (cone->sense > 0 ? u.front() : u.back()) = cone->apex.X();
  int       nu = static_cast<int>(u.size()) - 1, nv = static_cast<int>(v.size()) - 1;
  const int finest = std::end(ladder)[-1];
  bool      relaid = false;
  // The speeds that even the sections are read on every net fitted at one speed, and used
  // once two nets of the ladder agree on them: a net too coarse for the fold opens it
  // differently. Until then no net is taken for settled.
  std::vector<std::vector<double>> read;
  bool                             pacing = walled();
  for (double before = HUGE_VAL;;)
  {
    auto knotsU = clampedKnots(u.front(), u.back(), nu, degree);
    if (cone)
    {
      // Resolve the round end by angle. Give the first interior knot to
      // its extreme projected station: the neighbouring span is outside.
      const double opposite = cone->sense > 0 ? high.X() : low.X();
      const double tail     = cone->apex.X();
      for (int i = 1; i < nu; ++i)
      {
        const double f = (i - 1.) / (nu - 1.);
        const double x = opposite + (tail - opposite) * (1 - std::cos(M_PI_2 * f));
        knotsU[degree + (cone->sense > 0 ? nu - i : i)] = x;
      }
    }
    SplineNet net = flatNet(frame, degree, knotsU, clampedKnots(v.front(), v.back(), nv, degree));
    std::vector<char> fixed(net.poles.size(), 0);
    if (cone)
    {
      const int first = cone->sense > 0 ? 0 : (net.countU() - 1) * net.countV();
      std::fill_n(fixed.begin() + first, net.countV(), 1);
      std::fill_n(net.poles.begin() + first, net.countV(), cone->point.XYZ());
    }
    const double smallest = std::min((u.back() - u.front()) / nu, (v.back() - v.front()) / nv);
    // Express the physical rim derivatives in (u, stretch * v) by the chain rule.
    std::vector<Target>              active;
    occ::handle<Geom_BSplineSurface> surface;
    Built                            built;
    for (int correction = 0; correction <= placeRoundsEnvelope; ++correction)
    {
      auto targets = placeTargets(smallest);
      targets.insert(targets.end(), active.begin(), active.end());
      for (auto& t : targets)
      {
        const double offset     = cone ? t.uv.Y() - cone->apex.Y() : 0;
        const auto [w, wp, wpp] = cone ? cone->scale(t.uv.X()) : std::array<double, 3>{1, 0, 0};
        t.uv.SetY(t.uv.Y() * stretch);
        if (t.perpendicular)
          t.across.SetY(t.across.Y() * stretch);
        if (!t.along || (!cone && stretch == 1))
          continue;
        // A transverse unit on the blown-up cap covers the estimated physical
        // section length. Normal acceleration transforms twice with its speed.
        const double speed   = cone ? stretch : 1.;
        const auto   forward = *t.along, leave = *t.leave * speed;
        const double du = t.across.X(), dv = t.across.Y(), tx = dv, ty = -du;
        auto [tt, tn, nn] = t.second;
        tn *= speed;
        nn *= speed * speed;
        const gp_Vec x = forward * tx + leave * du, y = forward * ty + leave * dv;
        const gp_Vec xx = tt * (tx * tx) + tn * (2 * tx * du) + nn * (du * du);
        const gp_Vec xy = tt * (tx * ty) + tn * (tx * dv + ty * du) + nn * (du * dv);
        const gp_Vec yy = tt * (ty * ty) + tn * (2 * ty * dv) + nn * (dv * dv);
        const double xu = offset * wp, yv = w / stretch;
        t.along  = x + y * xu;
        t.leave  = y * yv;
        t.across = {0, 1};
        t.second = {xx + xy * (2 * xu) + yy * (xu * xu) + y * (offset * wpp),
                    (xy + yy * xu) * yv + y * (wp / stretch),
                    yy * (yv * yv)};
      }
      const auto solve = [&](double flatness) {
        auto fitted = fit(
          net,
          fixed,
          targets,
          asked.size,
          asked.limits,
          {},
          [&](double u, double v) { return within(gp_XY(u, v / stretch)) ? 1 : outsideWeight; },
          nullptr,
          {},
          &frame,
          flatness);
        if (stretch != 1)
        {
          auto knots = fitted->VKnots();
          for (double& k : knots)
            k /= stretch;
          fitted->SetVKnots(knots);
        }
        return fitted;
      };
      surface = solve(-1);
      std::vector<Target> outside;
      built = certify(surface, correction > 0 && !cone, outside);
      // Pacing prescribes a fold through its boundary speed. If the ordinary tangent
      // energy leaves a pair of extra bends between guide and bank, minimize the
      // variation of curvature on the same net with the same speeds and constraints.
      if (built.measured.within && !paces.empty() && extraTurns(surface) == true)
      {
        try
        {
          const auto fair = solve(1);
          if (extraTurns(fair) == false)
          {
            std::vector<Target> contacts;
            Built               candidate = certify(fair, correction > 0 && !cone, contacts);
            if (candidate.measured.within && contacts.empty())
            {
              surface = fair;
              built   = std::move(candidate);
            }
          }
        }
        catch (const Failure& failure)
        {
          if (failure.reason == "cancelled" || failure.reason == invalid_input)
            throw;
        }
        catch (const Standard_Failure&)
        {
          // The original certified fit is still available.
        }
      }
      if (outside.empty())
        break;
      // At the collapsed row all poles are fixed to one point, so S_v is zero.
      // Finer nets use the same coordinate grid. If every angular correction lands
      // on that row, try the tangent continuation before spending more fits here.
      if (asked.deferredContacts && cone && !best
          && std::all_of(outside.begin(), outside.end(), [&](const Target& t) {
               return t.perpendicular
                      && fitCoordinate(t.uv.X(), asked.size, asked.limits.g0)
                           == fitCoordinate(cone->apex.X(), asked.size, asked.limits.g0);
             }))
      {
        *asked.deferredContacts = true;
        return built;
      }
      if (!refused || built.measured.excess < refused->measured.excess)
        refused = built;
      active.insert(active.end(), outside.begin(), outside.end());
    }
    if (cone && !built.measured.within
        && (!refused || built.measured.excess < refused->measured.excess))
    {
      refused                  = built;
      refused->measured.unkept = true;
    }
    const auto met = [&] {
      return std::all_of(asked.sides.begin(), asked.sides.end(), [&](const Side& side) {
        if (side.free)
          return true;
        const double* m = built.measured.values.data() + 4 * side.input;
        return Miss{m[0], m[1], m[3], m[2]}.within(asked.limits, side.order, asked.size);
      });
    };
    // The first net that meets the curves provides a branch-local projection for
    // each guide. The next fit still checks the original spatial curve.
    if (!relaid && !asked.guides.empty() && met())
    {
      for (size_t i = 0; i < asked.guides.size(); ++i)
      {
        const Side& guide = asked.guides[i];
        const auto  trace =
          preimage(surface, guide, frame, asked.limits.g0, asked.size, {}, [&](double t) {
            return guideLayout[i]((t - guide.from) / (guide.to - guide.from));
          }).onSurface;
        guideLayout[i] = [trace, from = guide.from, to = guide.to](double t) {
          return trace->Value(from + (to - from) * t).XY();
        };
      }
      relaid = true;
      if (built.measured.within)
        best = std::move(built);
      previous.Nullify();
      continue;
    }
    if (pacing && paces.empty() && met())
    {
      auto   now    = pace(surface);
      double change = now.empty() || read.empty() ? HUGE_VAL : 0;
      for (size_t i = 0; change < HUGE_VAL && i < count; ++i)
        for (size_t k = 0; k < now[i].size(); ++k)
          change = std::max(change, std::abs(now[i][k] / read[i][k] - 1));
      pacing = !now.empty();
      read   = std::move(now);
      if (change <= pacedWithin)
      {
        paces = std::move(read);
        if (!best && built.measured.within)
          best = std::move(built);
        continue;
      }
    }
    const double change =
      previous.IsNull() ? HUGE_VAL : apart(previous, surface, 2 * nu, 2 * nv, low, high, within);
    previous = surface;
    // As over the mean plane: a net that meets every limit is kept once the next finer one lies
    // within `settled` of it, and until then the finest that meets them.
    const bool split = built.measured.within || best.has_value();
    if (split && change <= settled * asked.size && !(pacing && paces.empty()))
    {
      if (!best)
        best = std::move(built);
      best->finerFit = change / asked.size;
      break;
    }

    if (!split)
    {
      if (built.measured.excess > stillFalling * before)
      {
        if (++idle > unruly)
          break;
      }
      else
      {
        idle   = 0;
        before = built.measured.excess;
      }
    }
    if (built.measured.within)
      best = std::move(built);
    if (nu == finest && nv == finest)
      break;
    nu = std::min(finest, 2 * nu);
    nv = std::min(finest, 2 * nv);
  }
  return best ? best : refused;
}

gp_XY DiscFill::onDisc(const gp_Pnt& point) const
{
  double     distance = 0;
  const auto at       = cone     ? cone->map(frame.project(point))
                        : planar ? frame.project(point)
                                 : onChart(chart, point, distance);
  if (!inside(loop, at, outsideSlack * asked.size))
    fail(op, invalid_input, "a guide or a point lies outside the boundary");
  return at;
}

Built DiscFill::certify(const occ::handle<Geom_BSplineSurface>& surface,
                        bool                                    corrected,
                        std::vector<Target>&                    contacts) const
{
  std::vector<Rim> rims;
  for (size_t s = 0; s < count; ++s)
  {
    const Side& side = asked.sides[s];
    if (side.free)
      rims.emplace_back();
    else if (!endTraces[s].IsNull())
    {
      Rim rim{endTraces[s], 0.};
      for (double f : measuredFractions())
      {
        const gp_Pnt2d uv = rim.onSurface->Value(side.parameter(f));
        rim.deviation =
          std::max(rim.deviation, surface->Value(uv.X(), uv.Y()).Distance(side.at(f)));
      }
      rims.push_back(rim);
    }
    else
      rims.push_back(preimage(surface, side, frame, asked.limits.g0, asked.size, {}, layout[s]));
  }
  closeGaps(asked.sides, rims);
  std::vector<gp_XY> around;
  for (size_t s = 0; s < count; ++s)
    for (int k = 0; k < 64; ++k)
      around.push_back(rims[s].onSurface->Value(asked.sides[s].parameter(k / 64.0)).XY());
  double turning = 0;
  for (size_t i = 0; i < around.size(); ++i)
    turning += around[i].Crossed(around[(i + 1) % around.size()]);
  const auto guidePlace = [&](const Side& guide, double f, const gp_Pnt&) {
    return Place{guideLayout[&guide - asked.guides.data()](f), false};
  };
  Built built{3, {}, measureAll(surface, asked, guidePlace, rims)};
  built.face =
    trimmed(surface, asked, rims, turning < 0, &built.measured, cone ? int(cone->side) : -1);
  built.spatialBoundary = spatialRims(asked, rims);
  built.gaps            = gapCurves(asked, rims);
  measureSpatialBoundary(built, asked, false);
  if (built.measured.within)
  {
    // The cells the face uses: those that hold a place inside the loop or of its rim.
    const auto used = [&](double u0, double u1, double v0, double v1) {
      for (const gp_XY& at : around)
        if (u0 <= at.X() && at.X() <= u1 && v0 <= at.Y() && at.Y() <= v1)
          return true;
      for (int i = 0; i <= 4; ++i)
        for (int j = 0; j <= 4; ++j)
          if (within(gp_XY(u0 + (u1 - u0) * i / 4, v0 + (v1 - v0) * j / 4)))
            return true;
      return false;
    };
    std::optional<std::string> fault;
    if (!regularMargin(surface,
                       cone ? possibleTrimCells(built.face)
                            : std::function<bool(double, double, double, double)>(used),
                       cone ? (cone->sense > 0 ? -1 : 1) : 0))
      fault = "it is not shown regular over the loop's chart";
    else if (!BRepCheck_Analyzer(built.face).IsValid())
      fault = "it is not a valid face";
    else
      fault = insideFault(built.face, asked.points.empty() ? rimBend(asked) : 0, {});
    if (fault)
    {
      built.measured.within = false;
      built.measured.unkept = true;
      built.measured.worst  = *fault;
      built.measured.excess = unkeptExcess;
    }
  }
  if (corrected && built.measured.within && asked.points.empty())
  {
    const double limit = interiorBendFactor * rimBend(asked);
    if (const auto peak = refinedBend(built.face, limit))
    {
      const auto& [value, p] = *peak;
      built.measured.within  = false;
      built.measured.unkept  = true;
      built.measured.excess  = value / limit;
      built.measured.worst   = "the corrected shoulder bends " + number(value)
                               + " per model unit near (" + number(p.X()) + ", " + number(p.Y())
                               + ", " + number(p.Z()) + "), above the rim ceiling " + number(limit);
    }
  }
  if (built.measured.within)
    contacts = outsideSkin(surface, built, rims);
  return built;
}

std::vector<Target> DiscFill::outsideSkin(const occ::handle<Geom_BSplineSurface>& surface,
                                          Built&                                  built,
                                          const std::vector<Rim>&                 rims) const
{
  std::vector<Target> contacts;
  if (!planar)
    return contacts;
  Measured&  measured = built.measured;
  const auto record   = [&](const Side& side, double value, double limit, const char* units) {
    const double excess = value / limit;
    if (measured.within || excess > measured.excess)
    {
      measured.within = false;
      measured.unkept = true;
      measured.excess = excess;
      measured.worst = "the fill leaves supported positional edge " + std::to_string(side.input + 1)
                       + " outward by " + number(value) + units + " (limit " + number(limit) + ")";
    }
  };
  for (size_t i = 0; i < count; ++i)
  {
    const Side& side = asked.sides[i];
    if (side.free || (side.order && !side.positionalBank) || side.held.IsNull())
      continue;
    const auto& rim = rims[i].onSurface;
    for (int k = 0; k < 2 * places; ++k)
    {
      const double f      = .5 * (1 - std::cos(M_PI * (k + .5) / (2 * places)));
      const gp_Vec along  = side.tangent(f).Normalized();
      gp_Vec       inward = side.faceJet(f).n;
      if (inward.Dot(frame.z.Crossed(along)) < 0)
        inward.Reverse();

      const gp_Pnt2d start = rim->Value(side.parameter(f));
      const gp_Vec   into  = frame.z.Crossed(along);
      const gp_XY    ray(into.Dot(frame.x), into.Dot(frame.y));
      const gp_XY    flat   = frame.project(side.at(f));
      gp_XY          across = ray;
      if (cone)
      {
        const auto [w, dw, ddw] = cone->scale(start.X());
        if (w <= vanishing)
          continue;
        across.SetY((ray.Y() - (start.Y() - cone->apex.Y()) * dw * ray.X()) / w);
      }
      gp_Pnt p;
      gp_Vec su, sv;
      surface->D1(start.X(), start.Y(), p, su, sv);
      Skin   skin(side.held, side.onHeld->Value(side.parameter(f)).XY(), inward);
      gp_Vec leave = su * across.X() + sv * across.Y();
      leave -= along * leave.Dot(along);
      if (leave.Magnitude() > Precision::Confusion())
      {
        const double angle = skin.outward(leave);
        if (angle > asked.limits.g1)
        {
          record(side, angle, asked.limits.g1, " degrees");
          Target contact{side.meet(f), start.XY(), 0, {}, across, 1. / (2 * places)};
          contact.perpendicular = inward;
          contacts.push_back(contact);
        }
      }

      // Use the near quarter of the local section. Start the projection on this edge's
      // own support branch and allow the terminal surface span to continue.
      double width = HUGE_VAL;
      for (size_t j = 0; j < chart.flat.size(); ++j)
      {
        const gp_XY  edge   = chart.flat[(j + 1) % chart.flat.size()] - chart.flat[j],
                     offset = chart.flat[j] - flat;
        const double det    = ray.Crossed(edge);
        if (det <= vanishing * edge.Modulus())
          continue;
        const double t = offset.Crossed(ray) / det, d = offset.Crossed(edge) / det;
        if (t >= 0 && t <= 1 && d > asked.limits.g0)
          width = std::min(width, d);
      }
      if (!std::isfinite(width))
        continue;
      double largest = asked.limits.g0;
      Target worst{};
      for (int j = 1; j <= 32; ++j)
      {
        const double part   = j / 32.;
        const gp_XY  sample = flat + ray * (.25 * width * part * part);
        const gp_XY  uv     = cone ? cone->map(sample) : sample;
        const auto   beyond = skin.beyond(surface->Value(uv.X(), uv.Y()));
        if (!beyond)
          break;
        if (beyond->distance > largest
            && BRepClass_FaceClassifier(built.face, gp_Pnt2d(uv), Precision::PConfusion()).State()
                 == TopAbs_IN)
        {
          largest              = beyond->distance;
          worst                = {beyond->foot, uv, 0, {}, {}, 1. / (2 * places)};
          worst.positionNormal = beyond->normal;
        }
      }
      if (largest > asked.limits.g0)
      {
        record(side, largest, asked.limits.g0, " model units");
        contacts.push_back(worst);
      }
    }
  }
  return contacts;
}

bool DiscFill::walled() const
{
  bool tangent = false;
  for (const Side& side : asked.sides)
  {
    if (side.free || side.order == 0)
      continue;
    if (!planar || side.order > 1)
      return false;
    tangent = true;
    for (int k = 0; k <= pacePlaces; ++k)
    {
      const double f =
        std::clamp(static_cast<double>(k) / pacePlaces, cornerInset, 1 - cornerInset);
      if (std::abs(side.faceJet(f).n.Dot(frame.z)) > steepest)
        return false;
    }
  }
  return tangent;
}

std::vector<std::vector<double>> DiscFill::pace(
  const occ::handle<Geom_BSplineSurface>& surface) const
{
  std::vector<gp_XY> outline;
  for (const Side& side : asked.sides)
    if (!side.free)
      for (int k = 0; k < pacePlaces; ++k)
        outline.push_back(frame.project(side.at(static_cast<double>(k) / pacePlaces)));
  std::vector<std::vector<double>> factors(count);
  for (size_t s = 0; s < count; ++s)
  {
    const Side& side = asked.sides[s];
    if (side.free || side.order != 1)
      continue;
    auto& row = factors[s];
    row.assign(pacePlaces + 1, 0);
    for (int k = 0; k <= pacePlaces; ++k)
    {
      const double f =
        std::clamp(static_cast<double>(k) / pacePlaces, cornerInset, 1 - cornerInset);
      const gp_Vec forward = side.tangent(f).Normalized();
      const gp_XY  place   = frame.project(side.at(f));
      gp_XY        inward(-forward.Dot(frame.y), forward.Dot(frame.x));
      if (inward.Modulus() <= vanishing)
        continue;
      inward.Normalize();
      if (!inside(outline, place + inward * (sideProbe * asked.size), 0))
        inward.Reverse();
      // The largest circle inside the rim that touches it here.
      double radius = HUGE_VAL;
      for (const gp_XY& other : outline)
      {
        const gp_XY  to  = other - place;
        const double far = to.Dot(inward);
        if (far > sideProbe * to.Modulus() && to.Modulus() > sideProbe * asked.size)
          radius = std::min(radius, to.SquareModulus() / (2 * far));
      }
      const gp_XY uv = layout[s](side.parameter(f));
      // At a collapsed end the side has no direction across it.
      if (cone && std::abs(uv.X() - cone->apex.X()) <= sideProbe * asked.size)
        continue;
      gp_Pnt at;
      gp_Vec su, sv, suu, svv, suv;
      surface->D2(uv.X(), uv.Y(), at, su, sv, suu, svv, suv);
      gp_Vec normal = su.Crossed(sv);
      if (!std::isfinite(radius)
          || normal.Magnitude() <= vanishing * su.Magnitude() * su.Magnitude())
        continue;
      normal.Normalize();
      if (normal.Dot(frame.x * inward.X() + frame.y * inward.Y()) < 0)
        normal.Reverse();
      // The surface's bend along its own direction square to the side.
      const gp_Vec across = normal.Crossed(forward);
      const double e = su.Dot(su), g = sv.Dot(sv), m = su.Dot(sv), det = e * g - m * m;
      const double a    = (g * across.Dot(su) - m * across.Dot(sv)) / det,
                   b    = (e * across.Dot(sv) - m * across.Dot(su)) / det;
      const double bend = normal.Dot(suu * (a * a) + suv * (2 * a * b) + svv * (b * b))
                          / (e * a * a + 2 * m * a * b + g * b * b);
      row[k] = std::sqrt(
        std::clamp(bend * radius / fullness, 1 / (mostPace * mostPace), mostPace * mostPace));
    }
    // A place that could not be read, as at a collapsed end, takes its neighbour's factor.
    const auto read = [](double v) { return v > 0; };
    if (std::none_of(row.begin(), row.end(), read))
      return {};
    for (int k = 1; k <= pacePlaces; ++k)
      if (!read(row[k]))
        row[k] = row[k - 1];
    for (int k = pacePlaces; k-- > 0;)
      if (!read(row[k]))
        row[k] = row[k + 1];
    for (int pass = 0; pass < 2; ++pass)
    {
      const auto before = row;
      for (int k = 1; k < pacePlaces; ++k)
        row[k] = (before[k - 1] + 2 * before[k] + before[k + 1]) / 4;
    }
    if (cone && (s == cone->side || (s + 1) % count == cone->side))
      std::fill(row.begin(), row.end(), s == cone->side ? row.back() : row.front());
  }
  return factors;
}

std::optional<bool> DiscFill::extraTurns(const occ::handle<Geom_BSplineSurface>& surface) const
{
  if (!cone || guideLayout.size() != 1
      || std::any_of(paces.begin(), paces.end(), [](const auto& row) { return row.empty(); }))
    return {};

  // From one bank to the other: bank, halfway to the guide, guide, halfway, bank.
  struct Track
  {
    gp_Pnt point;
    gp_Vec normal;
    double run  = 0;
    int    sign = 0, changes = 0;
  };

  std::array<Track, 5> tracks;
  const double         angle  = std::sin(asked.limits.g1 * M_PI / 180);
  const auto           finish = [&](Track& t) {
    if (std::abs(t.run) > angle)
    {
      const int sign = t.run > 0 ? 1 : -1;
      t.changes += t.sign != 0 && sign != t.sign;
      t.sign = sign;
    }
    t.run = 0;
  };
  const auto&  guide     = guideLayout.front();
  const double direction = guide(1).X() - guide(0).X();
  if (std::abs(direction) <= asked.limits.g0)
    return {};
  double before = guide(0).X();
  for (int i = 0; i < places; ++i)
  {
    const gp_XY uv = guide(static_cast<double>(i) / (places - 1));
    if (i && (uv.X() - before) * direction <= 0)
      return {};
    before    = uv.X();
    double lo = HUGE_VAL, hi = -HUGE_VAL;
    int    hits = 0;
    for (size_t j = 0, k = loop.size() - 1; j < loop.size(); k = j++)
    {
      const gp_XY& a = loop[k];
      const gp_XY& b = loop[j];
      if (const auto v = crossing({a.Y(), a.X()}, {b.Y(), b.X()}, uv.X()))
      {
        lo = std::min(lo, *v);
        hi = std::max(hi, *v);
        ++hits;
      }
    }
    if (hits != 2 || uv.Y() <= lo || uv.Y() >= hi)
      return {};
    const std::array<double, 5> v{lo, (lo + uv.Y()) / 2, uv.Y(), (hi + uv.Y()) / 2, hi};
    for (size_t j = 0; j < tracks.size(); ++j)
    {
      Track& t = tracks[j];
      gp_Pnt p;
      gp_Vec su, sv;
      surface->D1(uv.X(), v[j], p, su, sv);
      gp_Vec n = su.Crossed(sv);
      if (n.Magnitude() <= vanishing * su.Magnitude() * sv.Magnitude())
        return {};
      n.Normalize();
      if (i)
      {
        const gp_Vec along(t.point, p);
        if (along.Magnitude() <= vanishing * asked.size)
          return {};
        // -dN dot T is the signed normal curvature integrated along the track.
        const double turn = (t.normal - n).Dot(along.Normalized());
        if (turn * t.run < 0)
          finish(t);
        t.run += turn;
      }
      t.point  = p;
      t.normal = n;
    }
  }
  for (auto& t : tracks)
    finish(t);
  const auto extra = [&](int mid) {
    return tracks[mid].changes >= 2 + std::max(tracks[mid - 1].changes, tracks[mid + 1].changes);
  };
  return extra(1) || extra(3);
}

double DiscFill::sectionStretch(const Side& guide, double fraction) const
{
  const gp_Pnt point   = guide.at(fraction);
  const gp_XY  uv      = frame.project(point);
  const gp_Vec tangent = guide.tangent(fraction);
  gp_XY        normal(-tangent.Dot(frame.y), tangent.Dot(frame.x));
  if (normal.Modulus() <= std::numeric_limits<double>::epsilon() * tangent.Magnitude())
    return 1;
  normal.Normalize();
  double hit[2] = {HUGE_VAL, HUGE_VAL};
  gp_Pnt ends[2];
  for (size_t i = 0; i < chart.flat.size(); ++i)
  {
    const size_t j    = (i + 1) % chart.flat.size();
    const gp_XY  edge = chart.flat[j] - chart.flat[i], offset = chart.flat[i] - uv;
    const double det = normal.Crossed(edge);
    if (std::abs(det) <= std::numeric_limits<double>::epsilon() * edge.Modulus())
      continue;
    const double along = offset.Crossed(normal) / det, distance = offset.Crossed(edge) / det;
    const int    side = distance > 0;
    if (along < 0 || along > 1 || std::abs(distance) >= hit[side])
      continue;
    hit[side]  = std::abs(distance);
    ends[side] = chart.point[i].XYZ() * (1 - along) + chart.point[j].XYZ() * along;
  }
  if (!std::isfinite(hit[0] + hit[1]) || std::min(hit[0], hit[1]) <= asked.limits.g0)
    return 1;
  const gp_Vec left(ends[0], point), right(point, ends[1]);
  if (left.Magnitude() <= asked.limits.g0 || right.Magnitude() <= asked.limits.g0)
    return 1;
  return (left.Magnitude() + right.Magnitude()) / (hit[0] + hit[1]);
}

std::vector<Target> DiscFill::placeTargets(double smallest) const
{
  std::vector<Target> targets;
  for (size_t s = 0; s < count; ++s)
  {
    const Side& side = asked.sides[s];
    if (side.free)
      continue;
    const int places =
      std::clamp(static_cast<int>(std::ceil(placesPerSpan * side.length / smallest)),
                 fewestRimPlaces,
                 mostRimPlaces);
    const double step = 1.0 / places;
    // Next to a gap the face has its say at the end as along the rest (see overPlane).
    const auto quiet = [&](size_t other) {
      const Side& near = asked.sides[other % count];
      return near.free || near.support.IsSame(side.support);
    };
    const bool lone       = asked.controls.open;
    const bool quietStart = lone && quiet(s + count - 1), quietEnd = lone && quiet(s + 1);
    const auto add = [&](double f, bool end, bool watch) {
      if (end && ((f == 0 && quietStart) || (f == 1 && quietEnd)))
      {
        f   = std::clamp(f, cornerInset, 1 - cornerInset);
        end = false;
      }
      const bool smooth = side.order > 0 && !end;
      Target     target{side.meet(f),
                        layout[s](side.parameter(f)),
                        smooth ? side.order : 0,
                        {},
                        {},
                        step * side.length / asked.size};
      target.watch = watch;
      if (smooth)
      {
        target.jet    = side.jet(f);
        target.easing = side.easing(f);
        target.leave  = target.jet->n.Crossed(side.tangent(f)).Normalized() * sign[s];
        if (planar)
        {
          *target.leave *= paceAt(s, f);
          const gp_Vec forward = side.tangent(f).Normalized();
          const gp_Vec inward  = frame.z.Crossed(forward);
          target.along         = forward;
          target.normalBend    = cone.has_value();
          target.across        = {inward.Dot(frame.x), inward.Dot(frame.y)};
          if (side.order == 2)
          {
            gp_Pnt point;
            gp_Vec velocity, acceleration;
            side.curve->D2(side.parameter(f), point, velocity, acceleration);
            const gp_Vec& leave = *target.leave;
            const auto&   jet   = *target.jet;
            const double  turn  = acceleration.Dot(leave - inward) / velocity.SquareMagnitude();
            target.second       = {leave * turn + jet.n * jet.curvature(forward, forward),
                                   -forward * turn + jet.n * jet.curvature(forward, leave),
                                   jet.n * jet.curvature(leave, leave)};
          }
        }
        else
        {
          const double h      = std::min({step / 4, f, 1 - f});
          const gp_XY tangent = layout[s](side.parameter(f + h)) - layout[s](side.parameter(f - h));
          target.across       = gp_XY(-tangent.Y(), tangent.X()) / tangent.Modulus();
        }
      }
      targets.push_back(target);
    };
    if (planar && side.order > 0)
    {
      add(cornerInset, false, false);
      add(1 - cornerInset, false, false);
    }
    add(0, true, false);
    add(1, true, false);
    for (int k = 0; k < places; ++k)
    {
      add((k + 0.5) * step, false, false);
      if (k + 1 < places)
        add((k + 1) * step, false, true);
    }
  }
  for (size_t g = 0; g < asked.guides.size(); ++g)
  {
    const Side& guide = asked.guides[g];
    const int   places =
      std::clamp(static_cast<int>(std::ceil(placesPerSpan * guide.length / smallest)),
                 fewestRimPlaces,
                 mostRimPlaces);
    for (int i = 0; i <= 2 * places; ++i)
    {
      const double f = static_cast<double>(i) / (2 * places);
      targets.push_back(
        {guide.meet(f), guideLayout[g](f), 0, {}, {}, guide.length / places / asked.size});
      targets.back().watch = i % 2 != 0;
      // An endpoint has a positional condition of its own; quadrature along the guide
      // gives it vanishing weight as the number of stations increases.
      if (planar && (i == 0 || i == 2 * places))
        targets.push_back({guide.meet(f), guideLayout[g](f), 0, {}, {}, 1});
    }
  }
  for (size_t i = 0; i < asked.points.size(); ++i)
  {
    targets.push_back({asked.points[i], pointPlaces[i], 0, {}, {}, 1});
  }
  return targets;
}

} // namespace

int pointedSmoothCorner(const Asked& asked, const Frame& frame, const std::vector<gp_Pnt>& outline)
{
  if ((asked.guides.empty() && asked.points.empty()) || asked.flatness >= 0
      || asked.controls.quad == PatchQuad::On || asked.controls.flow != PatchFlow::Natural
      || !asked.controls.trim)
    return -1;
  std::vector<gp_XY> loop;
  for (const gp_Pnt& p : outline)
  {
    if (std::abs(frame.height(p)) > tolerance::exactLength * asked.size)
      return -1;
    loop.push_back(frame.project(p));
  }
  const auto end = pointedEnd(asked, frame, loop);
  return end && asked.sides[end->side].order ? static_cast<int>(end->side) : -1;
}

std::optional<Built> overChart(const Asked& asked, const Frame& frame, int smoothCorner)
{
  PatchPhase   phase("chart");
  const size_t count     = asked.sides.size();
  double       perimeter = 0;
  for (const Side& side : asked.sides)
    perimeter += side.length;
  std::vector<ChartRim>            rim;
  std::vector<std::vector<double>> steps(count);
  std::vector<size_t>              firstNode(count);
  std::vector<double>              sign(count);
  for (size_t s = 0; s < count; ++s)
  {
    const Side& side = asked.sides[s];
    const int   pieces =
      std::max(1, static_cast<int>(std::lround(chartPlaces * side.length / perimeter)));
    steps[s]     = evenSteps(side, pieces);
    firstNode[s] = rim.size();
    sign[s]      = leaving(side);
    for (int k = 0; k < pieces; ++k)
    {
      const double f = (steps[s][k] + steps[s][k + 1]) / 2;
      rim.push_back({side.at(steps[s][k]),
                     sign[s] == 0
                       ? gp_Vec(0, 0, 0)
                       : side.faceJet(f).n.Crossed(side.tangent(f)).Normalized() * sign[s]});
    }
  }
  int order = 0;
  for (const Side& side : asked.sides)
    order = std::max(order, side.order);
  const int degree = order > 0 || !asked.guides.empty() ? 5 : 3;
  // A positional edge leaves the transverse direction free. When its mixed-order
  // rim lies in one plane, the rim itself supplies orthonormal chart coordinates.
  // Fully supported rims and nonplanar rims keep their support-drawn disc.
  const bool mixed =
    order > 0 && std::any_of(asked.sides.begin(), asked.sides.end(), [](const Side& side) {
      return !side.free && side.order == 0;
    });
  const bool rimChart =
    mixed && std::all_of(rim.begin(), rim.end(), [&](const ChartRim& r) {
      return std::abs(frame.height(r.point)) <= tolerance::exactLength * asked.size;
    });
  const auto fillOn = [&](bool planar, std::vector<double> sense) -> std::optional<Built> {
    ConformalChart chart;
    if (planar)
    {
      for (const ChartRim& r : rim)
      {
        chart.flat.push_back(frame.project(r.point));
        chart.point.push_back(r.point);
        chart.boundary.push_back(static_cast<int>(chart.boundary.size()));
      }
      enclosed(chart.flat);
      chart.source    = chart.flat;
      chart.triangles = triangulateInside(chart.flat, chart.flat.size());
    }
    else
    {
      std::vector<gp_Pnt> through = asked.points;
      for (const Side& guide : asked.guides)
        for (int i = 0; i <= guidePins; ++i)
          through.push_back(guide.at(static_cast<double>(i) / guidePins));
      chart = proxyChart(rim, through);
    }
    // A seam can have material on both sides. Use the adjacent proxy triangle
    // to choose the inward conormal where the support classifier has no answer.
    for (size_t s = 0; s < count; ++s)
    {
      const Side& side = asked.sides[s];
      if (side.free || side.order < 1 || sense[s] != 0)
        continue;
      const size_t k = (steps[s].size() - 1) / 2;
      const int a = static_cast<int>(firstNode[s] + k), b = (a + 1) % static_cast<int>(rim.size());
      const double f        = (steps[s][k] + steps[s][k + 1]) / 2;
      const gp_Vec conormal = side.faceJet(f).n.Crossed(side.tangent(f));
      for (const auto& tri : chart.triangles)
        for (int j = 0; j < 3; ++j)
          if (tri[j] == a && tri[(j + 1) % 3] == b)
          {
            const double rotation = gp_Vec(side.at(f), chart.point[tri[(j + 2) % 3]]).Dot(conormal);
            if (rotation != 0)
              sense[s] = std::copysign(1., rotation);
          }
      if (sense[s] == 0)
        return std::nullopt;
    }
    const auto end = planar ? pointedEnd(asked, frame, chart.flat) : std::nullopt;
    if (smoothCorner >= 0 && (!end || static_cast<int>(end->side) != smoothCorner))
      return std::nullopt;
    // The spans a net over the chart needs at least: each way, over the chart's extent, the span
    // each node asks as the chart stretches it there, the finest across the other way. Where those
    // make more poles than a net free in space is let have, no net over the chart is tried.
    if (smoothCorner < 0
        && tooManyPoles(chart, nodeSpacing(asked, chart, steps, firstNode, degree), degree))
      return std::nullopt;
    DiscFill fill(asked, frame, chart, steps, firstNode, sense, rim.size(), degree, planar, end);
    return fill.run();
  };
  if (smoothCorner >= 0)
    return fillOn(true, sign);
  if (rimChart)
  {
    try
    {
      if (auto built = fillOn(true, sign))
        return built;
    }
    catch (const Failure& failure)
    {
      if (failure.reason == "cancelled")
        throw;
    }
    catch (const Standard_Failure&)
    {
    }
  }
  return fillOn(false, std::move(sign));
}

} // namespace BRepExt::patch_fill
