// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepPatchExt_Fill.hxx>

#include <GeomAlgoExt_Bernstein.hxx>
#include <gce_MakeCirc2d.hxx>

namespace BRepExt::patch_fill
{
namespace
{
using Coefficients = std::vector<double>;

// Each planar arc spans its chord and the direction of its lift. Two nonparallel
// arc planes determine this direction even when the rim vertices have different heights.
std::optional<Frame> arcFrame(const Asked& asked, const Frame& flat)
{
  gp_Vec first, axis;
  for (const auto& side : asked.sides)
  {
    const auto   a = side.at(0);
    const gp_Vec chord(a, side.at(1)), mid(a, side.at(0.5));
    auto         normal = chord.Crossed(mid);
    if (side.free || normal.Magnitude() <= asked.limits.g0 * chord.Magnitude())
      return {};
    normal.Normalize();
    if (first.SquareMagnitude() == 0)
      first = normal;
    const auto candidate = first.Crossed(normal);
    if (candidate.SquareMagnitude() > axis.SquareMagnitude())
      axis = candidate;
  }
  if (axis.Magnitude() <= Precision::Angular())
    return {};
  axis.Normalize();
  if (axis.Dot(flat.z) < 0)
    axis.Reverse();
  auto x = flat.x - axis * flat.x.Dot(axis);
  if (x.Magnitude() <= Precision::Angular())
    return {};
  x.Normalize();
  return Frame{flat.origin, x, axis.Crossed(x), axis};
}

struct Chord
{
  gp_XY        origin, along;
  double       centerArea;
  Coefficients line;
};

// Wachspress weights use the product of the lines of every nonincident edge.
// Only the endpoints have nonzero weight on an edge, where they interpolate linearly.
void vertexWeights(const std::vector<Chord>& chords,
                   const Coefficients&       elevations,
                   Coefficients&             weights,
                   Coefficients&             heights)
{
  const int n = static_cast<int>(chords.size());
  weights.assign((n - 1) * (n - 1), 0.);
  heights.assign(weights.size(), 0.);
  for (int i = 0; i < n; ++i)
  {
    const int    prev = (i + n - 1) % n;
    const auto&  a    = chords[prev];
    const auto&  b    = chords[i];
    Coefficients w{std::abs(a.along.Crossed(b.along) / (a.centerArea * b.centerArea))};
    int          degree = 0;
    for (int j = 0; j < n; ++j)
      if (j != i && j != prev)
      {
        w = GeomAlgoExt::product(w, degree, degree, chords[j].line, 1, 1);
        ++degree;
      }
    for (size_t k = 0; k < w.size(); ++k)
    {
      weights[k] += w[k];
      heights[k] += w[k] * elevations[i];
    }
  }
}
} // namespace

std::optional<CyclicPatch> cyclicPatch(const Asked& asked, const Frame& flat)
{
  const int n = static_cast<int>(asked.sides.size());
  if (n < 5 || n > Geom_BSplineSurface::MaxDegree())
    return {};
  const auto axes = arcFrame(asked, flat);
  if (!axes)
    return {};
  const Frame&       frame     = *axes;
  const double       tolerance = asked.limits.g0;
  std::vector<gp_XY> vertices;
  Coefficients       elevations;
  gp_XY              low = frame.project(asked.sides.front().at(0)), high = low;
  for (const auto& side : asked.sides)
  {
    const auto p  = side.at(0);
    const auto uv = frame.project(p);
    low.SetCoord(std::min(low.X(), uv.X()), std::min(low.Y(), uv.Y()));
    high.SetCoord(std::max(high.X(), uv.X()), std::max(high.Y(), uv.Y()));
    vertices.push_back(uv);
    elevations.push_back(frame.height(p));
  }
  const auto bounds = std::minmax_element(elevations.begin(), elevations.end());
  const bool level  = *bounds.second - *bounds.first <= tolerance;
  if (!level && 2 * n > Geom_BSplineSurface::MaxDegree())
    return {};
  const gce_MakeCirc2d circle(vertices[0], vertices[n / 3], vertices[2 * n / 3]);
  if (!circle.IsDone())
    return {};
  const gp_XY  center = circle.Value().Location().XY();
  const double radius = circle.Value().Radius();
  if (!(radius > tolerance))
    return {};
  std::vector<Chord> chords;
  double             longest = 0, crown = 0;
  for (int i = 0; i < n; ++i)
  {
    const int    next = (i + 1) % n;
    const auto   a = vertices[i], along = vertices[next] - a;
    const double length = along.Modulus(), area = along.Crossed(center - a);
    if (length <= tolerance || std::abs(area) <= tolerance * length
        || std::abs((a - center).Modulus() - radius) > tolerance)
      return {};
    for (const auto& v : vertices)
      if (std::copysign(1., area) * along.Crossed(v - a) < -tolerance * length)
        return {};
    Coefficients line;
    for (double u : {low.X(), high.X()})
      for (double v : {low.Y(), high.Y()})
        line.push_back(along.Crossed(gp_XY(u, v) - a) / area);
    chords.push_back({a, along, area, std::move(line)});
    // Use the deepest chord for conditioning. Its height is a quadratic lift
    // above the linear interpolation of its endpoints.
    const auto   mid   = asked.sides[i].at(0.5);
    const auto   uv    = frame.project(mid);
    const double depth = 1. - (uv - center).SquareModulus() / (radius * radius);
    if (depth > longest)
    {
      longest        = depth;
      const double t = (uv - a).Dot(along) / along.SquareModulus();
      crown = (frame.height(mid) - elevations[i] - t * (elevations[next] - elevations[i])) / depth;
    }
  }
  if (longest * radius <= tolerance || std::abs(crown) <= tolerance)
    return {};

  Coefficients bubble{1.};
  double       central = 0, outer = 0;
  for (int i = 0; i < n; ++i)
  {
    const auto& edge = chords[i];
    for (double t : {0.25, 0.5, 0.75})
    {
      const auto   p      = asked.sides[i].at(t);
      const auto   uv     = frame.project(p);
      const double f      = (uv - edge.origin).Dot(edge.along) / edge.along.SquareModulus();
      const double height = elevations[i] + f * (elevations[(i + 1) % n] - elevations[i])
                            + crown * (1. - (uv - center).SquareModulus() / (radius * radius));
      if (std::abs(edge.along.Crossed(uv - edge.origin)) > tolerance * edge.along.Modulus()
          || std::abs(frame.height(p) - height) > tolerance)
        return {};
    }
    bubble = GeomAlgoExt::product(bubble, i, i, edge.line, 1, 1);
    // The tangent plane at each vertex supplies the slope of its spherical cap.
    // For squared relative radius t, the sphere's departure from its paraboloid,
    // divided by (1-t)^2, is -A*g^2/(1+sqrt(1+g^2*(1-t)))^2.
    const auto   a = asked.sides[i].tangent(0), b = asked.sides[(i + n - 1) % n].tangent(1);
    const gp_XY  u(a.Dot(frame.x), a.Dot(frame.y)), v(b.Dot(frame.x), b.Dot(frame.y));
    const double det = u.Crossed(v);
    if (std::abs(det) <= Precision::Angular() * u.Modulus() * v.Modulus())
      return {};
    const double za = a.Dot(frame.z), zb = b.Dot(frame.z);
    const gp_XY  gradient((za * v.Y() - zb * u.Y()) / det, (zb * u.X() - za * v.X()) / det);
    const double g2        = gradient.SquareModulus();
    const double amplitude = -0.5 * gradient.Dot(vertices[i] - center);
    const double divisor   = 1. + std::sqrt(1. + g2);
    central -= amplitude * g2 / (divisor * divisor * n);
    outer -= amplitude * g2 / (4 * n);
  }
  // Bernstein coefficients of squared distance, using the middle coefficient xy
  // of the square of a linear coordinate with endpoint values x and y.
  const auto   lo = (low - center) / radius, hi = (high - center) / radius;
  Coefficients quadratic, correction;
  for (double x2 : {lo.X() * lo.X(), lo.X() * hi.X(), hi.X() * hi.X()})
    for (double y2 : {lo.Y() * lo.Y(), lo.Y() * hi.Y(), hi.Y() * hi.Y()})
    {
      quadratic.push_back(crown * (1. - x2 - y2));
      correction.push_back(central + (outer - central) * (x2 + y2));
    }
  int degree = n;
  if (level)
    for (double& value : bubble)
      value *= central;
  else
  {
    bubble = GeomAlgoExt::product(bubble, n, n, correction, 2, 2);
    degree += 2;
  }
  auto graph = GeomAlgoExt::elevate(quadratic, 2, 2, degree, degree);
  for (size_t i = 0; i < graph.size(); ++i)
    graph[i] += bubble[i];

  Coefficients weights{1}, heights{elevations.front()};
  const int    wd = level ? 0 : n - 2;
  if (!level)
    vertexWeights(chords, elevations, weights, heights);
  const int  d        = degree + wd;
  const auto z        = GeomAlgoExt::product(graph, degree, degree, weights, wd, wd);
  auto       weighted = [&](const Coefficients& numerator, int du, int dv) {
    return GeomAlgoExt::elevate(GeomAlgoExt::product(weights, wd, wd, numerator, du, dv),
                                wd + du,
                                wd + dv,
                                d,
                                d);
  };
  const auto u = weighted({low.X(), high.X()}, 1, 0), v = weighted({low.Y(), high.Y()}, 0, 1);
  heights = GeomAlgoExt::elevate(heights, wd, wd, d, d);
  weights = GeomAlgoExt::elevate(weights, wd, wd, d, d);
  NCollection_Array2<gp_Pnt> poles(1, d + 1, 1, d + 1);
  NCollection_Array2<double> netWeights(1, d + 1, 1, d + 1);
  for (int i = 0; i <= d; ++i)
    for (int j = 0; j <= d; ++j)
    {
      const int k = i * (d + 1) + j;
      if (!(weights[k] > 0.) || !std::isfinite(weights[k]))
        return {};
      netWeights(i + 1, j + 1) = weights[k];
      poles(i + 1, j + 1)      = frame.origin.Translated(
        (frame.x * u[k] + frame.y * v[k] + frame.z * (z[k] + heights[k])) / weights[k]);
    }
  NCollection_Array1<double> uk(1, 2), vk(1, 2);
  uk(1) = low.X();
  uk(2) = high.X();
  vk(1) = low.Y();
  vk(2) = high.Y();
  NCollection_Array1<int> multiplicities(1, 2);
  multiplicities.Init(d + 1);
  return CyclicPatch{
    frame,
    new Geom_BSplineSurface(poles, netWeights, uk, vk, multiplicities, multiplicities, d, d)};
}
} // namespace BRepExt::patch_fill
