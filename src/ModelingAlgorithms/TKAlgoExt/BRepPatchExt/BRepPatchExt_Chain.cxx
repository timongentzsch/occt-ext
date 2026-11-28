// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepPatchExt_Side.hxx>
#include <GeomAlgoExt_Failure.hxx>

#include <Geom2d_BSplineCurve.hxx>
#include <Geom_Line.hxx>
#include <NCollection_Array1.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt2d.hxx>

#include <algorithm>
#include <numeric>
#include <vector>

namespace BRepExt::patch_side
{

void orderBoundary(std::vector<Side>& sides, double tolerance, bool complete)
{
  if (sides.empty())
    return;
  const int originals = static_cast<int>(sides.size());

  // Each endpoint can have one neighbour. Joining different components keeps each
  // component a path until all supplied edges belong to the same boundary.
  struct Link
  {
    int    a, b;
    double length;
    bool   joined;
  };

  const int           endpoints = 2 * originals;
  std::vector<gp_Pnt> points;
  for (const Side& side : sides)
  {
    points.push_back(side.at(0));
    points.push_back(side.at(1));
  }
  // Completion inherits the closed-rim join test, including the return to the first edge.
  // Either edge's OCCT vertex tolerance can account for a separation beyond the request.
  std::vector<Link> links;
  for (int a = 0; a < endpoints; ++a)
    for (int b = 2 * (a / 2 + 1); b < endpoints; ++b)
    {
      const double distance = points[a].Distance(points[b]);
      const double limit    = std::max({tolerance, sides[a / 2].slack, sides[b / 2].slack});
      links.push_back({a, b, distance, distance <= limit});
    }
  std::stable_sort(links.begin(), links.end(), [](const Link& l, const Link& r) {
    return l.joined != r.joined ? l.joined : l.length < r.length;
  });

  std::vector<int> neighbour(endpoints, -1), component(originals);
  std::iota(component.begin(), component.end(), 0);
  int remaining = originals;
  for (const Link& link : links)
  {
    const int left = component[link.a / 2], right = component[link.b / 2];
    if (left == right || neighbour[link.a] >= 0 || neighbour[link.b] >= 0)
      continue;
    neighbour[link.a] = link.b;
    neighbour[link.b] = link.a;
    std::replace(component.begin(), component.end(), right, left);
    if (--remaining == 1)
      break;
  }
  auto firstFree = std::find(neighbour.begin(), neighbour.end(), -1);
  auto lastFree  = std::find(firstFree + 1, neighbour.end(), -1);
  *firstFree     = static_cast<int>(lastFree - neighbour.begin());
  *lastFree      = static_cast<int>(firstFree - neighbour.begin());

  // Preserve the first input's direction, including for a closed or single-edge rim.
  std::vector<Side> loop;
  int               at = 0, gaps = 0;
  do
  {
    Side side = sides[at / 2];
    if (at % 2)
      std::swap(side.from, side.to);
    loop.push_back(side);
    at                = neighbour[at ^ 1];
    const gp_Pnt from = side.at(1), to = points[at];
    const double distance = from.Distance(to);
    if (distance <= std::max({tolerance, side.slack, sides[at / 2].slack}))
      continue;
    if (!complete)
      fail("patch",
           invalid_input,
           "the boundary does not close: its edges are " + std::to_string(distance) + " apart at ("
             + std::to_string(from.X()) + ", " + std::to_string(from.Y()) + ", "
             + std::to_string(from.Z()) + ")");
    Side& gap = loop.emplace_back();
    gap.input = originals + gaps++;
    gap.curve = new Geom_Line(from, gp_Dir(gp_Vec(from, to)));
    gap.to = gap.length = distance;
    gap.free            = true;
  } while (at != 0);
  sides = std::move(loop);
}

void closeGaps(const std::vector<Side>& sides, std::vector<Rim>& rims)
{
  const size_t count = sides.size();
  for (size_t i = 0; i < count; ++i)
  {
    if (!sides[i].free)
      continue;
    const size_t before = (i + count - 1) % count, after = (i + 1) % count;
    if (sides[before].free || sides[after].free || rims[before].onSurface.IsNull()
        || rims[after].onSurface.IsNull())
      fail("patch", unsupported_geometry, "a gap of the boundary is not between two edges");
    // The affine interpolant is uniquely fixed by its two UV values and zero second
    // derivative. Use the gap's own parameter interval so the trim and 3D edge agree.
    const gp_Pnt2d               start = rims[before].onSurface->Value(sides[before].to);
    const gp_Pnt2d               end   = rims[after].onSurface->Value(sides[after].from);
    NCollection_Array1<gp_Pnt2d> poles(1, 2);
    poles(1) = start;
    poles(2) = end;
    NCollection_Array1<double> knots(1, 2);
    knots(1) = sides[i].from;
    knots(2) = sides[i].to;
    NCollection_Array1<int> multiplicities(1, 2);
    multiplicities.Init(2);
    rims[i].onSurface = new Geom2d_BSplineCurve(poles, knots, multiplicities, 1);
    rims[i].deviation = 0;
  }
}

} // namespace BRepExt::patch_side
