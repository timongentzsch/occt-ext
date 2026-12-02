// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepPatchExt_FairnessData.hxx>

namespace BRepExt::fairness
{
namespace
{
int rippleComponents(const Grid& grid, std::vector<int>& sign)
{
  int              count = 0;
  std::vector<int> pending;
  for (int i = 0; i < grid.n * grid.n; ++i)
  {
    int band = sign[i];
    if (band < 0)
      continue;
    sign[i] = -1;
    pending.push_back(i);
    double area = 0;
    while (!pending.empty())
    {
      const int j = pending.back();
      pending.pop_back();
      area += grid.cells[j].area;
      for (int d = 0; d < 4; ++d)
      {
        int k = grid.neighbor(j, d);
        if (k >= 0 && sign[k] == band)
        {
          sign[k] = -1;
          pending.push_back(k);
        }
      }
    }
    if (area >= 1e-4 * grid.area)
      ++count;
  }
  return count;
}

// Sum complete UV tiles at once when their model-space ball fits inside the filter.
struct Tile
{
  int    x, y, w, h, left = -1, right = -1;
  gp_Pnt centre{};
  double radius = 0, area = 0, moment = 0;
};

class DiscAverage
{
public:
  explicit DiscAverage(const Grid& g)
      : grid(g)
  {
    build(0, 0, g.n, g.n);
  }

  double at(const Cell& c, double radius) const
  {
    double weight = 0, moment = 0;
    sum(0, c.p, radius, weight, moment);
    return moment / weight;
  }

private:
  const Grid&       grid;
  std::vector<Tile> tiles;

  int build(int x, int y, int w, int h)
  {
    const int i = static_cast<int>(tiles.size());
    tiles.emplace_back();
    Tile t{x, y, w, h};
    if (w * h <= 32)
    {
      for (int b = y; b < y + h; ++b)
        for (int a = x; a < x + w; ++a)
        {
          const Cell& c = grid.cells[b * grid.n + a];
          if (c.area == 0)
            continue;
          if (t.area == 0)
            t.centre = c.p;
          t.radius = std::max(t.radius, c.p.Distance(t.centre));
          t.area += c.area;
          t.moment += c.area * c.mean;
        }
    }
    else
    {
      const bool split = w > h;
      const int  width = split ? w / 2 : w, height = split ? h : h / 2;
      t.left        = build(x, y, width, height);
      t.right       = build(x + (split ? width : 0),
                            y + (split ? 0 : height),
                            split ? w - width : w,
                            split ? h : h - height);
      const Tile &a = tiles[t.left], &b = tiles[t.right];
      t.area   = a.area + b.area;
      t.moment = a.moment + b.moment;
      if (a.area && b.area)
      {
        t.centre = gp_Pnt((a.centre.XYZ() + b.centre.XYZ()) * 0.5);
        t.radius = t.centre.Distance(a.centre) + std::max(a.radius, b.radius);
      }
      else
      {
        const Tile& child = a.area ? a : b;
        t.centre          = child.centre;
        t.radius          = child.radius;
      }
    }
    tiles[i] = t;
    return i;
  }

  void sum(int i, const gp_Pnt& p, double r, double& area, double& moment) const
  {
    const Tile& t = tiles[i];
    if (t.area == 0)
      return;
    const double d = p.Distance(t.centre);
    if (d > r + t.radius)
      return;
    if (d + t.radius <= r)
    {
      area += t.area;
      moment += t.moment;
      return;
    }
    if (t.left >= 0)
    {
      sum(t.left, p, r, area, moment);
      sum(t.right, p, r, area, moment);
      return;
    }
    for (int y = t.y; y < t.y + t.h; ++y)
      for (int x = t.x; x < t.x + t.w; ++x)
      {
        const Cell& c = grid.cells[y * grid.n + x];
        if (c.area && p.SquareDistance(c.p) <= r * r)
        {
          area += c.area;
          moment += c.area * c.mean;
        }
      }
  }
};
} // namespace

void fields(const Grid& grid, const Frame& f, FillFairness& out)
{
  out.stripeIslands = stripeCount(grid, f);
  if (grid.rms * out.size < 1e-10)
    return;
  DiscAverage      average(grid);
  const double     cap = std::sqrt(grid.area) / 16;
  std::vector<int> sign(grid.cells.size(), -1);
  for (size_t i = 0; i < sign.size(); ++i)
  {
    const Cell& c = grid.cells[i];
    if (!c.area)
      continue;
    double squareDistance;
    grid.boundary.NearestPoint(c.p, squareDistance);
    const double r        = std::min(cap, 0.5 * std::sqrt(squareDistance));
    const double residual = (c.mean - average.at(c, r)) / grid.rms;
    out.rippleRms += residual * residual * c.area;
    if (std::abs(residual) > 0.25)
      sign[i] = residual > 0;
  }
  out.rippleRms     = std::sqrt(out.rippleRms / grid.area);
  out.ripplePatches = rippleComponents(grid, sign);
}
} // namespace BRepExt::fairness

int BRepExt::fillStripeIslands(const TopoDS_Face& reference, const TopoDS_Face& delivered, int grid)
{
  if (reference.IsNull() || delivered.IsNull() || grid < 16 || grid > 2048)
    fail("fairness", invalid_input, "expected two faces and a grid of 16 to 2048");
  return fairness::stripeCount(fairness::Grid(reference, grid), fairness::rimFrame(delivered));
}
