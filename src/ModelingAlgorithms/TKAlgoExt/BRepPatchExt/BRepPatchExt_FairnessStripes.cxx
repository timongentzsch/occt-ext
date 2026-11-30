// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepPatchExt_FairnessData.hxx>
#include <array>
#include <numeric>

namespace BRepExt::fairness
{
namespace
{
struct Sets
{
  std::vector<int> parent;

  int add()
  {
    int i = static_cast<int>(parent.size());
    parent.push_back(i);
    return i;
  }

  int root(int i)
  {
    while (parent[i] != i)
    {
      parent[i] = parent[parent[i]];
      i         = parent[i];
    }
    return i;
  }

  void join(int a, int b) { parent[root(a)] = root(b); }
};

struct Piece
{
  double           area = 0;
  int              band = 0;
  bool             rim = false, pole = false, exempt = false;
  std::vector<int> next{};
};

struct Bands
{
  int low = 0, high = -1, first = -1;

  int id(int k) const { return first + k - low; }
};

// Area fraction below h for a linear scalar on a triangle with sorted vertex values.
double below(double h, double a, double b, double c)
{
  if (h <= a)
    return 0;
  if (h >= c)
    return 1;
  if (h < b)
    return (h - a) / (b - a) * (h - a) / (c - a);
  return 1 - (c - h) / (c - a) * (c - h) / (c - b);
}

int lower(double a)
{
  return std::clamp(static_cast<int>(std::floor(a)), 0, 23);
}

int upper(double a, double b)
{
  return a == b ? lower(a) : std::clamp(static_cast<int>(std::ceil(b)) - 1, 0, 23);
}

class Stripes
{
public:
  Stripes(const Grid& g, const gp_Vec& light)
      : grid(g),
        values(g.cells.size()),
        edges(3 * g.cells.size())
  {
    for (size_t i = 0; i < values.size(); ++i)
    {
      const double f = 12 * (1 + light.Dot(g.cells[i].n));
      values[i] = std::clamp(std::abs(f - std::round(f)) < 1e-10 ? std::round(f) : f, 0.0, 24.0);
    }
    for (int y = 0; y < g.n - 1 + g.wrapV; ++y)
      for (int x = 0; x < g.n - 1 + g.wrapU; ++x)
      {
        const int a = y * g.n + x, b = y * g.n + (x + 1) % g.n, d = (y + 1) % g.n * g.n + x,
                  c    = (y + 1) % g.n * g.n + (x + 1) % g.n;
        const int diag = 3 * a + 2;
        if (g.cells[a].p.SquareDistance(g.cells[c].p) <= g.cells[b].p.SquareDistance(g.cells[d].p))
        {
          triangle({a, b, c}, {3 * a, 3 * b + 1, diag});
          triangle({c, d, a}, {3 * d, 3 * a + 1, diag});
        }
        else
        {
          triangle({a, b, d}, {3 * a, diag, 3 * a + 1});
          triangle({b, c, d}, {3 * b + 1, 3 * d, diag});
        }
      }
  }

  int count()
  {
    for (const Edge& edge : edges)
      if (edge.owner >= 0)
        for (int k = edge.low; k <= edge.high; ++k)
          regions[triangles[edge.owner].id(k)].rim = true;
    std::vector<int>   ids(regions.size(), -1);
    std::vector<Piece> pieces;
    for (size_t i = 0; i < regions.size(); ++i)
    {
      int& id = ids[sets.root(static_cast<int>(i))];
      if (id < 0)
      {
        id = static_cast<int>(pieces.size());
        pieces.push_back({});
      }
      const auto& r = regions[i];
      auto&       p = pieces[id];
      p.area += r.area;
      p.band = r.band;
      p.rim |= r.rim;
      p.pole |= r.pole;
    }
    for (const auto& t : triangles)
      for (int k = t.low; k < t.high; ++k)
      {
        int a = ids[sets.root(t.id(k))], b = ids[sets.root(t.id(k + 1))];
        pieces[a].next.push_back(b);
        pieces[b].next.push_back(a);
      }
    for (auto& p : pieces)
    {
      std::sort(p.next.begin(), p.next.end());
      p.next.erase(std::unique(p.next.begin(), p.next.end()), p.next.end());
    }
    for (int sense : {1, -1})
      exemptCaps(pieces, sense);
    int result = 0;
    for (const auto& p : pieces)
      if (!p.rim && !p.pole && !p.exempt && p.area >= 1e-4 * grid.area)
        ++result;
    return result;
  }

private:
  const Grid& grid;

  struct Region
  {
    double area;
    int    band;
    bool   rim, pole;
  };

  struct Edge
  {
    int owner = -1, low = 0, high = -1;
  };

  std::vector<double> values;
  std::vector<Edge>   edges;
  std::vector<Bands>  triangles;
  std::vector<Region> regions;
  Sets                sets;

  void triangle(std::array<int, 3> v, std::array<int, 3> edgeIds)
  {
    const auto &a = grid.cells[v[0]], &b = grid.cells[v[1]], &c = grid.cells[v[2]];
    if (!a.area || !b.area || !c.area)
      return;
    const double          area = gp_Vec(a.p, b.p).Crossed(gp_Vec(a.p, c.p)).Magnitude() / 2;
    std::array<double, 3> z    = {values[v[0]], values[v[1]], values[v[2]]};
    std::sort(z.begin(), z.end());
    const Bands t{lower(z[0]), upper(z[0], z[2]), static_cast<int>(regions.size())};
    for (int k = t.low; k <= t.high; ++k)
    {
      const double share =
        t.low == t.high ? 1 : below(k + 1, z[0], z[1], z[2]) - below(k, z[0], z[1], z[2]);
      regions.push_back(
        {share * area, k, false, (k == 0 && z[0] < .006) || (k == 23 && z[2] > 23.994)});
      sets.add();
    }
    for (int i = 0; i < 3; ++i)
    {
      auto&        edge = edges[edgeIds[i]];
      const double x = values[v[i]], y = values[v[(i + 1) % 3]];
      const int    lo = std::max(t.low, lower(std::min(x, y))),
                   hi = std::min(t.high, upper(std::min(x, y), std::max(x, y)));
      if (edge.owner < 0)
      {
        edge = {static_cast<int>(triangles.size()), lo, hi};
        continue;
      }
      const auto& other = triangles[edge.owner];
      for (int k = std::max(lo, edge.low); k <= std::min(hi, edge.high); ++k)
        sets.join(t.id(k), other.id(k));
      edge.owner = -1;
    }
    triangles.push_back(t);
  }

  // Exempt each band whose enclosed super- or sublevel component contains a pole.
  static void exemptCaps(std::vector<Piece>& p, int sense)
  {
    Sets              levels;
    std::vector<char> pole, rim;
    for (const auto& c : p)
    {
      levels.add();
      pole.push_back(c.pole);
      rim.push_back(c.rim);
    }
    for (int step = 0; step < 24; ++step)
    {
      int band = sense > 0 ? 23 - step : step;
      for (size_t i = 0; i < p.size(); ++i)
        if (p[i].band == band)
          for (int j : p[i].next)
            if (sense * (p[j].band - band) > 0)
            {
              int a = levels.root(i), b = levels.root(j);
              pole[a] |= pole[b];
              rim[a] |= rim[b];
              levels.parent[b] = a;
            }
      for (size_t i = 0; i < p.size(); ++i)
        if (p[i].band == band)
        {
          int a = levels.root(i);
          p[i].exempt |= pole[a] && !rim[a];
        }
    }
  }
};
} // namespace

int stripeCount(const Grid& grid, const Frame& f)
{
  int          count = 0;
  const double phi   = (1 + std::sqrt(5.0)) / 2;
  for (int s : {-1, 1})
    for (auto light : {f.x + f.y * (s * phi), f.y + f.z * (s * phi), f.z + f.x * (s * phi)})
      count += Stripes(grid, light.Normalized()).count();
  return count;
}
} // namespace BRepExt::fairness
