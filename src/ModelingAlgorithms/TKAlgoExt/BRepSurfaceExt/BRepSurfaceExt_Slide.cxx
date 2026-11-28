// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepSurfaceExt_Slide.hxx>
#include <BRepSurfaceExt_Tools.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <gp_Trsf.hxx>
#include <algorithm>
#include <cmath>

namespace BRepExt
{
namespace
{
constexpr const char* op = "slideSurfacePoles";

double hat(int steps, double radius)
{
  return steps == 0 ? 1. : radius == 0. ? 0. : std::max(0., 1. - std::abs(steps) / radius);
}

// surfacePoles stores U-major XYZW, then the Greville normals in the same order.
struct Hull
{
  const std::vector<double>& data;
  int                        nu, nv;

  gp_Pnt point(int i) const
  {
    const size_t j = 2 + 4 * size_t(i);
    return {data[j], data[j + 1], data[j + 2]};
  }

  gp_Vec direction(int i, PoleDirection which) const
  {
    if (which == PoleDirection::Normal)
    {
      const size_t j = 2 + 4 * nu * nv + 3 * i;
      return {data[j], data[j + 1], data[j + 2]};
    }
    const bool u = which == PoleDirection::PositiveU || which == PoleDirection::NegativeU;
    const int  sign =
      which == PoleDirection::PositiveU || which == PoleDirection::PositiveV ? 1 : -1;
    const int next = (u ? i / nv : i % nv) + sign;
    const int step = sign * (u ? nv : 1);
    if (next < 0 || next >= (u ? nu : nv))
      return gp_Vec(point(i - step), point(i));
    return gp_Vec(point(i), point(i + step));
  }

  int reflected(int i, const gp_Trsf& reflection, double tolerance) const
  {
    const gp_Pnt target = point(i).Transformed(reflection);
    int          match  = -1;
    for (int j = 0; j < nu * nv; ++j)
      if (target.Distance(point(j)) <= tolerance)
      {
        if (match >= 0)
          fail(op,
               unsupported_geometry,
               "the reflected pole has multiple partners within tolerance");
        match = j;
      }
    if (match < 0)
      fail(op, unsupported_geometry, "the reflected pole has no partner within tolerance");
    return match;
  }
};

void mirrorMoves(const Hull&             hull,
                 const SurfacePoleSlide& slide,
                 double                  tolerance,
                 std::vector<double>&    weights,
                 std::vector<gp_Vec>&    moves)
{
  const auto& frame  = slide.constructionPlane;
  const auto& normal = slide.mirror == PoleMirror::X   ? frame.XDirection()
                       : slide.mirror == PoleMirror::Y ? frame.YDirection()
                                                       : frame.Direction();
  const auto& origin = frame.Location();
  for (int j = 1; j <= 3; ++j)
    if (!std::isfinite(origin.Coord(j)) || !std::isfinite(normal.Coord(j)))
      fail(op, invalid_input, "mirror plane coordinates must be finite");
  gp_Trsf reflection;
  reflection.SetMirror(gp_Ax2(origin, normal));
  std::vector<bool> done(weights.size(), false);
  for (int i = 0; i < int(weights.size()); ++i)
  {
    if (done[i] || weights[i] == 0.)
      continue;
    const int j = hull.reflected(i, reflection, tolerance);
    if (hull.reflected(j, reflection, tolerance) != i)
      fail(op, unsupported_geometry, "the reflected poles do not form a unique pair");
    const gp_Vec back = moves[j].Transformed(reflection);
    if (weights[j] > weights[i])
      moves[i] = back;
    else if (weights[i] == weights[j])
      moves[i] = (moves[i] + back) * .5;
    moves[j]   = moves[i].Transformed(reflection);
    weights[j] = weights[i] = std::max(weights[i], weights[j]);
    done[i] = done[j] = true;
  }
}
} // namespace

EvolutionData slideSurfacePoles(OcctKernel&             kernel,
                                uint32_t                face,
                                const std::vector<int>& indices,
                                const SurfacePoleSlide& slide,
                                double                  tolerance)
{
  if (indices.empty() || indices.size() % 2 || !std::isfinite(tolerance) || tolerance <= 0.
      || !std::isfinite(slide.distance) || !std::isfinite(slide.linearRadiusU)
      || !std::isfinite(slide.linearRadiusV) || slide.linearRadiusU < 0. || slide.linearRadiusV < 0.
      || slide.direction < PoleDirection::PositiveU || slide.direction > PoleDirection::Normal
      || slide.scope < PoleScope::None || slide.scope > PoleScope::Selected
      || slide.mirror < PoleMirror::None || slide.mirror > PoleMirror::Z)
    fail(op, invalid_input, "supply U,V index pairs, valid slide options and a positive tolerance");

  const auto data = surfacePoles(kernel, face);
  const Hull hull{data, int(data[0]), int(data[1])};
  if (data[0] * data[1] > 400)
    fail(op, unsupported_geometry, "pole editing is limited to 400 poles");
  const int         count = hull.nu * hull.nv;
  std::vector<bool> selected(count, false);
  for (size_t k = 0; k < indices.size(); k += 2)
  {
    const int u = indices[k], v = indices[k + 1];
    if (u < 0 || u >= hull.nu || v < 0 || v >= hull.nv || selected[u * hull.nv + v])
      fail(op, invalid_input, "select distinct zero-based U,V pairs inside the control net");
    selected[u * hull.nv + v] = true;
  }
  const int           anchorU = indices[indices.size() - 2], anchorV = indices.back();
  std::vector<double> weights(count);
  std::vector<gp_Vec> moves(count);
  for (int i = 0; i < count; ++i)
  {
    if (!selected[i] && slide.scope != PoleScope::All)
      continue;
    weights[i]            = slide.scope == PoleScope::None
                              ? 1.
                              : hat(i / hull.nv - anchorU, slide.linearRadiusU)
                                  * hat(i % hull.nv - anchorV, slide.linearRadiusV);
    const double distance = slide.distance * weights[i];
    if (distance == 0.)
      continue;
    const gp_Vec ray    = hull.direction(i, slide.direction);
    const double length = ray.Magnitude();
    if (!std::isfinite(length) || length <= gp::Resolution())
      fail(op,
           unsupported_geometry,
           "the selected hull direction is undefined at an affected pole");
    moves[i] = ray.Normalized() * distance;
  }
  if (slide.mirror != PoleMirror::None)
    mirrorMoves(hull, slide, tolerance, weights, moves);

  std::vector<int>    affected;
  std::vector<double> offsets;
  for (int i = 0; i < count; ++i)
    if (weights[i] > 0.)
    {
      affected.insert(affected.end(), {i / hull.nv, i % hull.nv});
      offsets.insert(offsets.end(), {moves[i].X(), moves[i].Y(), moves[i].Z()});
    }
  return moveSurfacePoles(kernel, face, affected, offsets, {}, {}, {}, {}, tolerance);
}
} // namespace BRepExt
