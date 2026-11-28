// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Operations.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepAlgoExt_Geometry.hxx>
#include <GeomAlgoExt_ModelTolerance.hxx>

#include <BRepAdaptor_Surface.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>

#include <cmath>

namespace BRepExt
{
namespace
{
constexpr const char* operation = "removeFillets";

bool qualifies(const TopoDS_Face& face, FilletConvexity convexity, double ceiling)
{
  if (convexity == FilletConvexity::Any && ceiling == 0.)
    return true;

  const BRepAdaptor_Surface surface(face);
  double                    radius;
  bool                      direct;
  switch (surface.GetType())
  {
    case GeomAbs_Cylinder:
      radius = surface.Cylinder().Radius();
      direct = surface.Cylinder().Direct();
      break;
    case GeomAbs_Sphere:
      radius = surface.Sphere().Radius();
      direct = surface.Sphere().Direct();
      break;
    case GeomAbs_Torus:
      radius = surface.Torus().MinorRadius();
      direct = surface.Torus().Direct();
      if (surface.Torus().MajorRadius() <= radius)
        fail(operation, unsupported_geometry, "a filtered toroidal round must be a ring torus");
      break;
    default:
      fail(operation,
           unsupported_geometry,
           "the blend has no recognised circular section for the filter");
  }
  const bool convex = direct != (face.Orientation() == TopAbs_REVERSED);
  return (ceiling == 0. || radius <= ceiling)
         && (convexity == FilletConvexity::Any || convex == (convexity == FilletConvexity::Convex));
}

std::vector<TopoDS_Shape> matching(OcctKernel&     kernel,
                                   uint32_t        id,
                                   FilletConvexity convexity,
                                   double          ceiling)
{
  ShapeSet faces;
  TopExp::MapShapes(get(kernel, id), TopAbs_FACE, faces);
  const auto                topology = blendTopology(kernel, id, tolerance::length);
  std::vector<TopoDS_Shape> result;
  for (size_t i = 0; i < topology.size(); i += 3 + static_cast<size_t>(topology[i + 2]))
  {
    const auto& face = TopoDS::Face(faces(1 + static_cast<int>(topology[i])));
    if (qualifies(face, convexity, ceiling))
      result.push_back(face);
  }
  return result;
}
} // namespace

EvolutionData removeFillets(OcctKernel&             kernel,
                            uint32_t                shape,
                            const std::vector<int>& hashes,
                            int                     bound,
                            FilletConvexity         convexity,
                            double                  maxRadius)
{
  if (convexity < FilletConvexity::Any || convexity > FilletConvexity::Concave
      || !std::isfinite(maxRadius) || maxRadius < 0.)
    fail(operation, invalid_input, "expected a convexity and a finite nonnegative radius ceiling");
  const auto selected = matching(kernel, shape, convexity, maxRadius);
  if (selected.empty())
    fail(operation, nothing_removed, "no recognised fillet meets the filter");

  // Release the selection on every exit, and the result too if defeaturing was only partial.
  struct Handles
  {
    OcctKernel&           kernel;
    std::vector<uint32_t> ids;

    ~Handles()
    {
      for (const auto id : ids)
        release(kernel, id);
    }
  } temporary{kernel, {}};

  temporary.ids.reserve(selected.size() + 1);
  for (const auto& face : selected)
    temporary.ids.push_back(store(kernel, face));
  auto made = defeature(kernel, shape, temporary.ids, hashes, bound);
  temporary.ids.push_back(made.resultId);
  if (!matching(kernel, made.resultId, convexity, maxRadius).empty())
    fail(operation, no_solution, "the neighbouring faces did not close every qualifying fillet");
  temporary.ids.pop_back();
  return made;
}
} // namespace BRepExt
