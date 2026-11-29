// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Operations.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepFilletExt_BlendChecks.hxx>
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

bool qualifies(const TopoDS_Face& face,
               const BlendFace&   blend,
               FilletConvexity    convexity,
               double             ceiling)
{
  const BRepAdaptor_Surface surface(face);
  if (convexity == FilletConvexity::Any && ceiling == 0.)
    return surface.GetType() != GeomAbs_Torus || blend.hasMinorSection;

  double                    radius;
  bool                      outward; // the parametric normal points away from the section's centre
  switch (surface.GetType())
  {
    case GeomAbs_Cylinder:
      radius  = surface.Cylinder().Radius();
      outward = surface.Cylinder().Direct();
      break;
    case GeomAbs_Sphere:
      radius  = surface.Sphere().Radius();
      outward = surface.Sphere().Direct();
      break;
    case GeomAbs_Torus: {
      // A ball rolls on rails of constant v. An elbow between rails of constant u has none.
      if (!blend.hasMinorSection)
        fail(operation,
             unsupported_geometry,
             "a filtered toroidal blend must have its section on the minor circle");
      radius = surface.Torus().MinorRadius();
      // Where a spindle torus passes inside its axis the parametric normal turns over.
      const double v = (surface.FirstVParameter() + surface.LastVParameter()) / 2;
      outward =
        surface.Torus().Direct() == (surface.Torus().MajorRadius() + radius * std::cos(v) > 0.);
      break;
    }
    default:
      fail(operation,
           unsupported_geometry,
           "the blend has no recognised circular section for the filter");
  }
  const bool convex = outward != (face.Orientation() == TopAbs_REVERSED);
  // The ceiling includes the model's absolute length tolerance.
  return (ceiling == 0. || radius <= ceiling + tolerance::length)
         && (convexity == FilletConvexity::Any || convex == (convexity == FilletConvexity::Convex));
}

std::vector<TopoDS_Shape> matching(OcctKernel&     kernel,
                                   uint32_t        id,
                                   FilletConvexity convexity,
                                   double          ceiling)
{
  const auto& shape = get(kernel, id);
  ShapeSet    faces;
  TopExp::MapShapes(shape, TopAbs_FACE, faces);
  std::vector<TopoDS_Shape> result;
  for (const auto& blend : blendFaces(shape, tolerance::length))
  {
    const auto& face = TopoDS::Face(faces(1 + blend.face));
    if (qualifies(face, blend, convexity, ceiling))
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
