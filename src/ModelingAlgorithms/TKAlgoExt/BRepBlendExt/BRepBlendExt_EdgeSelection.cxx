// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Operations.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepBlendExt_Stages.hxx>

namespace BRepExt::blending
{
Blended blendSelected(const OcctKernel&            kernel,
                      const char*                  op,
                      uint32_t                     shape,
                      const std::vector<uint32_t>& edges,
                      EdgePropagation              propagation,
                      double                       first,
                      double                       second,
                      Law                          law,
                      double                       rho,
                      uint32_t                     reference,
                      const std::vector<int>&      counts,
                      const std::vector<double>&   sizes,
                      double                       angle,
                      bool                         deferredFit)
{
  if (propagation != EdgePropagation::SelectedOnly && propagation != EdgePropagation::Tangent)
    fail(op, invalid_input, "unknown tangent-edge propagation setting");
  if (law < Law::Conic || law > Law::Full)
    fail(op, invalid_input, "unknown section law");
  if (!counts.empty() && counts.size() != edges.size())
    fail(op, invalid_input, "one count of size places for each edge");
  Request request;
  request.operation = op;
  request.fitWork   = deferredFit ? FitWork::Deferred : FitWork::Bounded;
  request.body      = get(kernel, shape);
  request.edges     = subShapes(kernel, op, request.body, edges, TopAbs_EDGE);
  if (propagation == EdgePropagation::SelectedOnly)
    request.mayAdd = request.edges;
  request.first  = first;
  request.second = second;
  request.law    = law;
  request.rho    = rho;
  request.angle  = angle;
  if (reference)
    request.reference = subShapes(kernel, op, request.body, {reference}, TopAbs_FACE)[0];
  size_t next = 0;
  for (const int count : counts)
  {
    auto& points = request.radii.emplace_back();
    for (int k = 0; k < count; ++k, next += 2)
    {
      if (next + 1 >= sizes.size())
        fail(op, invalid_input, "fewer size places than counted");
      points.emplace_back(sizes[next], sizes[next + 1]);
    }
  }
  if (next != sizes.size())
    fail(op, invalid_input, "more size places than counted");
  Blended blended;
  try
  {
    blended = blend(request);
  }
  catch (const Standard_Failure& error)
  {
    // OpenCascade's own failures carry its type, often no text: name both.
    fail(op,
         no_solution,
         std::string("OpenCascade could not build the blend (") + error.ExceptionType()
           + (*error.what() ? std::string(": ") + error.what() : std::string()) + ")");
  }
  // The blend's size: its largest, where it changes along the edges.
  double size = std::max(first, second);
  for (const auto& points : request.radii)
    for (const auto& [place, at] : points)
      size = std::max(size, std::max(first, second) * at / first);
  if (propagation == EdgePropagation::SelectedOnly)
  {
    // A construction that joins supports or resolves an overrun can require another rail.
    // Its generating edge distinguishes a new blend from a trim on a neighbouring face.
    const auto chain = withTangent(request.body, request.edges, size);
    for (size_t i = request.edges.size(); i < chain.size(); ++i)
      for (const auto& generated : blended.history->Generated(chain[i]))
        if (generated.ShapeType() == TopAbs_FACE)
          fail(op,
               unsupported_geometry,
               "the blend requires an unselected tangent edge",
               {chain[i]});
  }
  accepted(op, request.body, blended.shape, size, &blended);
  return blended;
}
} // namespace BRepExt::blending
