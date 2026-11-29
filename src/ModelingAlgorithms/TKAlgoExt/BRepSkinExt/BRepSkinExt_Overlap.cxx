// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepSkinExt_Guided.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepAdaptor_CompCurve.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <ShapeAnalysis_Curve.hxx>
#include <BRep_Tool.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>

#include <array>
#include <cmath>

namespace BRepExt
{
EvolutionData skinTrimmed(OcctKernel&                  kernel,
                          const std::vector<uint32_t>& profiles,
                          const std::vector<uint32_t>& guides,
                          double                       tolerance,
                          bool                         trimGuides,
                          bool                         trimProfiles)
{
  const char* op = "skinTrimmed";
  if (profiles.size() < 2 || guides.empty() || !std::isfinite(tolerance) || tolerance <= 0.)
    fail(op,
         invalid_input,
         "two or more profiles, at least one guide and positive tolerance required");
  const auto ends = [&](uint32_t id) {
    const auto&                  shape = get(kernel, id);
    std::array<TopoDS_Vertex, 2> v;
    if (shape.ShapeType() == TopAbs_WIRE)
      TopExp::Vertices(TopoDS::Wire(shape), v[0], v[1]);
    else if (shape.ShapeType() == TopAbs_EDGE)
      TopExp::Vertices(TopoDS::Edge(shape), v[0], v[1]);
    else
      fail(op, invalid_input, "an open profile or guide must be an edge or wire");
    if (v[0].IsNull() || v[1].IsNull()
        || BRep_Tool::Pnt(v[0]).Distance(BRep_Tool::Pnt(v[1])) <= tolerance)
      fail(op, unsupported_geometry, "overlap limits require open profiles and guides");
    return v;
  };
  const auto bounded =
    [&](const std::vector<uint32_t>& family, const std::vector<uint32_t>& bounds, bool trim) {
      bool within = true;
      for (auto id : family)
      {
        const auto v = ends(id);
        if (trim || !within)
          continue;
        const auto touches = [&](int i, uint32_t side) {
          BRepExtrema_DistShapeShape gap(v[i], get(kernel, side));
          return gap.IsDone() && gap.Value() <= tolerance;
        };
        within = (touches(0, bounds.front()) && touches(1, bounds.back()))
                 || (touches(1, bounds.front()) && touches(0, bounds.back()));
      }
      return within;
    };
  const bool profileBounded = bounded(profiles, guides, trimProfiles) && guides.size() >= 2;
  const bool guideBounded   = bounded(guides, profiles, trimGuides);
  if (guideBounded && profileBounded)
    return skinGordon(kernel, profiles, guides, false, tolerance);
  if (guideBounded)
    return stored(kernel, guidedFace(kernel, profiles, guides, tolerance, trimGuides));
  if (profileBounded)
  {
    auto face = guidedFace(kernel, guides, profiles, tolerance, trimProfiles);
    // The transposed U follows the first guide and V follows the order of guides.
    // Compare both senses with the original profile direction and profile order.
    const auto advances = [&](uint32_t id, const std::vector<uint32_t>& bounds) {
      const auto&                 shape = get(kernel, id);
      const auto                  wire  = shape.ShapeType() == TopAbs_WIRE
                                            ? TopoDS::Wire(shape)
                                            : BRepBuilderAPI_MakeWire(TopoDS::Edge(shape)).Wire();
      const BRepAdaptor_CompCurve curve(wire);
      const auto                  station = [&](uint32_t other) {
        BRepExtrema_DistShapeShape gap(shape, get(kernel, other));
        gp_Pnt                     foot;
        double                     parameter;
        if (!gap.IsDone() || gap.NbSolution() != 1 || gap.Value() > tolerance
            || ShapeAnalysis_Curve()
                   .Project(curve, gap.PointOnShape1(1), tolerance, foot, parameter)
                 > tolerance)
          fail(op, no_solution, "cannot orient the retained grid at its outer crossings");
        return parameter;
      };
      const double first = station(bounds.front()), last = station(bounds.back());
      if (first == last)
        fail(op, no_solution, "the outer crossings coincide");
      return first < last;
    };
    if (advances(guides.front(), profiles) == advances(profiles.front(), guides))
      face.Reverse();
    return stored(kernel, face);
  }
  fail(op, unsupported_geometry, "the retained curves extend beyond the bounded grid");
}
} // namespace BRepExt
