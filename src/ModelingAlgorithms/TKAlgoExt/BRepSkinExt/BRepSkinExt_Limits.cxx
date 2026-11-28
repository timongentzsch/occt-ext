// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepSkinExt_ThroughSections.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>

#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Tool.hxx>
#include <ShapeAnalysis_Curve.hxx>
#include <Precision.hxx>
#include <TopoDS.hxx>

#include <algorithm>
#include <cmath>
#include <optional>

namespace BRepExt
{
namespace
{
constexpr const char* op = "skinSections";

// An integer is a junction. Between junctions the fraction is of that edge's oriented parameter.
double station(const std::vector<TopoDS_Edge>& edges,
               bool                            closed,
               const gp_Pnt&                   pick,
               double                          tolerance)
{
  std::optional<double> found;
  for (size_t i = 0; i < edges.size(); ++i)
  {
    const BRepAdaptor_Curve curve(edges[i]);
    double                  t;
    gp_Pnt                  foot;
    if (ShapeAnalysis_Curve().Project(curve, pick, tolerance, foot, t) > tolerance)
      continue;
    const double a = curve.FirstParameter(), b = curve.LastParameter();
    if (!(b > a))
      fail(op, invalid_input, "a profile edge has no parameter range");
    double s =
      i + std::clamp((edges[i].Orientation() == TopAbs_REVERSED ? b - t : t - a) / (b - a), 0., 1.);
    if (closed && s == edges.size())
      s = 0.;
    if (found && std::abs(*found - s) > Precision::PConfusion())
      fail(op, invalid_input, "a limit belongs to more than one place on its profile");
    found = s;
  }
  if (!found)
    fail(op, invalid_input, "a limit point is outside its profile tolerance");
  return *found;
}

TopoDS_Wire crop(OcctKernel& kernel, const LoftRange& range, double tolerance)
{
  const auto& shape = get(kernel, range.profile);
  TopoDS_Wire wire;
  if (shape.ShapeType() == TopAbs_EDGE)
    wire = BRepBuilderAPI_MakeWire(TopoDS::Edge(shape)).Wire();
  else if (shape.ShapeType() == TopAbs_WIRE)
    wire = TopoDS::Wire(shape);
  else
    fail(op, invalid_input, "a limit profile must be an edge or wire");
  if (range.startPoint || range.endPoint)
  {
    std::vector<TopoDS_Edge> edges;
    for (BRepTools_WireExplorer it(wire); it.More(); it.Next())
      edges.push_back(it.Current());
    if (edges.empty())
      fail(op, invalid_input, "a limit profile is empty");
    const bool closed = BRep_Tool::IsClosed(wire);
    const auto at     = [&](uint32_t id, double fallback) {
      if (!id)
        return fallback;
      const auto& point = get(kernel, id);
      if (point.ShapeType() != TopAbs_VERTEX)
        fail(op, invalid_input, "a limit must be a point");
      return station(edges, closed, BRep_Tool::Pnt(TopoDS::Vertex(point)), tolerance);
    };
    const auto   start = range.reverse ? range.endPoint : range.startPoint;
    const auto   end   = range.reverse ? range.startPoint : range.endPoint;
    const double n = double(edges.size()), a = at(start, 0.);
    double       b = at(end, n);
    if (closed && (b < a || (!start && b == 0.)))
      b += n;
    if (!(b > a))
      fail(op, invalid_input, "limits must enclose a directed profile interval");

    BRepBuilderAPI_MakeWire trimmed;
    for (size_t i = size_t(a); double(i) < b; ++i)
    {
      auto         edge = edges[i % edges.size()];
      const double lo = std::max(a - i, 0.), hi = std::min(b - i, 1.);
      if (lo > 0. || hi < 1.)
      {
        double     first, last;
        const auto curve = BRep_Tool::Curve(edge, first, last);
        if (curve.IsNull())
          fail(op, unsupported_geometry, "profile edge has no spatial curve");
        const bool              back = edge.Orientation() == TopAbs_REVERSED;
        const double            from = first + (last - first) * (back ? 1. - hi : lo);
        const double            to   = first + (last - first) * (back ? 1. - lo : hi);
        BRepBuilderAPI_MakeEdge part(curve, from, to);
        if (!part.IsDone())
          fail(op, no_solution, "could not trim an edge at the limit");
        edge = part.Edge();
        if (back)
          edge.Reverse();
      }
      trimmed.Add(edge);
      if (!trimmed.IsDone())
        fail(op, no_solution, "trimmed profile is disconnected");
    }
    wire = trimmed.Wire();
  }
  if (range.reverse)
    wire.Reverse();
  return wire;
}
} // namespace

EvolutionData skinSections(OcctKernel&                   kernel,
                           const std::vector<LoftRange>& sections,
                           const LoftOptions&            options,
                           double                        tolerance)
{
  if (sections.size() < 2 || !std::isfinite(tolerance) || tolerance <= 0.)
    fail(op, invalid_input, "two or more profiles and positive finite tolerance required");
  if (options.loop && (sections.size() < 3 || options.solid || options.ruled))
    fail(op, invalid_input, "a loop needs at least three profiles and a smooth sheet");
  std::vector<TopoDS_Wire> wires;
  for (const auto& section : sections)
  {
    auto wire = crop(kernel, section, tolerance);
    if (options.solid && !BRep_Tool::IsClosed(wire))
      fail(op, invalid_input, "a solid loft requires closed sections after trimming");
    if (options.loop && !wires.empty()
        && BRep_Tool::IsClosed(wire) != BRep_Tool::IsClosed(wires.front()))
      fail(op, invalid_input, "loop sections must be all open or all closed");
    wires.push_back(wire);
  }
  if (options.loop)
  {
    for (size_t i = 0; i < sections.size(); ++i)
      for (size_t j = 0; j < i; ++j)
        if (get(kernel, sections[i].profile).IsSame(get(kernel, sections[j].profile)))
          fail(op, invalid_input, "give each loop section once");
    wires.push_back(wires.front());
  }
  return stored(kernel, throughWires(wires, {}, {}, options.solid, options.ruled, options.loop));
}
} // namespace BRepExt
