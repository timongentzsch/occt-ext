// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_GeomUtil.hxx>
#include <BRepAdaptor_CompCurve.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepGProp.hxx>
#include <BRepLib_FindSurface.hxx>
#include <GProp_GProps.hxx>
#include <Geom_Plane.hxx>
#include <BRepTools.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>

namespace BRepExt
{
namespace
{
// The composed operations use session handles. Only the completed pipe belongs to the caller.
struct LocalShape
{
  OcctKernel& kernel;
  uint32_t    id;

  ~LocalShape() { release(kernel, id); }

  TopoDS_Shape shape() const { return get(kernel, id); }
};

TopoDS_Wire asWire(const TopoDS_Shape& shape)
{
  if (shape.ShapeType() == TopAbs_WIRE)
    return TopoDS::Wire(shape);
  if (shape.ShapeType() == TopAbs_EDGE)
    return BRepBuilderAPI_MakeWire(TopoDS::Edge(BRepBuilderAPI_Copy(shape).Shape())).Wire();
  fail("pipe", invalid_input, "expected an edge or wire");
}

gp_Ax2 startFrame(const TopoDS_Wire& path, Vec3 reference)
{
  BRepAdaptor_CompCurve curve(path, true);
  gp_Pnt                origin;
  gp_Vec                tangent;
  curve.D1(curve.FirstParameter(), origin, tangent);
  if (tangent.Magnitude() <= gp::Resolution())
    fail("pipe", invalid_input, "path has no start tangent");
  const gp_Dir normal(tangent);
  const gp_Vec x(reference.x, reference.y, reference.z);
  if (x.SquareMagnitude() == 0)
    return gp_Ax2(origin, normal);
  if (x.Magnitude() <= gp::Resolution() || gp_Dir(x).IsParallel(normal, Precision::Angular()))
    fail("pipe", invalid_input, "reference direction must project into the start plane");
  return gp_Ax2(origin, normal, gp_Dir(x));
}

// The framed builder ranks candidate stations by distance to the wire's linear centroid.
// A unique minimum at the start wins both its nearest-point and its plane-crossing search.
void checkStartStation(const TopoDS_Wire& wire,
                       const TopoDS_Wire& path,
                       const gp_Pnt&      start,
                       double             tol)
{
  GProp_GProps props;
  BRepGProp::LinearProperties(wire, props);
  const auto                 centre = BRepBuilderAPI_MakeVertex(props.CentreOfMass()).Vertex();
  BRepExtrema_DistShapeShape nearest(centre, path);
  const auto                 first = BRepTools_WireExplorer(path).CurrentVertex();
  if (!nearest.IsDone() || nearest.NbSolution() != 1 || !nearest.SupportOnShape2(1).IsSame(first))
    fail("pipe",
         unsupported_geometry,
         "the twisted custom boundary needs a unique nearest station at the path start");

  // An open wire can carry a supporting plane different from the authored section plane.
  BRepLib_FindSurface flat(BRepBuilderAPI_Copy(wire).Shape(), -1, true);
  if (flat.Found()
      && occ::down_cast<Geom_Plane>(flat.Surface())
             ->Pln()
             .Transformed(flat.Location().Transformation())
             .Distance(start)
           > tol)
    fail("pipe", unsupported_geometry, "the twisted custom boundary plane misses the path start");
}

TopoDS_Shape difference(const TopoDS_Shape& outside, const TopoDS_Shape& inside)
{
  BRepAlgoAPI_Cut cut;
  cut.SetArguments({outside});
  cut.SetTools({inside});
  cut.SetToFillHistory(false);
  cut.Build();
  if (!cut.IsDone() || cut.HasErrors() || !TopExp_Explorer(cut.Shape(), TopAbs_FACE).More()
      || !BRepCheck_Analyzer(cut.Shape()).IsValid())
    fail("pipe", no_solution, "could not form the hollow section or body");
  return cut.Shape();
}

TopoDS_Wire pipeBoundary(const gp_Ax2& frame, int vertices, double radius)
{
  if (vertices == 0)
    return BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(frame, radius)).Edge()).Wire();
  BRepBuilderAPI_MakePolygon polygon;
  for (int i = 0; i < vertices; ++i)
  {
    const double a = 2 * M_PI * i / vertices;
    polygon.Add(frame.Location().Translated(
      (gp_Vec(frame.XDirection()) * std::cos(a) + gp_Vec(frame.YDirection()) * std::sin(a))
      * radius));
  }
  polygon.Close();
  if (!polygon.IsDone())
    fail("pipe", no_solution, "polygon section could not be built");
  return polygon.Wire();
}

// Prepare one section in the first path frame, including all material around its boundaries.
TopoDS_Shape pipeSection(OcctKernel& kernel, const gp_Ax2& frame, const PipeOptions& o, double tol)
{
  TopoDS_Shape section;
  TopoDS_Wire  hole;
  if (o.customProfile)
  {
    section = BRepBuilderAPI_Copy(get(kernel, o.customProfile)).Shape();
    if (section.ShapeType() != TopAbs_FACE)
      section = asWire(section);
    if (!BRepCheck_Analyzer(section).IsValid())
      fail("pipe", invalid_input, "custom section is invalid");
    gp_Trsf toXY;
    toXY.SetTransformation(frame);
    Bnd_Box box;
    BRepBndLib::AddOptimal(section.Moved(TopLoc_Location(toXY)), box, false, false);
    if (box.IsVoid() || box.IsOpen() || box.CornerMin().Z() < -tol || box.CornerMax().Z() > tol)
      fail("pipe", invalid_input, "custom section must lie in the first trimmed start plane");
  }
  else
  {
    const double radius = o.diameter / 2.;
    // The apothem of a regular polygon changes by the perpendicular wall thickness.
    const double offset =
      radius + (o.vertexCount ? o.thickness / std::cos(M_PI / o.vertexCount) : o.thickness);
    if (offset <= 0.)
      fail("pipe", no_solution, "the wall consumes the starting region");
    section = pipeBoundary(frame, o.vertexCount, std::max(radius, offset));
    if (o.thickness != 0.)
      hole = TopoDS::Wire(pipeBoundary(frame, o.vertexCount, std::min(radius, offset)).Reversed());
  }

  if (section.ShapeType() == TopAbs_WIRE)
  {
    if (!BRep_Tool::IsClosed(section))
    {
      if (o.thickness != 0)
        fail("pipe", unsupported_geometry, "a wall needs a closed region");
      return section;
    }
    BRepBuilderAPI_MakeFace face(gp_Pln(frame), TopoDS::Wire(section), true);
    if (face.IsDone() && !hole.IsNull())
      face.Add(hole);
    if (!face.IsDone() || !BRepCheck_Analyzer(face.Face()).IsValid())
      fail("pipe", invalid_input, "section must bound a valid planar region");
    section = face.Face();
  }
  if (!o.customProfile || o.thickness == 0)
    return section;
  const LocalShape nominal{kernel, store(kernel, section)};
  const LocalShape offset{
    kernel,
    offsetRegion(kernel, nominal.id, o.thickness, OffsetGap::Natural, tol).resultId};
  return o.thickness > 0 ? difference(offset.shape(), section)
                         : difference(section, offset.shape());
}
} // namespace

EvolutionData pipe(OcctKernel&                  kernel,
                   const std::vector<uint32_t>& paths,
                   const PipeOptions&           o,
                   double                       tol)
{
  if (paths.empty() || !std::isfinite(tol) || tol <= 0 || !finite(o.referenceDirection)
      || !std::isfinite(o.start) || !std::isfinite(o.end) || o.start < 0 || o.end > 1
      || o.start >= o.end || !std::isfinite(o.scale) || o.scale <= 0 || !std::isfinite(o.angle)
      || !std::isfinite(o.twist) || std::abs(o.twist) > 8 * M_PI || !std::isfinite(o.thickness)
      || (o.thickness != 0 && std::abs(o.thickness) <= tol) || o.corner < SweepCorner::Transformed
      || o.corner > SweepCorner::Round)
    fail("pipe",
         invalid_input,
         "invalid paths, distances, scale, angle, twist, wall, corner or tolerance");
  if (!o.customProfile
      && (!std::isfinite(o.diameter) || o.diameter <= 0
          || (o.vertexCount != 0 && o.vertexCount < 3)))
    fail("pipe",
         invalid_input,
         "section needs a positive diameter and zero or at least three vertices");

  try
  {
    gp_Ax2                         first;
    TopoDS_Shape                   section;
    NCollection_List<TopoDS_Shape> results;
    for (const uint32_t id : paths)
    {
      TopoDS_Wire spine     = asWire(get(kernel, id));
      int         traversed = 0;
      bool        usable    = false;
      for (BRepTools_WireExplorer it(spine); it.More(); it.Next(), ++traversed)
        usable |= !BRep_Tool::Degenerated(it.Current());
      if (!usable || traversed != spine.NbChildren() || !BRepCheck_Analyzer(spine).IsValid())
        fail("pipe", invalid_input, "path must be one valid wire with a nondegenerate edge");
      if (o.start != 0 || o.end != 1)
      {
        const LocalShape full{kernel, store(kernel, spine)};
        const LocalShape part{kernel, trimPath(kernel, full.id, o.start, o.end).resultId};
        spine = TopoDS::Wire(part.shape());
      }
      if (BRep_Tool::IsClosed(spine) && (o.twist != 0 || o.scale != 1))
        fail("pipe", unsupported_geometry, "end scale and twist need an open path");
      gp_Ax2 frame = startFrame(spine, o.referenceDirection);
      if (section.IsNull())
      {
        first   = frame;
        section = pipeSection(kernel, first, o, tol);
      }
      frame.Rotate(frame.Axis(), o.angle);
      gp_Trsf place;
      place.SetDisplacement(first, frame);
      const TopoDS_Shape placed = BRepBuilderAPI_Transform(section, place, true).Shape();
      const LocalShape   path{kernel, store(kernel, spine)};
      SweepOptions       settings;
      settings.twist  = o.twist;
      settings.scale  = o.scale;
      settings.corner = o.corner;
      auto swept      = [&](const TopoDS_Wire& wire, bool solid) {
        if (o.customProfile && o.twist != 0)
          checkStartStation(wire, spine, frame.Location(), tol);
        const LocalShape profile{kernel, store(kernel, wire)};
        settings.solid = solid;
        return LocalShape{kernel, sweep(kernel, profile.id, path.id, settings, tol).resultId}
          .shape();
      };
      if (placed.ShapeType() == TopAbs_WIRE)
        results.Append(swept(TopoDS::Wire(placed), false));
      for (TopExp_Explorer faces(placed, TopAbs_FACE); faces.More(); faces.Next())
      {
        const TopoDS_Face face  = TopoDS::Face(faces.Current());
        const TopoDS_Wire outer = BRepTools::OuterWire(face);
        TopoDS_Shape      solid = swept(outer, true);
        for (TopExp_Explorer wires(face, TopAbs_WIRE); wires.More(); wires.Next())
          if (!wires.Current().IsSame(outer))
            solid = difference(solid, swept(TopoDS::Wire(wires.Current()), true));
        solid = singleSolid(solid);
        if (solid.IsNull())
          fail("pipe", no_solution, "section did not sweep to a single solid");
        results.Append(solid);
      }
    }
    if (results.Size() == 1)
      return stored(kernel, results.First());
    BRep_Builder    builder;
    TopoDS_Compound all;
    builder.MakeCompound(all);
    for (const auto& result : results)
      builder.Add(all, result);
    return stored(kernel, all);
  }
  catch (const Standard_Failure& error)
  {
    fail("pipe", no_solution, error.what());
  }
}
} // namespace BRepExt
