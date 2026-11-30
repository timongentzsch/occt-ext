// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <GeomAlgoExt_ModelTolerance.hxx>
#include <BRepAlgoExt_Tolerance.hxx>
#include <BRepToolsExt_GeomUtil.hxx>
#include <BRepOffsetExt_Reconstruct.hxx>
#include <BRepFilletExt_Untouched.hxx>
#include <BRepToolsExt_History.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAdaptor_Curve2d.hxx>
#include <BRepPrim_Cylinder.hxx>
#include <TopoDS_Vertex.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BOPAlgo_Builder.hxx>
#include <BOPAlgo_PaveFiller.hxx>
#include <BOPDS_DS.hxx>
#include <BOPDS_FaceInfo.hxx>
#include <BOPDS_PaveBlock.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRep_Tool.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>
#include <cmath>
#include <gp_Cylinder.hxx>
#include <gp_Pln.hxx>

namespace BRepExt
{
namespace
{
TopoDS_Shape simplify(const TopoDS_Shape& shape, Lineage& lineage)
{
  ShapeUpgrade_UnifySameDomain unify(shape, true, true, false);
  unify.Build();
  lineage.throughHistory(unify.History());
  return unify.Shape();
}

bool usable(const TopoDS_Shape& shape)
{
  if (shape.IsNull() || !TopExp_Explorer(shape, TopAbs_SOLID).More()
      || !BRepCheck_Analyzer(shape).IsValid())
    return false;
  return !intersectsItself(shape);
}
} // namespace

void recordSupportContacts(BRepAlgoAPI_Common&              stage,
                           const std::vector<TopoDS_Shape>& sources,
                           const Lineage&                   facets,
                           const Handle(BRepTools_History)& contacts)
{
  contacts->Merge(stage.History());
  const auto&                                                   ds      = stage.DSFiller()->DS();
  const auto&                                                   builder = *stage.Builder();
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> result;
  TopExp::MapShapes(stage.Shape(), result);
  for (const auto& source : sources)
    for (const auto& facet : facets.of(source))
    {
      const int index = ds.Index(facet);
      if (index < 0 || !ds.HasFaceInfo(index))
        continue;
      const auto&                                                   info = ds.FaceInfo(index);
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> carriers;
      const auto                                                    append = [&](int i) {
        if (i < 0)
          return;
        i = ds.GetSameDomainIndex(i);
        const auto& cell = ds.Shape(i);
        const auto* images = builder.Images().Seek(cell);
        if (images)
          for (const auto& image : *images)
            carriers.Add(image);
        else
          carriers.Add(cell);
      };
      for (const auto* blocks : {&info.PaveBlocksIn(), &info.PaveBlocksOn(), &info.PaveBlocksSc()})
        for (const auto& block : *blocks)
        {
          const auto real = ds.RealPaveBlock(block);
          if (real->HasEdge())
            append(real->Edge());
          append(real->Pave1().Index());
          append(real->Pave2().Index());
        }
      for (const auto* vertices : {&info.VerticesIn(), &info.VerticesOn(), &info.VerticesSc()})
        for (const int vertex : *vertices)
          append(vertex);
      for (const auto& carrier : carriers)
      {
        const auto* same  = builder.ShapesSD().Seek(carrier);
        const auto& cell  = same ? *same : carrier;
        const int   found = result.FindIndex(cell);
        if (found && (cell.ShapeType() == TopAbs_EDGE || cell.ShapeType() == TopAbs_VERTEX))
          contacts->AddGenerated(source, result(found));
      }
    }
}

void supportIntersections(const TopoDS_Shape&              input,
                          const TopoDS_Shape&              result,
                          Lineage&                         supports,
                          const Handle(BRepTools_History)& contacts)
{
  // The generators here are the constructor's halfspaces, not fitted surfaces.
  // In a convex polyhedron their distinct facets meet in at most one ridge or
  // corner. More than three incident supports allow a non-simple corner to split.
  for (const auto type : {TopAbs_EDGE, TopAbs_VERTEX})
  {
    Adjacency incident;
    TopExp::MapShapesAndUniqueAncestors(input, type, TopAbs_FACE, incident);
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> products;
    TopExp::MapShapes(result, type, products);
    for (int i = 1; i <= incident.Extent(); ++i)
    {
      std::vector<TopoDS_Shape> images;
      for (const auto& product : products)
      {
        std::vector<gp_XYZ> normals;
        for (const auto& source : incident(i))
        {
          bool witnessed = false;
          for (const auto* cells : {&contacts->Modified(source), &contacts->Generated(source)})
            for (const auto& carrier : *cells)
            {
              for (TopExp_Explorer cell(carrier, type); cell.More(); cell.Next())
                witnessed = witnessed || cell.Current().IsSame(product);
            }
          if (witnessed)
            normals.push_back(
              BRepAdaptor_Surface(TopoDS::Face(source)).Plane().Axis().Direction().XYZ());
        }
        // Enumerate every independent basis, including non-simple corners. Rank
        // concerns the supplied plane coefficients; no angular cutoff is used.
        bool independent = false;
        for (size_t a = 0; a < normals.size(); ++a)
          for (size_t b = a + 1; b < normals.size(); ++b)
          {
            const auto cross = normals[a].Crossed(normals[b]);
            if (type == TopAbs_EDGE)
              independent = independent || cross.SquareModulus() != 0;
            else
              for (size_t c = b + 1; c < normals.size(); ++c)
                independent = independent || cross.Dot(normals[c]) != 0;
          }
        if (independent)
          images.push_back(product);
      }
      supports.set(incident.FindKey(i), std::move(images));
    }
  }
}

TopoDS_Shape reconstructOffset(const TopoDS_Shape&              solid,
                               const std::vector<TopoDS_Shape>& selected,
                               double                           distance,
                               double                           tolerance,
                               Lineage&                         faces)
{
  if (selected.size() != 1)
    return {};
  const auto          moved = TopoDS::Face(selected[0]);
  BRepAdaptor_Surface surface(moved);
  Adjacency           adjacency;
  TopExp::MapShapesAndAncestors(solid, TopAbs_EDGE, TopAbs_FACE, adjacency);
  TopoDS_Shape result;
  // A full cylindrical cavity bounded only by perpendicular planes may break
  // through surrounding walls. Recut its exact finite analytic cylinder.
  if (surface.GetType() == GeomAbs_Cylinder && moved.Orientation() == TopAbs_REVERSED
      && distance < 0
      && std::abs(surface.LastUParameter() - surface.FirstUParameter() - 2 * M_PI)
           < BRepExt::tolerance::angularResolution)
  {
    const auto c             = surface.Cylinder();
    bool       perpendicular = true;
    for (TopExp_Explorer e(moved, TopAbs_EDGE); e.More(); e.Next())
      for (const auto& f : adjacency.FindFromKey(e.Current()))
        if (!f.IsSame(moved))
        {
          BRepAdaptor_Surface s(TopoDS::Face(f));
          if (s.GetType() != GeomAbs_Plane
              || std::abs(s.Plane().Axis().Direction().Dot(c.Axis().Direction()))
                   < 1 - BRepExt::tolerance::angle)
            perpendicular = false;
        }
    if (perpendicular)
    {
      const auto start =
        c.Location().Translated(gp_Vec(c.Axis().Direction()) * surface.FirstVParameter());
      BRepPrimAPI_MakeCylinder cylinder(gp_Ax2(start, c.Axis().Direction()),
                                        c.Radius() - distance,
                                        surface.LastVParameter() - surface.FirstVParameter());
      const auto               tool      = cylinder.Shape();
      auto&                    primitive = cylinder.Cylinder();
      Lineage                  recut(solid);
      recut.set(moved, {primitive.LateralFace()});
      // The finite cylinder constructor supplies its two circular rims and its
      // periodic seam. Their roles are read in the input parameter domain.
      const double middle = (surface.FirstVParameter() + surface.LastVParameter()) / 2;
      for (TopExp_Explorer it(moved, TopAbs_EDGE); it.More(); it.Next())
      {
        const auto          edge = TopoDS::Edge(it.Current());
        BRepAdaptor_Curve2d curve(edge, moved);
        if (BRep_Tool::IsClosed(edge, moved))
        {
          recut.set(edge, {primitive.StartEdge()});
          for (TopExp_Explorer vt(edge, TopAbs_VERTEX); vt.More(); vt.Next())
          {
            const auto vertex = TopoDS::Vertex(vt.Current());
            const bool bottom = BRep_Tool::Parameters(vertex, moved).Y() < middle;
            recut.set(vertex,
                      {bottom ? primitive.BottomStartVertex() : primitive.TopStartVertex()});
          }
        }
        else
        {
          const bool bottom =
            curve.Value((curve.FirstParameter() + curve.LastParameter()) / 2).Y() < middle;
          recut.set(edge, {bottom ? primitive.BottomEdge() : primitive.TopEdge()});
        }
      }
      Untouched<BRepAlgoAPI_Cut> cut(solid, tool);
      if (cut.IsDone())
      {
        recut.through(cut);
        result = simplify(cut.Shape(), recut);
        faces  = std::move(recut);
      }
    }
  }
  if (surface.GetType() == GeomAbs_Plane)
  {
    const gp_Dir normal = orientedPlaneNormal(surface.Plane(), moved.Orientation());
    bool         convex = true;
    ShapeSet     vertices;
    TopExp::MapShapes(solid, TopAbs_VERTEX, vertices);
    for (TopExp_Explorer it(solid, TopAbs_FACE); it.More() && convex; it.Next())
    {
      const auto                face = TopoDS::Face(it.Current());
      const BRepAdaptor_Surface support(face);
      if (support.GetType() != GeomAbs_Plane)
      {
        convex = false;
        break;
      }
      const auto   plane = support.Plane();
      const gp_Pln outward(plane.Location(), orientedPlaneNormal(plane, face.Orientation()));
      for (const auto& vertex : vertices)
        if (outward.SignedDistance(BRep_Tool::Pnt(TopoDS::Vertex(vertex))) > tolerance * 10)
        {
          convex = false;
          break;
        }
    }
    if (convex)
    {
      FaceSet selectedPlane;
      selectedPlane.Add(moved);
      result = planarNeighbours(solid, selectedPlane, gp_Vec(normal) * distance, faces);
      if (!result.IsNull())
        result = simplify(result, faces);
    }
    else if (distance > 0)
    {
      // A prism extends the original neighbours only when they are perpendicular planes.
      for (TopExp_Explorer e(moved, TopAbs_EDGE); e.More(); e.Next())
        for (const auto& face : adjacency.FindFromKey(e.Current()))
          if (!face.IsSame(moved))
          {
            const BRepAdaptor_Surface neighbour(TopoDS::Face(face));
            if (neighbour.GetType() != GeomAbs_Plane
                || std::abs(neighbour.Plane().Axis().Direction().Dot(normal))
                     > BRepExt::tolerance::angle)
              return {};
          }
      std::string               why;
      std::vector<TopoDS_Shape> at;
      result = sweepFaces(solid, selected, distance, tolerance, faces, why, at);
    }
  }
  if (!usable(result))
    return {};
  faces.within(result);
  return solidIfSingle(result);
}
} // namespace BRepExt
