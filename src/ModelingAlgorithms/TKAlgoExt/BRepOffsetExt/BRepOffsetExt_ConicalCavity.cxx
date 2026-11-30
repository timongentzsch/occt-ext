// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepOffsetExt_Solid.hxx>
#include <BRepFilletExt_Untouched.hxx>
#include <BRepAlgoExt_FillHoles.hxx>
#include <GeomAlgoExt_Cancel.hxx>
#include <GeomAlgoExt_ModelTolerance.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBndLib.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepOffset_Analyse.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <TopExp.hxx>
#include <TopoDS.hxx>

#include <algorithm>
#include <cmath>

namespace BRepExt
{
bool joinsClose(const TopoDS_Shape&, const BRepOffset_Analyse&, double, const ShapeSet&);

std::optional<TopoDS_Shape> clipConicalWalls(const TopoDS_Shape&              solid,
                                             const std::vector<TopoDS_Shape>& openings,
                                             double                           wall,
                                             double                           tolerance,
                                             OffsetJoin                       join,
                                             Lineage&                         walls,
                                             ShapeSet&                        sealed)
{
  struct Constraint
  {
    TopoDS_Face  source, side;
    TopoDS_Shape original, interior;
    gp_Ax3       frame;
  };

  const auto contained = [](const TopoDS_Shape& shape, const TopoDS_Shape& domain) {
    Untouched<BRepAlgoAPI_Cut> outside(shape, domain);
    checkCancelled("shell");
    if (!outside.IsDone() || outside.HasErrors())
      fail("shell", no_solution, "could not establish containment for the clipped wall");
    return !TopExp_Explorer(outside.Shape(), TopAbs_SOLID).More();
  };
  std::vector<Constraint> cones;
  ShapeSet                faces, fixed;
  TopExp::MapShapes(solid, TopAbs_FACE, faces);
  for (const auto& opening : openings)
    fixed.Add(opening);
  Bnd_Box bounds;
  for (const auto& shape : faces)
  {
    const auto                face = TopoDS::Face(shape);
    const BRepAdaptor_Surface surface(face);
    if (fixed.Contains(face) || surface.GetType() != GeomAbs_Cone)
      continue;
    const auto cone = surface.Cone();
    if (cone.Direct() == (face.Orientation() == TopAbs_REVERSED))
      continue;
    const double angle = cone.SemiAngle(), sine = std::sin(angle);
    const double r0      = cone.RefRadius() + surface.FirstVParameter() * sine;
    const double r1      = cone.RefRadius() + surface.LastVParameter() * sine;
    const double nearest = std::min(std::abs(r0), std::abs(r1));
    if (r0 * r1 > 0 && nearest * std::cos(angle) > wall)
      continue;
    if (r0 * r1 < 0 && nearest > Precision::Confusion())
      fail("shell", no_solution, "a retained face crosses both nappes of its cone", {face});

    auto axis = cone.Axis().Direction();
    if ((angle < 0) != (r0 + r1 < 0))
      axis.Reverse();
    if (bounds.IsVoid())
    {
      if (!BRepCheck_Analyzer(solid).IsValid())
        fail("shell", invalid_input, "clipping a singular offset requires a valid input solid");
      BRepBndLib::Add(solid, bounds);
    }
    const auto   apex   = cone.Apex();
    const double height = apex.Distance(bounds.CornerMin()) + 2 * std::sqrt(bounds.SquareExtent());
    // The parallel meridian has radius R - k*z - t*sqrt(1+k*k). Its positive
    // branch starts t/abs(sin(angle)) farther along the axis.
    const auto interior = [&](double t) {
      const gp_Ax2 frame(apex.Translated(gp_Vec(axis) * (t / std::abs(sine))),
                         axis,
                         cone.Position().XDirection());
      return BRepPrimAPI_MakeCone(frame, 0, height * std::abs(std::tan(angle)), height);
    };
    auto support = interior(0);
    auto inset   = interior(wall);
    if (DistanceTo(inset.Shape()).from(solid).value_or(0.0) > Precision::Confusion()
        && contained(solid, support.Shape()))
      return TopoDS_Shape();
    fixed.Add(face);
    cones.push_back(
      {face, inset.Cone().LateralFace(), support.Shape(), inset.Shape(), inset.Cone().Axes()});
  }
  if (cones.empty())
    return std::nullopt;
  TopoDS_Shape work = solid;
  if (fixed.Extent() < faces.Extent())
  {
    for (const auto& face : faces)
      if (!fixed.Contains(face))
      {
        const auto fate = classifyForOffset(face, -wall);
        if (!fate.vanish.empty() || !fate.partial.empty())
          fail("shell", no_solution, "another retained face also reaches its focal radius", {face});
      }
    if (join != OffsetJoin::Intersection && faces.Extent() - fixed.Extent() > 1)
    {
      BRepOffset_Analyse analysis;
      analysis.Perform(solid, Precision::Angular(), progress(true)->Start());
      checkCancelled("shell");
      if (!joinsClose(solid, analysis, -wall, fixed))
        return std::nullopt;
    }
    work = offsetBody(solid, -wall, tolerance, join, {fixed.begin(), fixed.end()}, 0, walls);
    if (work.IsNull())
      fail("shell", no_solution, "the other retained faces could not form a valid inset");
  }
  for (const auto& cone : cones)
  {
    auto domain = cone.interior;
    if (!contained(work, cone.original))
    {
      // Around a protruding face, the material behind its attachment is also
      // inside the body. Closing the actual attachment loops supplies that region.
      if (join != OffsetJoin::Intersection)
        fail("shell",
             no_solution,
             "the requested join cannot close this conical attachment",
             {cone.source});
      const auto feature = featuresOf(work, walls.of(cone.source));
      const auto base    = fillHoles(work, feature);
      if (feature.empty() || !base.rest.empty() || base.shape.IsNull() || base.shape.IsSame(work)
          || !contained(base.shape, work))
        fail("shell",
             no_solution,
             "the surfaces adjoining the conical wall cannot close its local inset",
             {cone.source});
      Untouched<BRepAlgoAPI_Fuse> before(base.shape, cone.original);
      if (!before.IsDone() || before.HasErrors() || !contained(work, before.Shape()))
        fail("shell",
             no_solution,
             "the conical support does not bound the attached material",
             {cone.source});
      Untouched<BRepAlgoAPI_Fuse> after(base.shape, cone.interior);
      if (!after.IsDone() || after.HasErrors())
        fail("shell",
             no_solution,
             "the neighbouring inset walls could not meet the cone",
             {cone.source});

      Lineage boundary(walls);
      boundary.throughHistory(base.history);
      boundary.within(base.shape);
      boundary.set(cone.source, {cone.side});
      boundary.through(after);
      domain = after.Shape();
      for (const auto& face : faces)
      {
        auto images = walls.of(face);
        if (face.IsSame(cone.source))
          images.clear();
        const auto& extension = boundary.of(face);
        images.insert(images.end(), extension.begin(), extension.end());
        walls.set(face, std::move(images));
      }
    }
    else
      walls.set(cone.source, {cone.side});
    DistanceTo distance(domain);
    for (const auto& opening : openings)
      if (distance.from(opening).value_or(0.0) > Precision::Confusion())
        sealed.Add(opening);

    Untouched<BRepAlgoAPI_Common> inside(work, domain);
    checkCancelled("shell");
    if (!inside.IsDone() || inside.HasErrors())
      fail("shell",
           no_solution,
           "the inset could not be clipped to its conical support",
           {cone.source});
    const auto next = singleSolid(inside.Shape());
    if (next.IsNull())
    {
      if (!TopExp_Explorer(inside.Shape(), TopAbs_SOLID).More())
      {
        gp_Trsf toAxis;
        toAxis.SetTransformation(cone.frame);
        Bnd_Box axial;
        BRepBndLib::AddOptimal(work.Moved(TopLoc_Location(toAxis)), axial, false, false);
        const double magnitude =
          bounds.CornerMin().XYZ().Modulus() + std::sqrt(bounds.SquareExtent());
        const double contact =
          std::min(Precision::Confusion(), BRepExt::tolerance::rounding(magnitude));
        if ((domain.IsSame(cone.interior) && axial.CornerMax().Z() <= contact)
            || distance.from(work).value_or(0.0) > Precision::Confusion())
          return TopoDS_Shape();
      }
      fail("shell",
           no_solution,
           "the clipped cavity is disconnected or below resolution",
           {cone.source});
    }
    if (TopExp_Explorer(inside.Shape(), TopAbs_FACE, TopAbs_SOLID).More())
      fail("shell",
           no_solution,
           "the clipped inset contains a face outside its solid",
           {cone.source});
    walls.through(inside);
    walls.within(next);
    work = next;
  }
  return work;
}

std::optional<ConeCavity> clippedConeCavity(const TopoDS_Shape&              solid,
                                            const std::vector<TopoDS_Shape>& openings,
                                            double                           wall,
                                            Lineage&                         walls)
{
  if (openings.empty())
    return std::nullopt;
  Lineage    staged(walls);
  ShapeSet   sealed;
  const auto tool = clipConicalWalls(solid,
                                     openings,
                                     wall,
                                     Precision::Confusion(),
                                     OffsetJoin::Intersection,
                                     staged,
                                     sealed);
  if (!tool || sealed.Extent() > 1)
    return std::nullopt;
  walls = std::move(staged);
  return ConeCavity{*tool, sealed.IsEmpty() ? TopoDS_Face() : TopoDS::Face(sealed(1))};
}
} // namespace BRepExt
