// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <gtest/gtest.h>

#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <gp_Circ.hxx>

namespace
{
using namespace BRepExt;
using namespace BRepExtTest;

TopoDS_Wire circle(const gp_Ax2& frame, double radius)
{
  return BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(frame, radius))).Wire();
}

TopoDS_Face perforate(const TopoDS_Face& support, double radius)
{
  const BRepAdaptor_Surface surface(support);
  double                    u0, u1, v0, v1;
  BRepTools::UVBounds(support, u0, u1, v0, v1);
  const auto              plane = surface.Plane();
  const gp_Ax2            location(surface.Value((u0 + u1) * .5, (v0 + v1) * .5),
                                   plane.Axis().Direction(),
                                   plane.XAxis().Direction());
  BRepBuilderAPI_MakeFace trim(TopoDS::Face(support.Oriented(TopAbs_FORWARD)));
  trim.Add(TopoDS::Wire(circle(location, radius).Reversed()));
  return TopoDS::Face(trim.Face().Oriented(support.Orientation()));
}

TEST(BRepPatchExt, PlanarMethodMeetsSupportedHoleRimsAndRefusesSpatialContacts)
{
  const gp_Pln plane(gp_Ax3(gp_Pnt(5., -2., 1.), gp_Dir(2., 1., 3.), gp_Dir(1., -2., 0.)));
  for (const double radius : {2., 4.5})
  {
    const auto support = perforate(BRepBuilderAPI_MakeFace(plane, -8., 8., -7., 7.).Face(), radius);
    const uint32_t held  = store(session(), support);
    const auto     outer = BRepTools::OuterWire(support);
    for (TopExp_Explorer w(support, TopAbs_WIRE); w.More(); w.Next())
    {
      if (outer.IsSame(w.Current()))
        continue;
      std::vector<uint32_t> rim;
      for (TopExp_Explorer e(w.Current(), TopAbs_EDGE); e.More(); e.Next())
        rim.push_back(store(session(), e.Current()));
      const auto patchHole = [&](const std::vector<double>& points) {
        return patch(session(),
                     rim,
                     std::vector<uint32_t>(rim.size(), held),
                     std::vector<int>(rim.size(), 2),
                     {},
                     points,
                     1.e-5,
                     1.,
                     .1,
                     PatchMethod::Planar);
      };
      const auto out  = patchHole({});
      const auto face = TopoDS::Face(get(session(), out.evolution.resultId));
      ASSERT_EQ(BRepAdaptor_Surface(face).GetType(), GeomAbs_Plane);
      EXPECT_NEAR(area(face), M_PI * radius * radius, 1.e-7);
      const gp_Pnt lifted = plane.Location().Translated(gp_Vec(plane.Axis().Direction()));
      EXPECT_THROW(patchHole({lifted.X(), lifted.Y(), lifted.Z()}), Failure);
    }
  }
}

TEST(BRepPatchExt, PlanarMethodRefusesASkewRimAndOtherControls)
{
  for (const double lift : {0., 1.})
  {
    const gp_Pnt          corners[] = {{0., 0., 0.}, {4., 0., 0.}, {4., 3., lift}, {0., 3., 0.}};
    std::vector<uint32_t> rim;
    for (int i = 0; i < 4; ++i)
      rim.push_back(
        store(session(), BRepBuilderAPI_MakeEdge(corners[i], corners[(i + 1) % 4]).Edge()));
    const auto reason = [&](const PatchControls& controls) -> std::string {
      try
      {
        const auto out = patch(session(),
                               rim,
                               {0, 0, 0, 0},
                               {0, 0, 0, 0},
                               {},
                               {},
                               1.e-5,
                               1.,
                               .1,
                               PatchMethod::Planar,
                               -1,
                               controls);
        const auto face = TopoDS::Face(get(session(), out.evolution.resultId));
        EXPECT_EQ(BRepAdaptor_Surface(face).GetType(), GeomAbs_Plane);
        EXPECT_NEAR(area(face), 12., 1.e-9);
      }
      catch (const Failure& failure)
      {
        return failure.reason;
      }
      return "success";
    };
    EXPECT_EQ(reason({}), lift == 0. ? "success" : no_solution);
    PatchControls spans;
    spans.quality = PatchQuality::High;
    EXPECT_EQ(reason(spans), invalid_input);
  }
}

TEST(BRepPatchExt, SheetHolesRestoreWindowsOnDifferentFacesAsOneSolid)
{
  for (const int windows : {1, 4})
  {
    const auto            box = BRepPrimAPI_MakeBox(14., 10., 8.).Shape();
    std::vector<uint32_t> sheets;
    for (TopExp_Explorer f(box, TopAbs_FACE); f.More(); f.Next())
    {
      auto face = TopoDS::Face(f.Current());
      if (static_cast<int>(sheets.size()) < windows)
        face = perforate(face, 1.);
      sheets.push_back(store(session(), face));
    }
    const auto  out   = patchSheetHoles(session(), sheets, 1.e-6);
    const auto& solid = get(session(), out.resultId);
    EXPECT_EQ(solid.ShapeType(), TopAbs_SOLID);
    EXPECT_NEAR(volume(solid), 1120., 1.e-6);
    EXPECT_NEAR(area(solid), 664., 1.e-6);
    EXPECT_EQ(facesWhere(solid, [](const double*) { return true; }).size(), 6u);
    ASSERT_FALSE(out.history.IsNull());
    EXPECT_FALSE(out.history->Modified(get(session(), sheets.front())).IsEmpty());
  }
}

TEST(BRepPatchExt, SheetHolesRestoreAWindowInARoundWallOnItsOwnSurface)
{
  // The windows lie opposite the wall's seam, so each is an inner trim of the cylindrical face.
  for (const double halfWidth : {1., 2.})
  {
    const auto cylinder = BRepPrimAPI_MakeCylinder(3., 7.).Shape();
    const auto tool =
      BRepPrimAPI_MakeBox(gp_Pnt(-5., -halfWidth, 2.), gp_Pnt(-2., halfWidth, 5.)).Shape();
    const auto open =
      BRepAlgoAPI_Cut(TopExp_Explorer(cylinder, TopAbs_SHELL).Current(), tool).Shape();
    ASSERT_LT(area(open), 2. * M_PI * 3. * (3. + 7.) - 3. * 2. * halfWidth);
    std::vector<uint32_t> sheets;
    for (TopExp_Explorer f(open, TopAbs_FACE); f.More(); f.Next())
      sheets.push_back(store(session(), f.Current()));
    ASSERT_EQ(sheets.size(), 3u);
    const auto& solid = get(session(), patchSheetHoles(session(), sheets, 1.e-6).resultId);
    EXPECT_EQ(solid.ShapeType(), TopAbs_SOLID);
    EXPECT_TRUE(BRepCheck_Analyzer(solid).IsValid());
    EXPECT_NEAR(volume(solid), M_PI * 9. * 7., 1.e-6);
    EXPECT_NEAR(area(solid), 2. * M_PI * 3. * (3. + 7.), 1.e-6);
    EXPECT_EQ(facesWhere(solid, [](const double*) { return true; }).size(), 3u);
  }
}

TEST(BRepPatchExt, SheetHolesCapBothFreeEndsOfRoundAndRectangularShells)
{
  for (const bool round : {false, true})
  {
    const auto source =
      round ? BRepPrimAPI_MakeCylinder(3., 7.).Shape() : BRepPrimAPI_MakeBox(8., 5., 7.).Shape();
    std::vector<uint32_t> sides;
    for (TopExp_Explorer f(source, TopAbs_FACE); f.More(); f.Next())
    {
      const BRepAdaptor_Surface surface(TopoDS::Face(f.Current()));
      if (surface.GetType() != GeomAbs_Plane
          || !surface.Plane().Axis().Direction().IsParallel(gp::DZ(), 1.e-8))
        sides.push_back(store(session(), f.Current()));
    }
    const auto  result = patchSheetHoles(session(), sides, 1.e-5);
    const auto& solid  = get(session(), result.resultId);
    EXPECT_EQ(solid.ShapeType(), TopAbs_SOLID);
    EXPECT_TRUE(BRepCheck_Analyzer(solid).IsValid());
    EXPECT_NEAR(volume(solid), round ? M_PI * 9. * 7. : 280., 1.e-5);
    EXPECT_NEAR(area(solid), round ? 2. * M_PI * 3. * (3. + 7.) : 262., 1.e-5);
  }
}

TEST(BRepPatchExt, SheetHolesFailAsAWholeAndReportWhy)
{
  const auto reason = [](const std::vector<uint32_t>& sheets, double tolerance) -> std::string {
    try
    {
      patchSheetHoles(session(), sheets, tolerance);
    }
    catch (const Failure& failure)
    {
      EXPECT_EQ(failure.operation, "patchSheetHoles");
      return failure.reason;
    }
    return "success";
  };
  // A flat sheet with a window bounds no volume, whatever is filled.
  const auto flat =
    perforate(BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), -4., 4., -5., 5.).Face(), 2.);
  const auto id     = store(session(), flat);
  const auto closed = store(session(),
                            TopExp_Explorer(BRepPrimAPI_MakeBox(2., 3., 4.).Shape(), TopAbs_SHELL)
                              .Current());
  const auto edge   = store(session(), TopExp_Explorer(flat, TopAbs_EDGE).Current());
  const auto count  = storedShapeCount();
  EXPECT_NE(reason({id}, .001), "success");
  EXPECT_NE(reason({id}, .001), invalid_input);
  EXPECT_EQ(reason({id, id}, .001), invalid_input);
  EXPECT_EQ(reason({}, .001), invalid_input);
  EXPECT_EQ(reason({id}, 0.), invalid_input);
  EXPECT_EQ(reason({edge}, .001), invalid_input);
  EXPECT_EQ(reason({closed}, .001), invalid_input);
  EXPECT_EQ(storedShapeCount(), count);
  EXPECT_NEAR(area(get(session(), id)), 80. - 4. * M_PI, 1.e-8);
}
} // namespace
