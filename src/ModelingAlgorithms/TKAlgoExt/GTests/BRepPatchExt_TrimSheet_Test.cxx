// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <gtest/gtest.h>

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <TopoDS_Shell.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>

namespace
{
using namespace BRepExt;
using namespace BRepExtTest;

//! A solid's faces without its one planar face at height `top`, as a shell, and the handles of
//! the rim that face leaves.
struct Opened
{
  uint32_t              sheet;
  std::vector<uint32_t> rim;
};

Opened withoutTop(const TopoDS_Shape& solid, double top)
{
  TopoDS_Shell shell;
  BRep_Builder().MakeShell(shell);
  Opened opened;
  for (TopExp_Explorer f(solid, TopAbs_FACE); f.More(); f.Next())
  {
    const BRepAdaptor_Surface surface(TopoDS::Face(f.Current()));
    if (surface.GetType() != GeomAbs_Plane || std::abs(surface.Plane().Location().Z() - top) > 1.e-9
        || !surface.Plane().Axis().Direction().IsParallel(gp::DZ(), 1.e-9))
      BRep_Builder().Add(shell, f.Current());
    else
      for (TopExp_Explorer e(f.Current(), TopAbs_EDGE); e.More(); e.Next())
        opened.rim.push_back(store(session(), e.Current()));
  }
  opened.sheet = store(session(), shell);
  return opened;
}

TopoDS_Face flat(double height, double x0, double x1, double y0, double y1)
{
  return BRepBuilderAPI_MakeFace(gp_Pln(gp_Ax3(gp_Pnt(0., 0., height), gp::DZ(), gp::DX())),
                                 x0,
                                 x1,
                                 y0,
                                 y1)
    .Face();
}

TopoDS_Face dome(const gp_Pnt& centre, double radius)
{
  const auto half = BRepPrimAPI_MakeSphere(gp_Ax2(centre, gp::DZ()), radius, 0., M_PI / 2.).Shape();
  for (TopExp_Explorer f(half, TopAbs_FACE); f.More(); f.Next())
    if (BRepAdaptor_Surface(TopoDS::Face(f.Current())).GetType() == GeomAbs_Sphere)
      return TopoDS::Face(f.Current());
  return {};
}

std::string reason(uint32_t                     base,
                   const std::vector<uint32_t>& rim,
                   uint32_t                     target,
                   double                       tolerance)
{
  try
  {
    patchTrimToHole(session(), base, rim, target, tolerance);
  }
  catch (const Failure& failure)
  {
    EXPECT_EQ(failure.operation, "patchTrimToHole");
    return failure.reason;
  }
  return "success";
}

TEST(BRepPatchExt, TrimToHoleClosesAnOpenBoxWithAnOversizedPlane)
{
  // The plane passes the rim on every side, or shares its two long edges with the rim.
  for (const double beyond : {3., 0.})
  {
    const auto  base   = withoutTop(BRepPrimAPI_MakeBox(10., 6., 4.).Shape(), 4.);
    const auto  target = store(session(), flat(4., -5., 15., -beyond, 6. + beyond));
    const auto  out    = patchTrimToHole(session(), base.sheet, base.rim, target, 1.e-6);
    const auto& solid  = get(session(), out.resultId);
    EXPECT_EQ(solid.ShapeType(), TopAbs_SOLID);
    EXPECT_TRUE(BRepCheck_Analyzer(solid).IsValid());
    EXPECT_NEAR(volume(solid), 240., 1.e-6);
    EXPECT_NEAR(area(solid), 248., 1.e-6);
    EXPECT_EQ(facesWhere(solid, [](const double*) { return true; }).size(), 6u);
    ASSERT_FALSE(out.history.IsNull());
    EXPECT_FALSE(out.history->Modified(get(session(), target)).IsEmpty());
  }
}

TEST(BRepPatchExt, TrimToHoleClosesAnOpenCylinderWithTheCapOfADome)
{
  // A sphere of radius R about the axis, `drop` below the rim circle of radius 3, holds that
  // circle; the cap above it has height R - drop.
  for (const double radius : {5., 3.25})
  {
    const double drop   = std::sqrt(radius * radius - 9.);
    const double cap    = radius - drop;
    const auto   base   = withoutTop(BRepPrimAPI_MakeCylinder(3., 7.).Shape(), 7.);
    const auto   target = store(session(), dome(gp_Pnt(0., 0., 7. - drop), radius));
    const auto&  solid =
      get(session(), patchTrimToHole(session(), base.sheet, base.rim, target, 1.e-6).resultId);
    EXPECT_EQ(solid.ShapeType(), TopAbs_SOLID);
    EXPECT_TRUE(BRepCheck_Analyzer(solid).IsValid());
    EXPECT_NEAR(volume(solid), M_PI * (63. + cap * cap * (3. * radius - cap) / 3.), 1.e-5);
    EXPECT_NEAR(area(solid), M_PI * (9. + 42. + 2. * radius * cap), 1.e-5);
  }
}

TEST(BRepPatchExt, TrimToHoleFillsAWindowAndLeavesTheSheetOpen)
{
  const gp_Ax2 centre(gp_Pnt(1., 2., 0.), gp::DZ());
  for (const bool whole : {false, true})
  {
    BRepBuilderAPI_MakeFace sheet(flat(0., -7., 9., -5., 9.));
    const auto              circle = BRepBuilderAPI_MakeEdge(gp_Circ(centre, 3.)).Edge();
    sheet.Add(TopoDS::Wire(BRepBuilderAPI_MakeWire(circle).Wire().Reversed()));
    // An overlapping coplanar sheet is cut to the window; a dome standing on the rim goes in whole.
    const auto target =
      store(session(), whole ? dome(centre.Location(), 3.) : flat(0., -4., 6., -3., 7.));
    const auto  out    = patchTrimToHole(session(),
                                     store(session(), sheet.Face()),
                                         {store(session(), circle)},
                                     target,
                                     1.e-6);
    const auto& result = get(session(), out.resultId);
    EXPECT_EQ(result.ShapeType(), TopAbs_SHELL);
    EXPECT_TRUE(BRepCheck_Analyzer(result).IsValid());
    EXPECT_NEAR(area(result), 224. + (whole ? 9. * M_PI : 0.), 1.e-6);
    EXPECT_EQ(facesWhere(result, [](const double*) { return true; }).size(), 2u);
  }
}

TEST(BRepPatchExt, TrimToHoleReportsWhyNothingIsInserted)
{
  const auto  base  = withoutTop(BRepPrimAPI_MakeBox(10., 6., 4.).Shape(), 4.);
  const auto  cover = store(session(), flat(4., -5., 15., -3., 9.));
  const auto  above = store(session(), flat(5., -5., 15., -3., 9.));
  const auto  part  = store(session(), flat(4., 2., 15., -3., 9.));
  const auto  round = withoutTop(BRepPrimAPI_MakeCylinder(3., 7.).Shape(), 7.);
  TopoDS_Face sphere;
  for (TopExp_Explorer f(BRepPrimAPI_MakeSphere(gp_Pnt(0., 0., 3.), 5.).Shape(), TopAbs_FACE);
       f.More();
       f.Next())
    sphere = TopoDS::Face(f.Current());
  const auto ball  = store(session(), sphere);
  const auto count = storedShapeCount();

  EXPECT_EQ(reason(base.sheet, base.rim, base.sheet, .001), invalid_input);
  EXPECT_EQ(reason(base.sheet, base.rim, cover, 0.), invalid_input);
  EXPECT_EQ(reason(base.sheet, base.rim, base.rim.front(), .001), invalid_input);
  EXPECT_EQ(reason(base.sheet, {base.rim.begin(), base.rim.end() - 1}, cover, .001), invalid_input);
  EXPECT_EQ(reason(base.sheet, round.rim, cover, .001), invalid_input);
  // The rim is off the target, or only partly on it.
  EXPECT_EQ(reason(base.sheet, base.rim, above, .001), no_solution);
  EXPECT_EQ(reason(base.sheet, base.rim, part, .001), no_solution);
  // A whole sphere has a cap on either side of the rim circle.
  EXPECT_EQ(reason(round.sheet, round.rim, ball, .001), no_solution);
  EXPECT_EQ(storedShapeCount(), count);
}
} // namespace
