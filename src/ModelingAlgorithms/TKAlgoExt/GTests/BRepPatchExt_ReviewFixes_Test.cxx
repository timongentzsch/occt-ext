// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <gtest/gtest.h>

#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>

#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <TopExp.hxx>
#include <gp_Circ.hxx>

namespace
{
using namespace BRepExt;
using namespace BRepExtTest;

TEST(BRepPatchExt, PlanarPatchUsesRequestedSupportAngle)
{
  const gp_Pnt          corners[] = {{0, 0, 0}, {5, 0, 0}, {5, 3, 0}, {0, 3, 0}};
  std::vector<uint32_t> rim;
  for (int i = 0; i < 4; ++i)
    rim.push_back(
      store(session(), BRepBuilderAPI_MakeEdge(corners[i], corners[(i + 1) % 4]).Edge()));
  const double angle = 0.5 * M_PI / 180.;
  const gp_Pln support(gp::Origin(), gp_Dir(0., -std::sin(angle), std::cos(angle)));
  const auto   face = store(session(), BRepBuilderAPI_MakeFace(support, -8., 8., -8., 8.).Face());
  const auto   fill = [&](double degrees) {
    return patch(session(),
                 rim,
                   {face, 0, 0, 0},
                   {1, 0, 0, 0},
                   {},
                   {},
                 1.e-5,
                 degrees,
                 .1,
                 PatchMethod::Planar);
  };
  EXPECT_THROW(fill(.25), Failure);
  const auto result = TopoDS::Face(get(session(), fill(1.).evolution.resultId));
  ASSERT_EQ(BRepAdaptor_Surface(result).GetType(), GeomAbs_Plane);
  EXPECT_NEAR(area(result), 15., 1.e-8);
}

TEST(BRepPatchExt, SheetHoleHistoryEndsAtTheSolid)
{
  const auto box  = BRepPrimAPI_MakeBox(10., 8., 6.).Shape();
  const auto hole = BRepBuilderAPI_MakeWire(
                      BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(5., 4., 6.), gp::DZ()), 1.)))
                      .Wire();
  std::vector<uint32_t> sheets;
  for (auto face : facesWhere(box, [](const double*) { return true; }))
  {
    if (near(BRepAdaptor_Surface(face).Plane().Location().Z(), 6.))
    {
      BRepBuilderAPI_MakeFace trim(face);
      trim.Add(TopoDS::Wire(hole.Reversed()));
      face = trim.Face();
    }
    sheets.push_back(store(session(), face));
  }
  ASSERT_TRUE(std::any_of(sheets.begin(), sheets.end(), [&](uint32_t id) {
    return near(area(get(session(), id)), 80. - M_PI);
  }));
  const auto result = patchSheetHoles(session(), sheets, 1.e-6);
  ASSERT_FALSE(result.history.IsNull());
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> delivered, consumed;
  TopExp::MapShapes(get(session(), result.resultId), delivered);
  TopExp::MapShapes(hole, consumed);
  for (const auto id : sheets)
    for (auto type : {TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX})
      for (TopExp_Explorer it(get(session(), id), type); it.More(); it.Next())
      {
        const auto& source  = it.Current();
        const auto& changed = result.history->Modified(source);
        EXPECT_EQ(result.history->IsRemoved(source), consumed.Contains(source));
        if (consumed.Contains(source))
          EXPECT_TRUE(changed.IsEmpty());
        else
          EXPECT_TRUE(delivered.Contains(source) || !changed.IsEmpty());
        for (const auto& successor : changed)
          EXPECT_TRUE(delivered.Contains(successor));
        for (const auto& successor : result.history->Generated(source))
          EXPECT_TRUE(delivered.Contains(successor));
      }
}
} // namespace
