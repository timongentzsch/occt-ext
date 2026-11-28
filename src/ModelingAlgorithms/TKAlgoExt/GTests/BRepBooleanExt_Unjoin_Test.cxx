// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"

#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_History.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <TopExp.hxx>
#include <TopoDS_Iterator.hxx>
#include <gtest/gtest.h>

#include <algorithm>

using namespace BRepExtTest;

namespace
{
int distinct(const TopoDS_Shape& shape, TopAbs_ShapeEnum kind)
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> found;
  TopExp::MapShapes(shape, kind, found);
  return found.Extent();
}
} // namespace

TEST(BRepBooleanExt, UnjoinWholeBodyPreservesAreaAndSeparatesTopology)
{
  const auto box      = BRepPrimAPI_MakeBox(20, 30, 10).Shape();
  const auto cylinder = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(4, -7, 11), gp::DX()), 2, 7).Shape();
  for (const auto& body : {box, cylinder})
  {
    const auto  result = BRepExt::unjoinFaces(session(),
                                              BRepExt::store(session(), body),
                                              {},
                                              false,
                                              {},
                                              BRepExt::failureHashBound);
    const auto& sheets = BRepExt::get(session(), result.resultId);
    const bool  isBox  = body.IsSame(box);
    ASSERT_EQ(sheets.ShapeType(), TopAbs_COMPOUND);
    EXPECT_EQ(sheets.NbChildren(), isBox ? 6 : 3);
    EXPECT_EQ(distinct(sheets, TopAbs_VERTEX), isBox ? 24 : 4);
    EXPECT_EQ(distinct(sheets, TopAbs_EDGE), isBox ? 24 : 5);
    EXPECT_NEAR(area(sheets), isBox ? 2200. : 36. * M_PI, 1e-8);
    for (TopoDS_Iterator it(sheets); it.More(); it.Next())
      EXPECT_EQ(it.Value().ShapeType(), TopAbs_FACE);
  }
}

TEST(BRepBooleanExt, UnjoinSelectedFacesSeparatesConnectedRemainderAndTracksCopies)
{
  const auto box  = BRepPrimAPI_MakeBox(20, 30, 10).Shape();
  const auto body = BRepExt::store(session(), box);
  const auto selected =
    facesWhere(box, [](const double* b) { return near(b[2], 10) || near(b[0], 20); });
  ASSERT_EQ(selected.size(), 2u);
  std::vector<uint32_t> ids;
  std::vector<int>      hashes;
  BRepExt::FaceHistory  hash("test", {}, BRepExt::failureHashBound);
  for (const auto& face : selected)
  {
    ids.push_back(BRepExt::store(session(), face.Reversed()));
    hashes.push_back(hash.hash(face));
  }
  for (bool grouped : {false, true})
  {
    const auto out =
      BRepExt::unjoinFaces(session(), body, ids, grouped, hashes, BRepExt::failureHashBound);
    ASSERT_EQ(out.modified.size(), 6u);
    for (size_t i = 0; i < out.modified.size(); i += 3)
    {
      EXPECT_NE(std::find(hashes.begin(), hashes.end(), out.modified[i]), hashes.end());
      EXPECT_EQ(out.modified[i + 1], 1);
    }
    const auto& sheets = BRepExt::get(session(), out.resultId);
    ASSERT_EQ(sheets.NbChildren(), grouped ? 2 : 3);
    std::vector<double> areas;
    for (TopoDS_Iterator it(sheets); it.More(); it.Next())
      areas.push_back(area(it.Value()));
    EXPECT_NEAR(areas.back(), 1300., 1e-8);
    if (grouped)
      EXPECT_NEAR(areas.front(), 900., 1e-8);
    else
    {
      std::sort(areas.begin(), areas.end());
      EXPECT_NEAR(areas[0], 300., 1e-8);
      EXPECT_NEAR(areas[1], 600., 1e-8);
    }
    EXPECT_EQ(distinct(sheets, TopAbs_EDGE), grouped ? 18 : 19);
    EXPECT_EQ(distinct(box, TopAbs_EDGE), 12);
  }
}

TEST(BRepBooleanExt, UnjoinMiddleSheetFaceLeavesTwoDisconnectedSheets)
{
  // Removing the barrel leaves the two cap disks disconnected.
  BRepPrimAPI_MakeCylinder cylinder(3, 5);
  const auto&              body = cylinder.Shape();
  const auto   barrel = facesWhere(body, [](const double* b) { return b[5] - b[2] > 1; }).at(0);
  TopoDS_Shape shell  = TopExp_Explorer(body, TopAbs_SHELL).Current();
  const auto   out    = BRepExt::unjoinFaces(session(),
                                             BRepExt::store(session(), shell),
                                             {BRepExt::store(session(), barrel)},
                                             false,
                                             {},
                                             100000);
  const auto&  sheets = BRepExt::get(session(), out.resultId);
  ASSERT_EQ(sheets.NbChildren(), 3);
  TopoDS_Iterator it(sheets);
  EXPECT_NEAR(area(it.Value()), 30 * M_PI, 1e-8);
  for (it.Next(); it.More(); it.Next())
    EXPECT_NEAR(area(it.Value()), 9 * M_PI, 1e-8);
}

TEST(BRepBooleanExt, UnjoinRejectsForeignRepeatedAndNonFaceSelections)
{
  const auto box   = BRepPrimAPI_MakeBox(2, 3, 4).Shape();
  const auto body  = BRepExt::store(session(), box);
  const auto first = BRepExt::store(session(), TopExp_Explorer(box, TopAbs_FACE).Current());
  const auto other = BRepExt::store(session(), BRepPrimAPI_MakeCylinder(3, 5).Face());
  const auto edge  = BRepExt::store(session(), TopExp_Explorer(box, TopAbs_EDGE).Current());
  for (const std::vector<uint32_t>& ids :
       std::vector<std::vector<uint32_t>>{{other}, {first, first}, {edge}})
    EXPECT_THROW(BRepExt::unjoinFaces(session(), body, ids, false, {}, 100000), BRepExt::Failure);
  EXPECT_THROW(BRepExt::unjoinFaces(session(), edge, {}, false, {}, 100000), BRepExt::Failure);
}
