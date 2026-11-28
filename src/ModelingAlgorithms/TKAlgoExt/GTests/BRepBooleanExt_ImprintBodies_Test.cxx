// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"

#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_History.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <TopExp.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Pln.hxx>
#include <gtest/gtest.h>

#include <algorithm>

using namespace BRepExtTest;
using BRepExt::ImprintCompletion;

namespace
{
const double kTolerance = 1e-6;

//! The areas of the faces of an imprinted body, ascending.
std::vector<double> faceAreas(const BRepExt::EvolutionData& body)
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> faces;
  TopExp::MapShapes(BRepExt::get(session(), body.resultId), TopAbs_FACE, faces);
  std::vector<double> areas;
  for (const auto& face : faces)
    areas.push_back(area(face));
  std::sort(areas.begin(), areas.end());
  return areas;
}

void expectAreas(const BRepExt::EvolutionData& body, const std::vector<double>& expected)
{
  const auto areas = faceAreas(body);
  ASSERT_EQ(areas.size(), expected.size());
  for (size_t i = 0; i < areas.size(); ++i)
    EXPECT_NEAR(areas[i], expected[i], 1e-6);
}

BRepExt::BodyImprintResult imprint(const TopoDS_Shape& target,
                                   const TopoDS_Shape& tool,
                                   ImprintCompletion   onTarget,
                                   ImprintCompletion   onTool)
{
  return BRepExt::imprintBodies(session(),
                                BRepExt::store(session(), target),
                                BRepExt::store(session(), tool),
                                onTarget,
                                true,
                                onTool,
                                kTolerance,
                                {},
                                10000);
}
} // namespace

// Two flat sheets square to each other cross along y = z = 0 from x = 2 to x = 8. The target
// ends at x = 8 and goes on to x = 0; the tool begins at x = 2 and goes on to x = 10.
TEST(BRepBooleanExt, ImprintBodiesCompleteEachPartialSectionIndependently)
{
  const auto target = BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), 0, 8, -2, 4).Face();
  const auto tool =
    BRepBuilderAPI_MakeFace(gp_Pln(gp_Ax3(gp::Origin(), -gp::DY(), gp::DX())), 2, 10, -3, 1).Face();
  const auto           a = BRepExt::store(session(), target), b = BRepExt::store(session(), tool);
  BRepExt::FaceHistory hashes("test", {}, BRepExt::failureHashBound);
  for (bool onTarget : {false, true})
    for (bool onTool : {false, true})
      for (bool both : {false, true})
      {
        SCOPED_TRACE(::testing::Message() << "complete target " << onTarget << " tool " << onTool
                                          << " imprint tool " << both);
        const auto result =
          BRepExt::imprintBodies(session(),
                                 a,
                                 b,
                                 onTarget ? ImprintCompletion::Extend : ImprintCompletion::None,
                                 both,
                                 onTool ? ImprintCompletion::Extend : ImprintCompletion::None,
                                 kTolerance,
                                 {hashes.hash(target), hashes.hash(tool)},
                                 BRepExt::failureHashBound);
        expectAreas(result.target,
                    onTarget ? std::vector<double>{16, 32} : std::vector<double>{48});
        // Both stages of a completed imprint are one history: the face became its two halves.
        const std::vector<int>& modified = result.target.modified;
        ASSERT_EQ(modified.size(), onTarget ? 4u : 3u);
        EXPECT_EQ(modified[0], hashes.hash(target));
        EXPECT_EQ(modified[1], onTarget ? 2 : 1);
        EXPECT_EQ(result.tool.resultId != 0, both);
        if (both)
          expectAreas(result.tool, onTool ? std::vector<double>{8, 24} : std::vector<double>{32});
      }
}

TEST(BRepBooleanExt, ImprintBodiesClosedSectionKeepsTheCylinderWhole)
{
  const auto  cylinder = BRepPrimAPI_MakeCylinder(gp_Ax2({4, -3, 2}, gp::DZ()), 3, 7).Shape();
  const auto  sheet    = BRepBuilderAPI_MakeFace(gp_Pln({4, -3, 6}, gp::DZ()), -8, 8, -6, 6).Face();
  const auto  out  = imprint(cylinder, sheet, ImprintCompletion::Extend, ImprintCompletion::Extend);
  const auto& body = BRepExt::get(session(), out.target.resultId);
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> solids;
  TopExp::MapShapes(body, TopAbs_SOLID, solids);
  EXPECT_EQ(solids.Extent(), 1);
  EXPECT_NEAR(volume(body), 63 * M_PI, 1e-7);
  // The side of the cylinder is divided 4 to 3 at the sheet; no cap is added inside.
  expectAreas(out.target, {9 * M_PI, 9 * M_PI, 18 * M_PI, 24 * M_PI});
  expectAreas(out.tool, {9 * M_PI, 192 - 9 * M_PI});
}

// A half cylinder of radius 2 stands on y >= 0 through a flat sheet: the half circle it marks
// on the sheet ends at (2, 0) and (-2, 0) heading along -y, and is carried on to y = -6.
TEST(BRepBooleanExt, ImprintBodiesCarryACurvedSectionOnAlongItsTangents)
{
  const auto plane = BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), -8, 8, -6, 6).Face();
  const auto half  = BRepBuilderAPI_MakeFace(gp_Cylinder(gp::XOY(), 2.), 0., M_PI, -2., 3.).Face();
  const auto open  = imprint(plane, half, ImprintCompletion::None, ImprintCompletion::None);
  expectAreas(open.target, {192});
  expectAreas(open.tool, {4 * M_PI, 6 * M_PI});
  const auto   closed = imprint(plane, half, ImprintCompletion::Extend, ImprintCompletion::Extend);
  const double within = 24 + 2 * M_PI;
  expectAreas(closed.target, {within, 192 - within});
  expectAreas(closed.tool, {4 * M_PI, 6 * M_PI});
  // The same as completing the loose half circle of the plain imprint afterwards.
  std::vector<uint32_t> loose;
  for (const auto& edge : edgesWhere(BRepExt::get(session(), open.target.resultId),
                                     [](const double* b) { return b[0] > -3 && b[3] < 3; }))
    loose.push_back(BRepExt::store(session(), edge));
  expectAreas(BRepExt::completeEdges(session(), open.target.resultId, loose, kTolerance, {}, 10000),
              {within, 192 - within});
}

// A flat sheet at z = 0.5 over -1 <= x <= 1 marks an arc of 60 degrees on the half cylinder,
// which is carried on round the cylinder to its straight edges.
TEST(BRepBooleanExt, ImprintBodiesCarryASectionOnRoundACurvedFace)
{
  const auto half = BRepBuilderAPI_MakeFace(gp_Cylinder(gp::XOY(), 2.), 0., M_PI, -2., 4.).Face();
  const auto plane =
    BRepBuilderAPI_MakeFace(gp_Pln(gp_Ax3({0, 0, 0.5}, gp::DZ(), gp::DX())), -1, 1, 0, 5).Face();
  expectAreas(imprint(half, plane, ImprintCompletion::None, ImprintCompletion::None).target,
              {12 * M_PI});
  const auto out = imprint(half, plane, ImprintCompletion::Extend, ImprintCompletion::Extend);
  expectAreas(out.target, {5 * M_PI, 7 * M_PI});
  // The arc already ends on the edges of the flat sheet: under it lies sqrt(3) + 2 pi / 3.
  const double under = std::sqrt(3.) + 2 * M_PI / 3;
  expectAreas(out.tool, {under, 10 - under});
}

TEST(BRepBooleanExt, ImprintBodiesRefusesDisjointBodiesAndInvalidRequests)
{
  const auto a =
    BRepExt::store(session(), BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), 0, 4, 0, 3).Face());
  const auto b =
    BRepExt::store(session(),
                   BRepBuilderAPI_MakeFace(gp_Pln({0, 0, 7}, gp::DZ()), 0, 4, 0, 3).Face());
  const auto reason = [&](uint32_t tool, ImprintCompletion mode, double tolerance) -> std::string {
    try
    {
      BRepExt::imprintBodies(session(),
                             a,
                             tool,
                             mode,
                             true,
                             ImprintCompletion::None,
                             tolerance,
                             {},
                             10000);
    }
    catch (const BRepExt::Failure& e)
    {
      return e.reason;
    }
    return "none";
  };
  EXPECT_EQ(reason(b, ImprintCompletion::None, kTolerance), BRepExt::no_solution);
  EXPECT_EQ(reason(b, ImprintCompletion::Boundary, kTolerance), BRepExt::invalid_input);
  EXPECT_EQ(reason(b, ImprintCompletion::None, 0), BRepExt::invalid_input);
  EXPECT_EQ(reason(a, ImprintCompletion::None, kTolerance), BRepExt::invalid_input);
}
