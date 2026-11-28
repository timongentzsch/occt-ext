// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"

#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Pln.hxx>
#include <gtest/gtest.h>

#include <limits>

using namespace BRepExtTest;

TEST(BRepBooleanExt, SheetMaterialSectionsAndComplementaryVolumes)
{
  using BRepExt::SheetMaterial;
  // A translated cylinder along +X and the archived axis-aligned box.
  for (bool cylinder : {true, false})
  {
    const double section = cylinder ? 9 * M_PI : 600.;
    const double depth = cylinder ? 11. : 10., cut = cylinder ? 7. : 3.;
    const gp_Pnt base   = cylinder ? gp_Pnt(-9, 3, 4) : gp::Origin();
    const gp_Dir normal = cylinder ? gp::DX() : gp::DZ();
    const auto   body  = cylinder ? BRepPrimAPI_MakeCylinder(gp_Ax2(base, normal), 3, depth).Shape()
                                  : BRepPrimAPI_MakeBox(20, 30, depth).Shape();
    const auto   solid = BRepExt::store(session(), body);
    const auto face = BRepBuilderAPI_MakeFace(gp_Pln(base.Translated(gp_Vec(normal) * cut), normal),
                                              -40,
                                              40,
                                              -40,
                                              40)
                        .Face();
    for (bool reversed : {false, true})
    {
      const auto sheet = BRepExt::store(session(), reversed ? face.Reversed() : TopoDS_Shape(face));
      for (auto material : {SheetMaterial::Default,
                            SheetMaterial::Empty,
                            SheetMaterial::Inside,
                            SheetMaterial::Outside})
      {
        SCOPED_TRACE(::testing::Message()
                     << cylinder << " reversed " << reversed << " material " << int(material));
        const auto  out = BRepExt::intersectSheet(session(), solid, sheet, material, 0., {}, 10000);
        const auto& result = BRepExt::get(session(), out.resultId);
        if (material == SheetMaterial::Default || material == SheetMaterial::Empty)
        {
          EXPECT_FALSE(TopExp_Explorer(result, TopAbs_SOLID).More());
          EXPECT_NEAR(area(result), section, 1e-7);
        }
        else
        {
          ASSERT_TRUE(TopExp_Explorer(result, TopAbs_SOLID).More());
          const bool lower = (material == SheetMaterial::Inside) != reversed;
          EXPECT_NEAR(volume(result), section * (lower ? cut : depth - cut), 1e-6);
          GProp_GProps props;
          BRepGProp::VolumeProperties(result, props);
          EXPECT_NEAR(gp_Vec(base, props.CentreOfMass()).Dot(gp_Vec(normal)),
                      lower ? cut / 2 : (cut + depth) / 2,
                      1e-7);
        }
      }
    }
  }
}

TEST(BRepBooleanExt, SheetMaterialFollowsTheNormalOfACurvedSheet)
{
  using BRepExt::SheetMaterial;
  // A tube of radius 3 through the box; its own normal points away from its axis.
  const auto solid = BRepExt::store(session(), BRepPrimAPI_MakeBox(20, 30, 10).Shape());
  const auto tube =
    BRepBuilderAPI_MakeFace(gp_Cylinder(gp_Ax3({8, 13, -2}, gp::DZ()), 3), 0, 2 * M_PI, 0, 14)
      .Face();
  for (bool reversed : {false, true})
  {
    const auto sheet = BRepExt::store(session(), reversed ? tube.Reversed() : TopoDS_Shape(tube));
    const auto made  = [&](SheetMaterial material) {
      return BRepExt::get(
        session(),
        BRepExt::intersectSheet(session(), solid, sheet, material, 0., {}, 10000).resultId);
    };
    SCOPED_TRACE(reversed);
    EXPECT_NEAR(area(made(SheetMaterial::Default)), 60 * M_PI, 1e-6);
    EXPECT_NEAR(volume(made(reversed ? SheetMaterial::Outside : SheetMaterial::Inside)),
                90 * M_PI,
                1e-5);
    EXPECT_NEAR(volume(made(reversed ? SheetMaterial::Inside : SheetMaterial::Outside)),
                6000 - 90 * M_PI,
                1e-5);
  }
}

TEST(BRepBooleanExt, SheetMaterialRejectsInvalidRequests)
{
  using BRepExt::SheetMaterial;
  const auto body = BRepExt::store(session(), BRepPrimAPI_MakeBox(2, 3, 4).Shape());
  const auto sheet =
    BRepExt::store(session(), BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), -5, 5, -5, 5).Face());
  EXPECT_THROW(BRepExt::intersectSheet(session(), sheet, body, SheetMaterial::Empty, 0, {}, 10000),
               BRepExt::Failure);
  EXPECT_THROW(
    BRepExt::intersectSheet(session(), body, sheet, static_cast<SheetMaterial>(4), 0, {}, 10000),
    BRepExt::Failure);
  for (double tolerance : {-1., std::numeric_limits<double>::quiet_NaN()})
    EXPECT_THROW(
      BRepExt::intersectSheet(session(), body, sheet, SheetMaterial::Default, tolerance, {}, 10000),
      BRepExt::Failure);
}
