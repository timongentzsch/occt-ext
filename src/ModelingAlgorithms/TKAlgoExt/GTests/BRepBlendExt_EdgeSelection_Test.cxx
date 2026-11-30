// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"

#include <BOPAlgo_Builder.hxx>
#include <BRepAlgoExt_Geometry.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <gp_Sphere.hxx>

#include <gtest/gtest.h>

using namespace BRepExtTest;
using BRepExt::blending::EdgePropagation;
using BRepExt::blending::Law;

TEST(BRepBlendExt, TangentPropagationStopsOnTheSelectedRimOrContinuesAroundTheCorner)
{
  for (bool twoCorners : {false, true})
  {
    const double width = twoCorners ? 11. : 17., depth = twoCorners ? 19. : 10., height = 6.;
    const double corner = twoCorners ? 1.6 : 2.7, radius = twoCorners ? .35 : .8;
    const auto   box      = BRepPrimAPI_MakeBox(width, depth, height).Shape();
    const auto   uprights = edgesWhere(box, [&](const double* b) {
      return near(b[0], 0.) && near(b[3], 0.) && near(b[5] - b[2], height)
             && (near(b[1], 0.) || twoCorners);
    });
    ASSERT_EQ(uprights.size(), twoCorners ? 2u : 1u);
    BRepFilletAPI_MakeFillet round(box);
    for (const auto& upright : uprights)
      round.Add(corner, upright);
    round.Build();
    ASSERT_TRUE(round.IsDone());
    const auto& body  = round.Shape();
    const auto  front = edgesWhere(body, [&](const double* b) {
      return near(b[1], 0.) && near(b[4], 0.) && near(b[2], height) && near(b[5], height);
    });
    ASSERT_EQ(front.size(), 1u);
    const auto id     = BRepExt::store(session(), body),
               picked = BRepExt::store(session(), front.front());
    for (auto mode : {EdgePropagation::SelectedOnly, EdgePropagation::Tangent})
    {
      const auto made = BRepExt::blending::blendSelected(session(),
                                                         "fillet",
                                                         id,
                                                         {picked},
                                                         mode,
                                                         radius,
                                                         0.,
                                                         Law::Conic,
                                                         .5,
                                                         0);
      // At the middle of a rounded square ridge the nearest point is on its quarter circle.
      const double        retreat = radius * (std::sqrt(2.) - 1.);
      BRepExt::DistanceTo distance(made.shape);
      const auto          selected = distance.from(gp_Pnt(width * .6, 0., height));
      const auto          beyond   = distance.from(gp_Pnt(0., depth * .7, height));
      const auto          sharp    = distance.from(gp_Pnt(width, depth * .6, height));
      const auto          back     = distance.from(gp_Pnt(width * .6, depth, height));
      ASSERT_TRUE(selected && beyond && sharp && back);
      EXPECT_NEAR(*back, twoCorners && mode == EdgePropagation::Tangent ? retreat : 0., 1e-6);
      EXPECT_NEAR(*selected, retreat, 1e-6);
      EXPECT_NEAR(*beyond, mode == EdgePropagation::Tangent ? retreat : 0., 1e-6);
      EXPECT_NEAR(*sharp, 0., 1e-7);
      EXPECT_TRUE(BRepExt::invalidity(made.shape).empty());
    }
  }
}

TEST(BRepBlendExt, ThreeSelectedOrthogonalRoundsMeetOnTheirCommonSphere)
{
  const auto box      = BRepPrimAPI_MakeBox(13., 10., 7.).Shape();
  const auto id       = BRepExt::store(session(), box);
  const auto incident = edgesWhere(box, [](const double* b) {
    return near(b[0], 0.) && near(b[1], 0.) && near(b[2], 0.);
  });
  ASSERT_EQ(incident.size(), 3u);
  std::vector<uint32_t> ids;
  for (const auto& edge : incident)
    ids.push_back(BRepExt::store(session(), edge));
  for (double radius : {.65, 1.45})
  {
    const auto made = BRepExt::blending::blendSelected(session(),
                                                       "fillet",
                                                       id,
                                                       ids,
                                                       EdgePropagation::SelectedOnly,
                                                       radius,
                                                       0.,
                                                       Law::Conic,
                                                       .5,
                                                       0);
    int        caps = 0;
    for (TopExp_Explorer f(made.shape, TopAbs_FACE); f.More(); f.Next())
    {
      const auto                face = TopoDS::Face(f.Current());
      const BRepAdaptor_Surface surface(face);
      if (surface.GetType() != GeomAbs_Sphere)
        continue;
      ++caps;
      EXPECT_NEAR(surface.Sphere().Radius(), radius, 1e-8);
      EXPECT_NEAR(surface.Sphere().Location().Distance(gp_Pnt(radius, radius, radius)), 0., 1e-8);
      EXPECT_NEAR(area(face), M_PI * radius * radius / 2., 1e-7);
    }
    EXPECT_EQ(caps, 1);
  }
}

TEST(BRepBlendExt, SelectedOnlyRefusesToEndARoundWithinASmoothRidge)
{
  struct Ridge
  {
    double width, depth, height, split, radius;
  };

  for (const Ridge r : {Ridge{10., 8., 6., 4., .7}, Ridge{7., 15., 9., 5.5, 1.3}})
  {
    // A vertex divides one ridge of a box into two edges between the same two faces.
    BOPAlgo_Builder divide;
    divide.AddArgument(BRepPrimAPI_MakeBox(r.width, r.depth, r.height).Shape());
    divide.AddArgument(BRepBuilderAPI_MakeVertex(gp_Pnt(r.split, 0., r.height)).Vertex());
    divide.Perform();
    TopExp_Explorer solid(divide.Shape(), TopAbs_SOLID);
    ASSERT_TRUE(solid.More());
    const auto body   = solid.Current();
    const auto halves = edgesWhere(body, [&](const double* b) {
      return near(b[1], 0.) && near(b[4], 0.) && near(b[2], r.height) && near(b[5], r.height);
    });
    ASSERT_EQ(halves.size(), 2u);
    const auto id = BRepExt::store(session(), body);
    for (const auto& half : halves)
    {
      const auto picked = BRepExt::store(session(), half);
      const auto round  = [&](EdgePropagation mode) {
        return BRepExt::blending::blendSelected(session(),
                                                "fillet",
                                                id,
                                                 {picked},
                                                mode,
                                                r.radius,
                                                0.,
                                                Law::Conic,
                                                .5,
                                                0);
      };
      try
      {
        round(EdgePropagation::SelectedOnly);
        ADD_FAILURE() << "a round ended where no face stops it";
      }
      catch (const BRepExt::Failure& failure)
      {
        EXPECT_EQ(failure.reason, BRepExt::unsupported_geometry);
      }
      // With propagation either half rounds the whole ridge: a square less a quarter disk.
      EXPECT_NEAR(volume(body) - volume(round(EdgePropagation::Tangent).shape),
                  (1 - M_PI / 4) * r.radius * r.radius * r.width,
                  1e-7);
    }
  }
}
