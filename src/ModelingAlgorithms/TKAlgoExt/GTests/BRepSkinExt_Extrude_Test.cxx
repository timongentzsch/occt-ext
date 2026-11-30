// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"

#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <Geom_Ellipse.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <TopoDS_Iterator.hxx>
#include <gtest/gtest.h>
#include <gp_Circ.hxx>
#include <limits>

using namespace BRepExtTest;

namespace
{
void expectCorner(const TopoDS_Shape& shape, const gp_Pnt& expected)
{
  double nearest = RealLast();
  for (TopExp_Explorer it(shape, TopAbs_VERTEX); it.More(); it.Next())
    nearest = std::min(nearest, expected.Distance(BRep_Tool::Pnt(TopoDS::Vertex(it.Current()))));
  EXPECT_LT(nearest, 1.e-7);
}

// An L in the plane z = 1: area 18, perimeter 22, five convex corners and one reflex corner,
// so its boundary moved inwards by d bounds the area 18 - 22 d + 4 d^2.
TopoDS_Face lProfile()
{
  BRepBuilderAPI_MakePolygon outline;
  for (const auto& [x, y] : {std::pair{0., 0.}, {6., 0.}, {6., 2.}, {2., 2.}, {2., 5.}, {0., 5.}})
    outline.Add(gp_Pnt(x, y, 1.));
  outline.Close();
  return BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0., 0., 1.), gp::DZ()), outline.Wire(), true).Face();
}

// Two half circles of radius r joined by lines of length s, about the origin in the plane z = 0:
// its boundary moved inwards by d bounds the area pi (r - d)^2 + 2 (r - d) s.
TopoDS_Face stadiumProfile(double r, double s)
{
  const gp_Pnt a(-s / 2., -r, 0.), b(s / 2., -r, 0.), c(s / 2., r, 0.), d(-s / 2., r, 0.);
  BRepBuilderAPI_MakeWire outline;
  outline.Add(BRepBuilderAPI_MakeEdge(a, b).Edge());
  outline.Add(
    BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(b, gp_Pnt(s / 2. + r, 0., 0.), c).Value()).Edge());
  outline.Add(BRepBuilderAPI_MakeEdge(c, d).Edge());
  outline.Add(
    BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(d, gp_Pnt(-s / 2. - r, 0., 0.), a).Value()).Edge());
  return BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), outline.Wire(), true).Face();
}

template <class Call>
void expectRefused(const char* reason, Call&& call)
{
  try
  {
    call();
    ADD_FAILURE() << "accepted where " << reason << " was expected";
  }
  catch (const BRepExt::Failure& failure)
  {
    EXPECT_EQ(failure.reason, reason) << failure.what();
  }
}
} // namespace

TEST(BRepSkinExt, ExtrudeUsesSignedEndpointStations)
{
  const gp_Pln plane(gp::XOY());
  const auto   face = BRepBuilderAPI_MakeFace(plane, 0., 20., 0., 30.).Face();
  const auto   id   = BRepExt::store(session(), face);
  for (const auto& [first, second] : {std::pair{5., 0.}, {5., 2.}, {2., 5.}, {5., -5.}, {-7., -3.}})
  {
    const auto& solid = BRepExt::get(
      session(),
      BRepExt::extrudeProfiles(session(), {id}, {0., 0., 4.}, first, {second}).resultId);
    ASSERT_EQ(solid.ShapeType(), TopAbs_SOLID);
    const double h = std::abs(first - second);
    EXPECT_NEAR(volume(solid), 600. * h, 1.e-6);
    EXPECT_NEAR(area(solid), 1200. + 100. * h, 1.e-6);
    for (double z : {first, second})
      for (double x : {0., 20.})
        for (double y : {0., 30.})
          expectCorner(solid, gp_Pnt(x, y, z));
  }
}

TEST(BRepSkinExt, ExtrudeObliqueTriangleFollowsTheSuppliedDirection)
{
  const gp_Pnt a(9., 2., -3.), b(12., 2., -3.), c(9., 6., -3.);
  const auto   profile = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakePolygon(a, b, c, true).Wire());
  const auto   id      = BRepExt::store(session(), profile.Face().Reversed());
  const auto&  solid =
    BRepExt::get(session(),
                 BRepExt::extrudeProfiles(session(), {id}, {0., 3., 4.}, -2., {8.}).resultId);
  ASSERT_TRUE(BRepCheck_Analyzer(solid).IsValid());
  EXPECT_NEAR(volume(solid), 6. * 8., 1.e-7);
  for (const auto& p : {a, b, c})
    for (double z : {-2., 8.})
      expectCorner(solid, p.Translated(gp_Vec(0., .6 * z, .8 * z)));
}

TEST(BRepSkinExt, ExtrudeCarriesTheHoleOfAnAnnulus)
{
  const gp_Ax2 axes(gp_Pnt(-8., 1., 4.), gp_Dir(1., 0., 0.));
  const auto   circle = [&](double r) {
    return BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(axes, r)).Edge()).Wire();
  };
  BRepBuilderAPI_MakeFace ring(gp_Pln(axes), circle(5.), true);
  ring.Add(TopoDS::Wire(circle(2.).Reversed()));
  const auto  id = BRepExt::store(session(), ring.Face());
  const auto& solid =
    BRepExt::get(session(),
                 BRepExt::extrudeProfiles(session(), {id}, {1., 0., 0.}, -4., {3.}).resultId);
  EXPECT_NEAR(volume(solid), 7. * M_PI * (25. - 4.), 1.e-6);
  EXPECT_NEAR(area(solid), 2. * M_PI * (25. - 4.) + 7. * 2. * M_PI * (5. + 2.), 1.e-6);
}

TEST(BRepSkinExt, ExtrudeRefusesDegenerateSweepsBeforeStoringAResult)
{
  const auto face  = BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), 0., 3., 0., 7.).Face();
  const auto id    = BRepExt::store(session(), face);
  const auto wrong = BRepExt::store(session(), BRepPrimAPI_MakeBox(1., 2., 3.).Solid());
  const auto curved =
    BRepExt::store(session(), BRepPrimAPI_MakeCylinder(2., 5.).Cylinder().LateralFace());
  // The height exceeds confusion, but adding it at this elevation rounds back to the base.
  const auto high =
    BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, 1.e12), gp::DZ()), 0., 2., 0., 3.).Face();
  ASSERT_TRUE(BRepCheck_Analyzer(high).IsValid());
  const auto highId = BRepExt::store(session(), high);
  const auto before = storedShapeCount();
  const auto nan    = std::numeric_limits<double>::quiet_NaN();
  const auto with =
    [&](std::vector<uint32_t> profiles, BRepExt::Vec3 direction, double a, double b) {
      return [=] { BRepExt::extrudeProfiles(session(), profiles, direction, a, {b}); };
    };
  expectRefused(BRepExt::invalid_input, with({}, {0, 0, 1}, 1., 0.));
  expectRefused(BRepExt::invalid_input, with({id}, {0, 0, 0}, 1., 0.));
  expectRefused(BRepExt::invalid_input, with({id}, {0, 0, 1}, 2., 2.));
  expectRefused(BRepExt::invalid_input, with({id}, {0, 0, 1}, nan, 0.));
  expectRefused(BRepExt::invalid_input, with({id}, {0, 0, 1}, 1., nan));
  expectRefused(BRepExt::unsupported_geometry, with({id}, {1, 0, 0}, 1., 0.));
  expectRefused(BRepExt::unsupported_geometry, with({id, wrong}, {0, 0, 1}, 3., 0.));
  expectRefused(BRepExt::unsupported_geometry, with({curved}, {0, 0, 1}, 3., 0.));
  expectRefused(BRepExt::unsupported_geometry,
                [&] { BRepExt::extrudeAlongNormals(session(), {curved}, 3.); });
  expectRefused(BRepExt::no_solution, with({highId}, {0, 0, 1}, 1.e-5, 0.));
  EXPECT_EQ(storedShapeCount(), before);
}

TEST(BRepSkinExt, ExtrudeDraftHoldsTheOutlineInTheNeutralPlane)
{
  const auto          face = BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), -4., 4., -3., 3.).Face();
  const auto          id   = BRepExt::store(session(), face);
  const BRepExt::Vec3 pivot{24., -17., 1.5};
  for (double angle : {.09, -.12})
    for (const auto& [first, second] : {std::pair{4., -2.}, {-2., 4.}})
    {
      const auto& solid = BRepExt::get(
        session(),
        BRepExt::extrudeProfiles(session(), {id}, {0., 0., 1.}, first, {second, angle}, &pivot)
          .resultId);
      const auto inset       = [&](double z) { return (z - pivot.z) * std::tan(angle); };
      const auto sectionArea = [&](double z) {
        return (8. - 2. * inset(z)) * (6. - 2. * inset(z));
      };
      // The area is quadratic in z, so Simpson's rule gives the exact volume.
      EXPECT_NEAR(volume(solid), sectionArea(-2.) + 4. * sectionArea(1.) + sectionArea(4.), 1.e-5);
      for (double z : {-2., 4.})
        for (double signX : {-1., 1.})
          for (double signY : {-1., 1.})
            expectCorner(solid, gp_Pnt(signX * (4. - inset(z)), signY * (3. - inset(z)), z));
    }
}

TEST(BRepSkinExt, ExtrudeDraftOfReversedDiskHasTheConeFrustumVolume)
{
  const gp_Ax2 axes(gp_Pnt(2., -5., 1.), gp_Dir(1., 0., 0.));
  const auto   circle =
    BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(axes, 4.)).Edge()).Wire();
  const auto          disk = BRepBuilderAPI_MakeFace(gp_Pln(axes), circle, true).Face().Reversed();
  const auto          id   = BRepExt::store(session(), disk);
  const BRepExt::Vec3 pivot{3., -20., 16.};
  const double        angle = .08;
  for (const auto* reference : {static_cast<const BRepExt::Vec3*>(nullptr), &pivot})
  {
    const auto& solid = BRepExt::get(
      session(),
      BRepExt::extrudeProfiles(session(), {id}, {1., 0., 0.}, 6., {1., angle}, reference).resultId);
    const double neutralX = reference ? reference->x : 2.;
    const double r0       = 4. + (3. - neutralX) * std::tan(angle);
    const double r1       = 4. + (8. - neutralX) * std::tan(angle);
    EXPECT_NEAR(volume(solid), 5. * M_PI / 3. * (r0 * r0 + r0 * r1 + r1 * r1), 1.e-5);
  }
}

TEST(BRepSkinExt, ExtrudeDraftRefusesObliquePullAndInvalidAngle)
{
  const auto          face = BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), 0., 4., 0., 6.).Face();
  const auto          id   = BRepExt::store(session(), face);
  const BRepExt::Vec3 bad{0., std::numeric_limits<double>::infinity(), 0.};
  expectRefused(BRepExt::unsupported_geometry,
                [&] { BRepExt::extrudeProfiles(session(), {id}, {0., 1., 1.}, 3., {0., .1}); });
  expectRefused(BRepExt::invalid_input, [&] {
    BRepExt::extrudeProfiles(session(), {id}, {0., 0., 1.}, 3., {0., M_PI / 2.});
  });
  expectRefused(BRepExt::invalid_input,
                [&] { BRepExt::extrudeProfiles(session(), {id}, {0., 0., 1.}, 3., {0., 1.e-14}); });
  expectRefused(BRepExt::invalid_input, [&] {
    BRepExt::extrudeProfiles(session(), {id}, {0., 0., 1.}, 3., {0., .1}, &bad);
  });
}

TEST(BRepSkinExt, ExtrudeDraftWidensAHoleAsTheOutlineNarrows)
{
  const auto rectangle = [](double x, double y) {
    return BRepBuilderAPI_MakePolygon(gp_Pnt(-x, -y, 0.),
                                      gp_Pnt(x, -y, 0.),
                                      gp_Pnt(x, y, 0.),
                                      gp_Pnt(-x, y, 0.),
                                      true)
      .Wire();
  };
  BRepBuilderAPI_MakeFace frame(gp_Pln(gp::XOY()), rectangle(6., 5.), true);
  frame.Add(TopoDS::Wire(rectangle(2., 1.).Reversed()));
  const auto   id    = BRepExt::store(session(), frame.Face());
  const double angle = .07;
  const auto&  solid = BRepExt::get(
    session(),
    BRepExt::extrudeProfiles(session(), {id}, {0., 0., 1.}, 3., {-1., angle}).resultId);
  ASSERT_TRUE(BRepCheck_Analyzer(solid).IsValid());
  const auto sectionArea = [&](double z) {
    const double inset = z * std::tan(angle);
    return 4. * ((6. - inset) * (5. - inset) - (2. + inset) * (1. + inset));
  };
  // The area is quadratic in z, so Simpson's rule gives the exact volume.
  EXPECT_NEAR(volume(solid),
              4. / 6. * (sectionArea(-1.) + 4. * sectionArea(1.) + sectionArea(3.)),
              1.e-5);
  for (double z : {-1., 3.})
  {
    const double inset = z * std::tan(angle);
    expectCorner(solid, gp_Pnt(6. - inset, 5. - inset, z));
    expectCorner(solid, gp_Pnt(-2. - inset, 1. + inset, z));
  }

  // OCCT finishes this draft even though the growing hole crosses the outer wall.
  BRepBuilderAPI_MakeFace narrow(gp_Pln(gp::XOY()), rectangle(2., 3.), true);
  narrow.Add(TopoDS::Wire(rectangle(1., 1.).Reversed()));
  const auto narrowId = BRepExt::store(session(), narrow.Face());
  expectRefused(BRepExt::no_solution, [&] {
    BRepExt::extrudeProfiles(session(), {narrowId}, {0., 0., 1.}, 3., {0., std::atan(.2)});
  });
}

TEST(BRepSkinExt, ExtrudeWallKeepsTheOriginalRectangleAsOneBoundary)
{
  const auto face = BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), -1., 8., 3., 9.).Face();
  const auto id   = BRepExt::store(session(), face);
  for (double t : {1.25, -.75})
  {
    const auto& solid = BRepExt::get(
      session(),
      BRepExt::extrudeProfiles(session(), {id}, {0., 0., 1.}, 6., {2., 0., t}).resultId);
    ASSERT_EQ(solid.ShapeType(), TopAbs_SOLID);
    const double band  = std::abs((9. + 2. * t) * (6. + 2. * t) - 54.);
    const double walls = 2. * (9. + 6.) + 2. * (9. + 6. + 4. * t);
    EXPECT_NEAR(volume(solid), 4. * band, 1.e-6);
    EXPECT_NEAR(area(solid), 2. * band + 4. * walls, 1.e-6);
    for (double z : {2., 6.})
      for (double offset : {0., t})
        for (double x : {-1. - offset, 8. + offset})
          for (double y : {3. - offset, 9. + offset})
            expectCorner(solid, gp_Pnt(x, y, z));
  }
}

TEST(BRepSkinExt, ExtrudeWallFollowsBothBoundariesOfAnAnnulus)
{
  const gp_Ax2 axes(gp_Pnt(2., -7., 3.), gp_Dir(0., 1., 0.));
  const auto   circle = [&](double r) {
    return BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(axes, r)).Edge()).Wire();
  };
  BRepBuilderAPI_MakeFace ring(gp_Pln(axes), circle(7.), true);
  ring.Add(TopoDS::Wire(circle(3.).Reversed()));
  const auto id = BRepExt::store(session(), ring.Face().Reversed());
  for (double t : {.75, -.5})
  {
    const auto& walls = BRepExt::get(
      session(),
      BRepExt::extrudeProfiles(session(), {id}, {0., 1., 0.}, -5., {0., 0., t}).resultId);
    int count = 0;
    for (TopExp_Explorer it(walls, TopAbs_SOLID); it.More(); it.Next())
      ++count;
    EXPECT_EQ(count, 2);
    // A miter-free circular band contributes pi * abs(R'^2-R^2) at each rim.
    const double band =
      M_PI * (std::abs((7. + t) * (7. + t) - 49.) + std::abs((3. - t) * (3. - t) - 9.));
    EXPECT_NEAR(volume(walls), 5. * band, 1.e-5);
  }
}

TEST(BRepSkinExt, ExtrudeWallRefusesACollapsedOpeningAndUnspecifiedDraftCombination)
{
  const auto id =
    BRepExt::store(session(), BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), 0., 2., 0., 4.).Face());
  // Nothing is left of a 2 mm wide region 3 mm inside its boundary.
  expectRefused(BRepExt::no_solution, [&] {
    BRepExt::extrudeProfiles(session(), {id}, {0., 0., 1.}, 3., {0., 0., -3.});
  });
  expectRefused(BRepExt::unsupported_geometry, [&] {
    BRepExt::extrudeProfiles(session(), {id}, {0., 0., 1.}, 3., {0., .1, .25});
  });
  expectRefused(BRepExt::invalid_input, [&] {
    BRepExt::extrudeProfiles(session(), {id}, {0., 0., 1.}, 3., {0., 0., 1.e-9});
  });
}

TEST(BRepSkinExt, ExtrudeDirectAndIndividualPlaceEachSelectedFace)
{
  const auto flat = BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), 0., 2., 0., 3.).Face();
  for (bool reverseUV : {false, true})
  {
    gp_Pln plane(gp_Pnt(12., 1., -7.), gp_Dir(1., 0., 0.));
    if (reverseUV)
      plane.UReverse();
    auto side = BRepBuilderAPI_MakeFace(plane, -2., 2., -1., 1.).Face();
    if (!reverseUV)
      side.Reverse();
    const std::vector<uint32_t> ids{BRepExt::store(session(), flat),
                                    BRepExt::store(session(), side)};
    for (bool individual : {false, true})
    {
      const auto  made     = individual
                               ? BRepExt::extrudeAlongNormals(session(), ids, 5., {1.})
                               : BRepExt::extrudeProfiles(session(), ids, {3., 0., 4.}, 5., {1.});
      const auto& compound = BRepExt::get(session(), made.resultId);
      ASSERT_EQ(compound.ShapeType(), TopAbs_COMPOUND);
      TopoDS_Iterator parts(compound);
      for (size_t i = 0; i < ids.size(); ++i)
      {
        ASSERT_TRUE(parts.More());
        const gp_Vec normal = i == 0 ? gp_Vec(0., 0., 1.) : gp_Vec(-1., 0., 0.);
        const gp_Vec unit   = individual ? normal : gp_Vec(.6, 0., .8);
        GProp_GProps source, solid;
        BRepGProp::SurfaceProperties(BRepExt::get(session(), ids[i]), source);
        BRepGProp::VolumeProperties(parts.Value(), solid);
        EXPECT_NEAR(solid.Mass(), source.Mass() * 4. * std::abs(normal.Dot(unit)), 1.e-7);
        EXPECT_LT(solid.CentreOfMass().Distance(source.CentreOfMass().Translated(unit * 3.)),
                  1.e-7);
        parts.Next();
      }
      EXPECT_FALSE(parts.More());
    }
  }
}

TEST(BRepSkinExt, ExtrudeDraftKeepsTheCornersOfAnLProfileSharp)
{
  const auto id = BRepExt::store(session(), lProfile());
  for (double angle : {.1, -.06})
  {
    const auto& solid = BRepExt::get(
      session(),
      BRepExt::extrudeProfiles(session(), {id}, {0., 0., 1.}, 3., {0., angle}).resultId);
    ASSERT_TRUE(BRepCheck_Analyzer(solid).IsValid());
    const auto sectionArea = [&](double h) {
      const double d = h * std::tan(angle);
      return 18. - 22. * d + 4. * d * d;
    };
    // The area is quadratic in the height, so Simpson's rule gives the exact volume.
    EXPECT_NEAR(volume(solid),
                3. / 6. * (sectionArea(0.) + 4. * sectionArea(1.5) + sectionArea(3.)),
                1.e-6);
    const double d = 3. * std::tan(angle);
    for (const auto& [x, y] :
         {std::pair{d, d}, {6. - d, 2. - d}, {2. - d, 2. - d}, {2. - d, 5. - d}})
      expectCorner(solid, gp_Pnt(x, y, 4.));
  }
}

TEST(BRepSkinExt, ExtrudeDraftTurnsTheRoundEndsOfAStadiumIntoCones)
{
  const double r = 3., s = 4., angle = .08;
  const auto   id    = BRepExt::store(session(), stadiumProfile(r, s));
  const auto&  solid = BRepExt::get(
    session(),
    BRepExt::extrudeProfiles(session(), {id}, {0., 0., 1.}, 5., {-1., angle}).resultId);
  ASSERT_TRUE(BRepCheck_Analyzer(solid).IsValid());
  const auto sectionArea = [&](double h) {
    const double inner = r - h * std::tan(angle);
    return M_PI * inner * inner + 2. * inner * s;
  };
  // The area is quadratic in the height, so Simpson's rule gives the exact volume.
  EXPECT_NEAR(volume(solid),
              6. / 6. * (sectionArea(-1.) + 4. * sectionArea(2.) + sectionArea(5.)),
              1.e-5);
}

TEST(BRepSkinExt, ExtrudeWallFollowsConcaveAndRoundOutlines)
{
  const auto l       = BRepExt::store(session(), lProfile());
  const auto stadium = BRepExt::store(session(), stadiumProfile(3., 4.));
  for (double t : {.5, -.4})
  {
    const auto wallVolume = [&](uint32_t id) {
      return volume(BRepExt::get(
        session(),
        BRepExt::extrudeProfiles(session(), {id}, {0., 0., 1.}, 2., {0., 0., t}).resultId));
    };
    EXPECT_NEAR(wallVolume(l), 2. * std::abs(22. * t + 4. * t * t), 1.e-6);
    EXPECT_NEAR(wallVolume(stadium), 2. * std::abs(M_PI * (6. * t + t * t) + 8. * t), 1.e-6);
  }
}

TEST(BRepSkinExt, ExtrudeDraftAndWallOfSmoothOutlinesHaveSteinerVolumes)
{
  const auto within = [](const Handle(Geom_Curve)& outline) {
    return BRepBuilderAPI_MakeFace(
             gp_Pln(gp::XOY()),
             BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(outline).Edge()).Wire(),
             true)
      .Face();
  };
  occ::handle<NCollection_HArray1<gp_Pnt>> points = new NCollection_HArray1<gp_Pnt>(1, 8);
  for (int i = 0; i < 8; ++i)
  {
    const double t = 2. * M_PI * i / 8., r = 5. + .6 * std::cos(2. * t) + .3 * std::sin(3. * t);
    points->SetValue(i + 1, gp_Pnt(r * std::cos(t), r * std::sin(t), 0.));
  }
  GeomAPI_Interpolate spline(points, true, 1.e-9);
  spline.Perform();
  ASSERT_TRUE(spline.IsDone());
  for (const auto& face : {within(new Geom_Ellipse(gp::XOY(), 6., 4.)), within(spline.Curve())})
  {
    // The area A and the length L of the outline, integrated to a tolerance. A smooth convex
    // outline moved along its normal by d bounds the area A + L d + pi d^2 (Steiner).
    GProp_GProps region;
    BRepGProp::SurfaceProperties(face, region, 1.e-10);
    const double A = region.Mass();
    const double L = GCPnts_AbscissaPoint::Length(
      BRepAdaptor_Curve(TopoDS::Edge(TopExp_Explorer(face, TopAbs_EDGE).Current())),
      1.e-10);
    const auto id = BRepExt::store(session(), face);
    for (double angle : {.05, -.04})
    {
      const auto& solid = BRepExt::get(
        session(),
        BRepExt::extrudeProfiles(session(), {id}, {0., 0., 1.}, 3., {0., angle}).resultId);
      ASSERT_TRUE(BRepCheck_Analyzer(solid).IsValid());
      // The integral of A - L h t + pi h^2 t^2 over the heights h from 0 to 3.
      const double t = std::tan(angle);
      EXPECT_NEAR(volume(solid), 3. * A - 4.5 * L * t + 9. * M_PI * t * t, 1.e-5);
    }
    for (double thickness : {.5, -.4})
    {
      const auto& wall = BRepExt::get(
        session(),
        BRepExt::extrudeProfiles(session(), {id}, {0., 0., 1.}, 2., {0., 0., thickness}).resultId);
      ASSERT_TRUE(BRepCheck_Analyzer(wall).IsValid());
      EXPECT_NEAR(volume(wall), 2. * std::abs(L * thickness + M_PI * thickness * thickness), 1.e-5);
    }
  }
}
