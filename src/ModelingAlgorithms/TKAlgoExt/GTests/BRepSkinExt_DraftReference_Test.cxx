// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"

#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepTools.hxx>
#include <TopExp.hxx>
#include <gtest/gtest.h>
#include <limits>

using namespace BRepExtTest;

namespace
{
// The wall y = (z-hinge)*s displaces a trapezoidal prism from the original box.
void expectBoxDraft(const TopoDS_Shape& shape, double w, double d, double h, double hinge, double s)
{
  EXPECT_NEAR(volume(shape), w * h * (d - (h / 2. - hinge) * s), 1.e-6);
  for (double x : {0., w})
    for (double z : {0., h})
    {
      const gp_Pnt p(x, (z - hinge) * s, z);
      double       gap = RealLast();
      for (TopExp_Explorer it(shape, TopAbs_VERTEX); it.More(); it.Next())
        gap = std::min(gap, p.Distance(BRep_Tool::Pnt(TopoDS::Vertex(it.Current()))));
      EXPECT_LT(gap, 1.e-7);
    }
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

TEST(BRepSkinExt, DraftReferenceNormalAndSignedOffsetLocateTheHinge)
{
  for (double h : {4., 9.})
  {
    BRepPrimAPI_MakeBox box(8., 6., h);
    const auto          i    = BRepExt::store(session(), box.Shape());
    const auto          wall = BRepExt::store(session(), box.LeftFace());
    for (bool down : {false, true})
    {
      const TopoDS_Shape top = box.TopFace();
      const auto         ref = BRepExt::store(session(), down ? top.Reversed() : top);
      for (double offset : {0., -1.5, 2.})
      {
        const double angle = .13, sign = down ? -1. : 1.;
        const auto   made =
          BRepExt::draftFacesFromReference(session(), i, {wall}, angle, ref, {}, 1, offset);
        expectBoxDraft(BRepExt::get(session(), made.resultId),
                       8.,
                       6.,
                       h,
                       h + sign * offset,
                       sign * std::tan(angle));
      }
    }
  }
}

TEST(BRepSkinExt, DraftReferenceSecondaryPlaneSetsPullIndependentlyOfTheHinge)
{
  BRepPrimAPI_MakeBox box(8., 10., 5.);
  const auto          shape   = BRepExt::store(session(), box.Shape());
  const auto          wall    = BRepExt::store(session(), box.LeftFace());
  const auto          neutral = BRepExt::store(session(), box.TopFace());
  for (double tilt : {-.11, .17})
  {
    const gp_Dir n(0., std::sin(tilt), std::cos(tilt));
    // Moving the secondary face parallel to itself cannot displace the chosen hinge.
    const auto pull = BRepExt::store(
      session(),
      BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(-12., 17., 31.), n), -2., 2., -3., 3.).Face());
    const auto made =
      BRepExt::draftFacesFromReference(session(), shape, {wall}, .08, neutral, {}, 1, -1., pull);
    expectBoxDraft(BRepExt::get(session(), made.resultId), 8., 10., 5., 4., std::tan(tilt + .08));
  }
}

TEST(BRepSkinExt, DraftCurveHoldsTheWallAtTheHeightOfAStraightAnchor)
{
  BRepPrimAPI_MakeBox box(8., 6., 5.);
  const auto          body       = BRepExt::store(session(), box.Shape());
  const auto          wall       = BRepExt::store(session(), box.LeftFace());
  const auto          draftAbout = [&](const TopoDS_Shape& anchor, double z) {
    const auto made = BRepExt::draftFacesAboutCurve(session(),
                                                    body,
                                                    {wall},
                                                    .14,
                                                    BRepExt::store(session(), anchor),
                                                    {0., 0., 2.},
                                                    {},
                                                    1);
    expectBoxDraft(BRepExt::get(session(), made.resultId), 8., 6., 5., z, std::tan(.14));
  };
  for (double z : {0., 5.})
  {
    const auto edges =
      edgesWhere(box.LeftFace(), [z](const double* b) { return near(b[2], z) && near(b[5], z); });
    ASSERT_EQ(edges.size(), 1u);
    draftAbout(edges.front().Reversed(), z);
  }
  // A curve off the body anchors the wall at its height just the same.
  draftAbout(BRepBuilderAPI_MakeEdge(gp_Pnt(-3., -2., 2.), gp_Pnt(11., 4., 2.)).Edge(), 2.);
}

TEST(BRepSkinExt, DraftCurveHoldsTheCircularRimOfACylinder)
{
  for (double radius : {3., 6.})
  {
    const double             h = 4., angle = .09;
    const gp_Ax2             frame(gp_Pnt(-3., 2., 7.), gp_Dir(1., 2., 3.));
    BRepPrimAPI_MakeCylinder cylinder(frame, radius, h);
    const auto               body   = BRepExt::store(session(), cylinder.Shape());
    const auto               wall   = BRepExt::store(session(), cylinder.Cylinder().LateralFace());
    const auto               rim    = BRepTools::OuterWire(cylinder.Cylinder().TopFace());
    const auto               curve  = BRepExt::store(session(), rim);
    const auto               n      = frame.Direction();
    const auto               made   = BRepExt::draftFacesAboutCurve(session(),
                                                                    body,
                                                                    {wall},
                                                                    angle,
                                                                    curve,
                                                                    {n.X(), n.Y(), n.Z()},
                                                                    {},
                                                                    1);
    const double             bottom = radius + h * std::tan(angle);
    const auto&              solid  = BRepExt::get(session(), made.resultId);
    EXPECT_NEAR(volume(solid),
                M_PI * h / 3. * (radius * radius + radius * bottom + bottom * bottom),
                1.e-6);
    // The cap at the anchor preserves the area and centre of the given circle.
    const gp_Pnt top   = frame.Location().Translated(gp_Vec(n) * h);
    bool         found = false;
    for (TopExp_Explorer it(solid, TopAbs_FACE); it.More(); it.Next())
    {
      GProp_GProps cap;
      BRepGProp::SurfaceProperties(it.Current(), cap);
      if (cap.CentreOfMass().Distance(top) < 1.e-7)
      {
        EXPECT_NEAR(cap.Mass(), M_PI * radius * radius, 1.e-7);
        found = true;
      }
    }
    EXPECT_TRUE(found);
  }
}

TEST(BRepSkinExt, DraftReferenceRefusesAnchorsOffOnePlaneAndCurvedReferences)
{
  BRepPrimAPI_MakeBox      box(8., 6., 5.);
  BRepPrimAPI_MakeCylinder cylinder(3., 4.);
  const auto               body    = BRepExt::store(session(), box.Shape());
  const auto               wall    = BRepExt::store(session(), box.LeftFace());
  const auto               neutral = BRepExt::store(session(), box.TopFace());
  const auto               curved  = BRepExt::store(session(), cylinder.Cylinder().LateralFace());
  const auto               edges =
    edgesWhere(box.LeftFace(), [](const double* b) { return near(b[2], 5.) && near(b[5], 5.); });
  ASSERT_EQ(edges.size(), 1u);
  const auto edge  = BRepExt::store(session(), edges.front());
  const auto about = [&](uint32_t anchor, BRepExt::Vec3 pull) {
    return [=] { BRepExt::draftFacesAboutCurve(session(), body, {wall}, .1, anchor, pull, {}, 1); };
  };
  const auto against = [&](uint32_t reference, double offset, uint32_t pull) {
    return [=] {
      BRepExt::draftFacesFromReference(session(), body, {wall}, .1, reference, {}, 1, offset, pull);
    };
  };
  expectRefused(BRepExt::unsupported_geometry, about(edge, {1., 0., 1.}));
  expectRefused(
    BRepExt::unsupported_geometry,
    about(BRepExt::store(session(), BRepTools::OuterWire(box.LeftFace())), {0., 0., 1.}));
  expectRefused(BRepExt::invalid_input, about(edge, {0., 0., 0.}));
  expectRefused(BRepExt::invalid_input, about(neutral, {0., 0., 1.}));
  expectRefused(BRepExt::unsupported_geometry, against(curved, 0., 0));
  expectRefused(BRepExt::unsupported_geometry, against(neutral, 0., curved));
  expectRefused(BRepExt::invalid_input, against(edge, 0., 0));
  expectRefused(BRepExt::invalid_input,
                against(neutral, std::numeric_limits<double>::infinity(), 0));
}
