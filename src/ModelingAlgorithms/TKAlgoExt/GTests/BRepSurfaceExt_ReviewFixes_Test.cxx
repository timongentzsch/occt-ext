// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepSurfaceExt_Slide.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRep_Tool.hxx>
#include <BRepLib.hxx>
#include <GCE2d_MakeSegment.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <Geom_BSplineSurface.hxx>
#include <TopExp.hxx>
#include <gtest/gtest.h>

namespace
{
using namespace BRepExt;
using namespace BRepExtTest;

Handle(Geom_BSplineSurface) rectangle(double width, double height, double uMax, double vMax)
{
  NCollection_Array2<gp_Pnt> poles(1, 2, 1, 2);
  for (int i = 0; i < 2; ++i)
    for (int j = 0; j < 2; ++j)
      poles(i + 1, j + 1) = gp_Pnt(i * width, j * height, 0.);
  const double               u[] = {0., uMax}, v[] = {0., vMax};
  const int                  m[] = {2, 2};
  NCollection_Array1<double> uk(u[0], 1, 2), vk(v[0], 1, 2);
  NCollection_Array1<int>    mult(m[0], 1, 2);
  return new Geom_BSplineSurface(poles, uk, vk, mult, mult, 1, 1);
}

TopoDS_Face notchedFace()
{
  const auto support = rectangle(100., 100., 1., 1.);
  // Greville abscissae reproduce x(t) = t. One cubic basis lifts y only on (.01, .05).
  const double               k[] = {0., .01, .02, .03, .04, .05, 1.};
  const int                  m[] = {4, 1, 1, 1, 1, 1, 4};
  NCollection_Array1<double> knots(k[0], 1, 7);
  NCollection_Array1<int>    mults(m[0], 1, 7);
  const double               expanded[] = {0., 0., 0., 0., .01, .02, .03, .04, .05, 1., 1., 1., 1.};
  NCollection_Array1<gp_Pnt2d> poles(1, 9);
  for (int i = 0; i < 9; ++i)
    poles(i + 1) =
      gp_Pnt2d((expanded[i + 1] + expanded[i + 2] + expanded[i + 3]) / 3., i == 4 ? .1 : 0.);
  Handle(Geom2d_BSplineCurve) bottom = new Geom2d_BSplineCurve(poles, knots, mults, 3);
  BRepBuilderAPI_MakeWire     wire;
  wire.Add(BRepBuilderAPI_MakeEdge(bottom, support));
  const gp_Pnt2d corners[] = {{1., 0.}, {1., 1.}, {0., 1.}, {0., 0.}};
  for (int i = 0; i < 3; ++i)
    wire.Add(
      BRepBuilderAPI_MakeEdge(GCE2d_MakeSegment(corners[i], corners[i + 1]).Value(), support));
  const auto face = BRepBuilderAPI_MakeFace(support, wire.Wire()).Face();
  BRepLib::BuildCurves3d(face);
  return face;
}

TEST(BRepSurfaceExt, ReviewRefinementAndSlideRefuseANonrectangularTrim)
{
  const auto face = notchedFace();
  ASSERT_TRUE(BRepCheck_Analyzer(face).IsValid());
  GProp_GProps props;
  BRepGProp::SurfaceProperties(face, props, 1.e-9);
  // Integral of the cubic basis is its support width divided by four.
  ASSERT_NEAR(props.Mass(), 9990., 1.e-4);
  const auto id = store(session(), face);
  for (bool slide : {false, true})
  {
    try
    {
      const auto result = slide
                            ? slideSurfacePoles(session(), id, {0, 0}, {}, 1.e-7)
                            : subdivideSurface(session(), id, SurfaceSubdivision::Increment, 1.e-7);
      ADD_FAILURE() << (slide ? "Slide" : "Subdivide") << " returned area "
                    << area(get(session(), result.resultId)) << " for input area " << props.Mass();
    }
    catch (const Failure& failure)
    {
      EXPECT_EQ(failure.reason, unsupported_geometry);
    }
  }
}

TEST(BRepSurfaceExt, ReviewNaturalSidesRemainDistinctFromCloseParallelTrims)
{
  constexpr double height = 1.e8, inset = 5.e-13, tolerance = 1.e-7;
  const auto       s    = rectangle(1., height, 1., 1.);
  const auto       face = BRepBuilderAPI_MakeFace(s, 0., 1., inset, 1., tolerance).Face();
  ASSERT_TRUE(BRepCheck_Analyzer(face).IsValid());
  double low = height;
  for (TopExp_Explorer it(face, TopAbs_VERTEX); it.More(); it.Next())
    low = std::min(low, BRep_Tool::Pnt(TopoDS::Vertex(it.Current())).Y());
  ASSERT_NEAR(low, inset * height, tolerance);
  const auto id = store(session(), face);
  EXPECT_THROW(subdivideSurface(session(), id, SurfaceSubdivision::Double, tolerance), Failure);
  EXPECT_THROW(slideSurfacePoles(session(), id, {0, 0}, {}, tolerance), Failure);
}

TEST(BRepSurfaceExt, ReviewIsoparamSubdivideKeepsTheRequestedRailNearAKnot)
{
  constexpr double span = 1.e8, tolerance = 1.e-5;
  for (bool u : {true, false})
  {
    const double knot = u ? .5 : .375;
    const double cut  = knot + (u ? 5.e-10 : -4.e-10);
    const auto   s    = rectangle(u ? span : 10., u ? 10. : span, 1., 1.);
    if (u)
      s->InsertUKnot(knot, 1, 0.);
    else
      s->InsertVKnot(knot, 1, 0.);
    const auto id     = store(session(), BRepBuilderAPI_MakeFace(s, tolerance).Face());
    const auto result = isoparamFamily(session(),
                                       id,
                                       id,
                                       u,
                                       cut,
                                       1,
                                       IsoparamOutput::Subdivide,
                                       tolerance,
                                       {},
                                       failureHashBound);
    NCollection_IndexedDataMap<TopoDS_Shape,
                               NCollection_List<TopoDS_Shape>,
                               TopTools_ShapeMapHasher>
      neighbors;
    TopExp::MapShapesAndAncestors(get(session(), result.resultId),
                                  TopAbs_EDGE,
                                  TopAbs_FACE,
                                  neighbors);
    int rails = 0;
    for (int i = 1; i <= neighbors.Extent(); ++i)
      if (neighbors(i).Extent() == 2)
      {
        ++rails;
        BRepAdaptor_Curve rail(TopoDS::Edge(neighbors.FindKey(i)));
        for (double f : {0., .5, 1.})
        {
          const auto p =
            rail.Value(rail.FirstParameter() + f * (rail.LastParameter() - rail.FirstParameter()));
          EXPECT_NEAR(u ? p.X() : p.Y(), span * cut, tolerance);
        }
      }
    EXPECT_EQ(rails, 1);
  }
}

TEST(BRepSurfaceExt, ReviewIsoparamSubdivideRefusesCollapsedCuts)
{
  const auto face = BRepBuilderAPI_MakeFace(rectangle(10., 8., 1., 1.), 1.e-7).Face();
  const auto id   = store(session(), face);
  try
  {
    isoparamFamily(session(),
                   id,
                   id,
                   true,
                   .5,
                   2,
                   IsoparamOutput::Subdivide,
                   1.e-7,
                   {},
                   failureHashBound,
                   1.e-20);
    FAIL() << "The two requested cut parameters round to the same double";
  }
  catch (const Failure& failure)
  {
    EXPECT_EQ(failure.reason, invalid_input);
  }
}

TEST(BRepSurfaceExt, ReviewNormalSlideIgnoresKnotScale)
{
  const double ranges[][2] = {{1., 1.}, {1.e7, 1.e7}, {2.e10, 5.e5}};
  for (const auto& range : ranges)
  {
    SCOPED_TRACE(::testing::Message() << "U and V spans " << range[0] << ", " << range[1]);
    const auto       source = rectangle(1., 1., range[0], range[1]);
    const auto       id     = store(session(), BRepBuilderAPI_MakeFace(source, 1.e-7).Face());
    SurfacePoleSlide slide;
    slide.direction    = PoleDirection::Normal;
    slide.distance     = .125;
    const auto result  = slideSurfacePoles(session(), id, {0, 1}, slide, 1.e-7);
    const auto surface = occ::down_cast<Geom_BSplineSurface>(
      BRep_Tool::Surface(TopoDS::Face(get(session(), result.resultId))));
    ASSERT_FALSE(surface.IsNull());
    for (int i = 0; i < 2; ++i)
      for (int j = 0; j < 2; ++j)
        EXPECT_LT(surface->Pole(i + 1, j + 1).Distance(gp_Pnt(i, j, i == 0 && j == 1 ? .125 : 0.)),
                  1.e-12);
  }
}
} // namespace
