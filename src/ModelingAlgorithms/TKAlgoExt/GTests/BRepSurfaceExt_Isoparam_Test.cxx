// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRep_Tool.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <Geom_BSplineSurface.hxx>
#include <TopExp.hxx>
#include <gp_Pln.hxx>
#include <gtest/gtest.h>

namespace
{
using namespace BRepExt;
using namespace BRepExtTest;

int number(const TopoDS_Shape& shape, TopAbs_ShapeEnum kind)
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> unique;
  TopExp::MapShapes(shape, kind, unique);
  return unique.Extent();
}

TEST(BRepSurfaceExt, IsoparamCountPlacesClippedCurvesOrEdgesAboutTheChosenCentre)
{
  for (int seed : {1, 3})
  {
    const double w = 9. + seed, h = 13. - seed;
    const auto   face = BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), 0., w, 0., h).Face();
    const auto   id   = store(session(), face);
    for (bool u : {false, true})
      for (double spacing : {0., .13})
      {
        const double step   = spacing == 0. ? .25 : spacing;
        const auto   curves = isoparamFamily(session(),
                                             id,
                                             id,
                                             u,
                                             .43,
                                             3,
                                             IsoparamOutput::Curves,
                                             1.e-7,
                                             {},
                                             failureHashBound,
                                             spacing);
        const auto&  edges  = get(session(), curves.resultId);
        EXPECT_EQ(number(edges, TopAbs_EDGE), 3);
        EXPECT_EQ(number(edges, TopAbs_FACE), 0);
        EXPECT_NEAR(length(edges), 3. * (u ? h : w), 1.e-8);
        for (TopExp_Explorer it(edges, TopAbs_VERTEX); it.More(); it.Next())
        {
          const gp_Pnt q = BRep_Tool::Pnt(TopoDS::Vertex(it.Current()));
          const double f = (u ? q.X() / w : q.Y() / h);
          EXPECT_NEAR(f, .43 + std::round((f - .43) / step) * step, 1.e-10);
          const double end = u ? q.Y() / h : q.X() / w;
          EXPECT_LT(std::min(std::abs(end), std::abs(1. - end)), 1.e-10);
        }
        const auto  cut  = isoparamFamily(session(),
                                          id,
                                          id,
                                          u,
                                          .43,
                                          3,
                                          IsoparamOutput::Edges,
                                          1.e-7,
                                          {},
                                          failureHashBound,
                                          spacing);
        const auto& body = get(session(), cut.resultId);
        EXPECT_EQ(number(body, TopAbs_FACE), 4);
        EXPECT_NEAR(area(body), w * h, 1.e-8);
        for (TopExp_Explorer it(body, TopAbs_FACE); it.More(); it.Next())
          EXPECT_EQ(BRepAdaptor_Surface(TopoDS::Face(it.Current())).GetType(), GeomAbs_Plane);
      }
  }
}

TEST(BRepSurfaceExt, IsoparamSubdivideKeepsSolidVolumeAndSharedPlanarBoundaries)
{
  for (int seed : {1, 4})
  {
    const double w = 7. + seed, h = 5. + seed, d = 3. + seed;
    gp_Trsf      transform;
    transform.SetRotation(gp_Ax1(gp_Pnt(1, 2, 3), gp_Dir(1, 2, -1)), .12 * seed);
    const auto box  = BRepPrimAPI_MakeBox(w, h, d).Shape().Moved(TopLoc_Location(transform));
    const auto face = TopoDS::Face(TopExp_Explorer(box, TopAbs_FACE).Current());
    const auto id = store(session(), box), member = store(session(), face);
    for (bool u : {true, false})
    {
      const auto  cut   = isoparamFamily(session(),
                                         id,
                                         member,
                                         u,
                                         .5,
                                         2,
                                         IsoparamOutput::Subdivide,
                                         1.e-7,
                                         {failureHash(face)},
                                         failureHashBound);
      const auto& solid = get(session(), cut.resultId);
      EXPECT_EQ(solid.ShapeType(), TopAbs_SOLID);
      EXPECT_TRUE(BRepCheck_Analyzer(solid).IsValid());
      EXPECT_NEAR(volume(solid), w * h * d, 1.e-7);
      EXPECT_NEAR(area(solid), 2. * (w * h + w * d + h * d), 1.e-7);
      EXPECT_EQ(number(solid, TopAbs_FACE), 8);
      EXPECT_EQ(number(solid, TopAbs_EDGE), 18);
      EXPECT_EQ(number(solid, TopAbs_VERTEX), 12);
      ASSERT_EQ(cut.modified.size(), 5u);
      EXPECT_EQ(cut.modified[0], failureHash(face));
      EXPECT_EQ(cut.modified[1], 3);
      int splines = 0;
      for (TopExp_Explorer it(solid, TopAbs_FACE); it.More(); it.Next())
      {
        const auto                f = TopoDS::Face(it.Current());
        const BRepAdaptor_Surface s(f);
        if (s.GetType() != GeomAbs_BSplineSurface)
          continue;
        EXPECT_EQ(s.NbUPoles(), 2);
        EXPECT_EQ(s.NbVPoles(), 2);
        EXPECT_NEAR(area(f), area(face) / 3., 1.e-8);
        ++splines;
      }
      EXPECT_EQ(splines, 3);
      EXPECT_EQ(number(box, TopAbs_FACE), 6);
    }
  }
}

TEST(BRepSurfaceExt, IsoparamSubdivideRestrictsCurvedNetsAndSharesTheCutPoleRow)
{
  for (int seed : {1, 2})
  {
    // The exact bilinear saddle is (8u, 5v, seed*u*v), with an off-centre split in each direction.
    NCollection_Array2<gp_Pnt> poles(1, 2, 1, 2);
    for (int i = 0; i <= 1; ++i)
      for (int j = 0; j <= 1; ++j)
        poles(i + 1, j + 1) = gp_Pnt(8 * i, 5 * j, seed * i * j);
    NCollection_Array1<double> knots(1, 2);
    knots(1) = 0.;
    knots(2) = 1.;
    NCollection_Array1<int> mults(1, 2);
    mults.Init(2);
    Handle(Geom_BSplineSurface) source =
      new Geom_BSplineSurface(poles, knots, knots, mults, mults, 1, 1);
    source->IncreaseDegree(3, 2);
    source->InsertUKnot(.72, 1, 0.);
    source->InsertVKnot(.19, 1, 0.);
    const auto face = BRepBuilderAPI_MakeFace(source, 1.e-7).Face();
    const auto id   = store(session(), face.Reversed());
    for (bool u : {false, true})
    {
      const double t     = .26 + .11 * seed;
      const auto   cut   = isoparamFamily(session(),
                                          id,
                                          id,
                                          u,
                                          t,
                                          1,
                                          IsoparamOutput::Subdivide,
                                          1.e-7,
                                          {},
                                          failureHashBound);
      const auto&  shape = get(session(), cut.resultId);
      EXPECT_EQ(number(shape, TopAbs_FACE), 2);
      EXPECT_EQ(number(shape, TopAbs_EDGE), 7);
      Handle(Geom_BSplineSurface) low, high;
      for (TopExp_Explorer it(shape, TopAbs_FACE); it.More(); it.Next())
      {
        const auto part = TopoDS::Face(it.Current());
        EXPECT_EQ(part.Orientation(), TopAbs_REVERSED);
        const auto s = occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(part));
        ASSERT_FALSE(s.IsNull());
        double a, b, c, d;
        s->Bounds(a, b, c, d);
        if (std::abs((u ? b : d) - t) < 1.e-10)
          low = s;
        if (std::abs((u ? a : c) - t) < 1.e-10)
          high = s;
        for (double x : {a, .37 * a + .63 * b, b})
          for (double y : {c, .74 * c + .26 * d, d})
            EXPECT_LT(s->Value(x, y).Distance(gp_Pnt(8 * x, 5 * y, seed * x * y)), 1.e-10);
      }
      ASSERT_FALSE(low.IsNull());
      ASSERT_FALSE(high.IsNull());
      const int n = u ? low->NbVPoles() : low->NbUPoles();
      ASSERT_EQ(n, u ? high->NbVPoles() : high->NbUPoles());
      for (int j = 1; j <= n; ++j)
        EXPECT_LT((u ? low->Pole(low->NbUPoles(), j) : low->Pole(j, low->NbVPoles()))
                    .Distance(u ? high->Pole(1, j) : high->Pole(j, 1)),
                  1.e-10);
    }
  }
}

TEST(BRepSurfaceExt, IsoparamSubdividePreservesTrimmedHolesAndRejectsOutOfRangeFamilies)
{
  for (const double side : {2., 4.})
  {
    auto                       face = BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), 0., 10., 0., 10.);
    const double               a = 5. - side / 2., b = 5. + side / 2.;
    BRepBuilderAPI_MakePolygon hole;
    for (const auto& p : {gp_Pnt(a, a, 0), gp_Pnt(a, b, 0), gp_Pnt(b, b, 0), gp_Pnt(b, a, 0)})
      hole.Add(p);
    hole.Close();
    face.Add(hole.Wire());
    const auto  id    = store(session(), face.Face());
    const auto  cut   = isoparamFamily(session(),
                                       id,
                                       id,
                                       true,
                                       .5,
                                       1,
                                       IsoparamOutput::Subdivide,
                                       1.e-7,
                                       {},
                                       failureHashBound);
    const auto& shape = get(session(), cut.resultId);
    EXPECT_EQ(number(shape, TopAbs_FACE), 2);
    EXPECT_NEAR(area(shape), 100. - side * side, 1.e-8);
    for (TopExp_Explorer it(shape, TopAbs_FACE); it.More(); it.Next())
      EXPECT_NEAR(area(it.Current()), (100. - side * side) / 2., 1.e-8);
    EXPECT_THROW(isoparamFamily(session(),
                                id,
                                id,
                                true,
                                .1,
                                4,
                                IsoparamOutput::Subdivide,
                                1.e-7,
                                {},
                                failureHashBound),
                 Failure);
    EXPECT_THROW(isoparamFamily(session(),
                                id,
                                id,
                                true,
                                .5,
                                0,
                                IsoparamOutput::Curves,
                                1.e-7,
                                {},
                                failureHashBound),
                 Failure);
  }
}

TEST(BRepSurfaceExt, IsoparamSubdivideHasTheVerticesOfTheArchivedRectangleExport)
{
  // docs/occt-ext-surfacing-exports.zip, isoparam-subdivide.obj: a 20 x 30 mm rectangle in XY,
  // U at 0.5, count one, Subdivide on. The mesh has these six vertices and no others.
  const gp_Pnt exported[] = {gp_Pnt(0, 30, 0),
                             gp_Pnt(0, 0, 0),
                             gp_Pnt(10, 0, 0),
                             gp_Pnt(10, 30, 0),
                             gp_Pnt(20, 30, 0),
                             gp_Pnt(20, 0, 0)};
  const auto   id =
    store(session(), BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), 0., 20., 0., 30.).Face());
  const auto  cut   = isoparamFamily(session(),
                                     id,
                                     id,
                                     true,
                                     .5,
                                     1,
                                     IsoparamOutput::Subdivide,
                                     1.e-7,
                                     {},
                                     failureHashBound);
  const auto& shape = get(session(), cut.resultId);
  EXPECT_EQ(number(shape, TopAbs_FACE), 2);
  EXPECT_EQ(number(shape, TopAbs_EDGE), 7);
  ASSERT_EQ(number(shape, TopAbs_VERTEX), 6);
  for (const gp_Pnt& p : exported)
  {
    double nearest = 1.;
    for (TopExp_Explorer it(shape, TopAbs_VERTEX); it.More(); it.Next())
      nearest = std::min(nearest, p.Distance(BRep_Tool::Pnt(TopoDS::Vertex(it.Current()))));
    EXPECT_LT(nearest, 1.e-12);
  }
  for (TopExp_Explorer it(shape, TopAbs_FACE); it.More(); it.Next())
    EXPECT_NEAR(area(it.Current()), 300., 1.e-9);
}
} // namespace
