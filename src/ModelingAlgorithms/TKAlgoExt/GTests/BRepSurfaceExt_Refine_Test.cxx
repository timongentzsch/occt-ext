// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRep_Tool.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <Geom_BSplineSurface.hxx>
#include <TopExp.hxx>
#include <gtest/gtest.h>

namespace
{
using namespace BRepExt;
using namespace BRepExtTest;

gp_Pnt corner(int seed, int u, int v)
{
  return {3. * u + v, (4. + seed) * v, 1. + seed * u * v - .2 * u + .3 * v};
}

double weight(int seed, int u, int v)
{
  return 1. + .25 * seed * u + .19 * v + .17 * u * v;
}

// Independent homogeneous bilinear formula in normalized coordinates.
gp_Pnt rationalPoint(int seed, double u, double v)
{
  double sum = 0.;
  gp_XYZ p;
  for (int i = 0; i <= 1; ++i)
    for (int j = 0; j <= 1; ++j)
    {
      const double w = (i ? u : 1. - u) * (j ? v : 1. - v) * weight(seed, i, j);
      p += corner(seed, i, j).XYZ() * w;
      sum += w;
    }
  return gp_Pnt(p / sum);
}

Handle(Geom_BSplineSurface) rationalPatch(int seed)
{
  NCollection_Array2<gp_Pnt> poles(1, 2, 1, 2);
  NCollection_Array2<double> weights(1, 2, 1, 2);
  for (int i = 0; i <= 1; ++i)
    for (int j = 0; j <= 1; ++j)
    {
      poles(i + 1, j + 1)   = corner(seed, i, j);
      weights(i + 1, j + 1) = weight(seed, i, j);
    }
  NCollection_Array1<double> knots(1, 2);
  knots(1) = 0.;
  knots(2) = 1.;
  NCollection_Array1<int> mults(1, 2);
  mults.Init(2);
  Handle(Geom_BSplineSurface) s =
    new Geom_BSplineSurface(poles, weights, knots, knots, mults, mults, 1, 1);
  s->IncreaseDegree(seed + 1, 4 - seed);
  s->InsertUKnot(.1, 1, 0.);
  s->InsertUKnot(.6, 1, 0.);
  s->InsertVKnot(.25, 1, 0.);
  return s;
}

void checkRational(int seed, const Geom_BSplineSurface& s)
{
  for (double u : {0., .1, .267, .51, .6, .824, 1.})
    for (double v : {0., .197, .25, .451, .71, 1.})
      EXPECT_LT(s.Value(u, v).Distance(rationalPoint(seed, u, v)), 1.e-10);
}

TEST(BRepSurfaceExt, SubdivideExactlyRefinesNonuniformRationalLayouts)
{
  for (int seed : {1, 2})
  {
    const auto source = rationalPatch(seed);
    const auto face   = BRepBuilderAPI_MakeFace(source, 1.e-7).Face();
    const auto id     = store(session(), face.Reversed());
    for (const auto rule : {SurfaceSubdivision::Increment, SurfaceSubdivision::Double})
    {
      const auto result = subdivideSurface(session(), id, rule, 1.e-7);
      const auto after  = TopoDS::Face(get(session(), result.resultId));
      EXPECT_EQ(after.Orientation(), TopAbs_REVERSED);
      const auto s = occ::down_cast<Geom_BSplineSurface>(BRep_Tool::Surface(after));
      ASSERT_FALSE(s.IsNull());
      const bool both = rule == SurfaceSubdivision::Double;
      EXPECT_EQ(s->UDegree(), both ? 2 * source->UDegree() : source->UDegree() + 1);
      EXPECT_EQ(s->VDegree(), both ? 2 * source->VDegree() : source->VDegree() + 1);
      const std::vector<double> uk = both ? std::vector<double>{0, .05, .1, .35, .6, .8, 1}
                                          : std::vector<double>{0, .1, .35, .6, 1};
      const std::vector<double> vk =
        both ? std::vector<double>{0, .125, .25, .625, 1} : std::vector<double>{0, .25, .625, 1};
      ASSERT_EQ(s->NbUKnots(), int(uk.size()));
      ASSERT_EQ(s->NbVKnots(), int(vk.size()));
      for (int i = 0; i < s->NbUKnots(); ++i)
        EXPECT_NEAR(s->UKnot(i + 1), uk[i], 1.e-14);
      for (int i = 0; i < s->NbVKnots(); ++i)
        EXPECT_NEAR(s->VKnot(i + 1), vk[i], 1.e-14);
      checkRational(seed, *s);
    }
    EXPECT_EQ(source->NbUKnots(), 4);
    EXPECT_EQ(source->NbVKnots(), 3);
  }
}

TEST(BRepSurfaceExt, RaiseDegreeInTheOwnerKeepsBoxVolumeSharedEdgesAndHistory)
{
  for (int seed : {1, 3})
  {
    const gp_Ax2 axes(gp_Pnt(11 * seed, -3, 2), gp_Dir(1, 2, 3), gp_Dir(2, -1, 0));
    const double w = 4 + seed, h = 7 - seed, d = 5 + seed;
    const auto   box = BRepPrimAPI_MakeBox(axes, w, h, d).Shape();
    const auto   id  = store(session(), box);
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> faces;
    TopExp::MapShapes(box, TopAbs_FACE, faces);
    const auto       chosen = store(session(), faces.FindKey(2));
    std::vector<int> hashes;
    for (const auto& face : faces)
      hashes.push_back(failureHash(face));
    for (bool whole : {false, true})
    {
      const auto result =
        whole ? raiseSurfaceDegree(session(), id, seed, 1, 1.e-7, hashes, failureHashBound)
              : raiseFaceDegrees(session(), id, {chosen}, seed, 1, 1.e-7, hashes, failureHashBound);
      const auto& shape = get(session(), result.resultId);
      EXPECT_EQ(shape.ShapeType(), TopAbs_SOLID);
      EXPECT_TRUE(BRepCheck_Analyzer(shape).IsValid());
      EXPECT_NEAR(volume(shape), w * h * d, 1.e-7);
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> edges;
      TopExp::MapShapes(shape, TopAbs_EDGE, edges);
      EXPECT_EQ(edges.Extent(), 12);
      int elevated = 0;
      for (TopExp_Explorer it(shape, TopAbs_FACE); it.More(); it.Next())
      {
        const BRepAdaptor_Surface surface(TopoDS::Face(it.Current()));
        if (surface.GetType() == GeomAbs_BSplineSurface)
        {
          EXPECT_EQ(surface.UDegree(), 1 + seed);
          EXPECT_EQ(surface.VDegree(), 2);
          ++elevated;
        }
      }
      EXPECT_EQ(elevated, whole ? 6 : 1);
      EXPECT_EQ(result.modified.size(), 3 * hashes.size());
      EXPECT_TRUE(result.deleted.empty());
      for (const auto& f : faces)
        EXPECT_EQ(BRepAdaptor_Surface(TopoDS::Face(f)).GetType(), GeomAbs_Plane);
    }
  }
}

TEST(BRepSurfaceExt, RaiseDegreeOnRationalFacesPreservesTheirParametrization)
{
  for (int seed : {1, 2})
  {
    const auto source = rationalPatch(seed);
    const auto face   = BRepBuilderAPI_MakeFace(source, 1.e-7).Face();
    const auto id     = store(session(), face);
    const auto result = raiseSurfaceDegree(session(), id, 0, seed, 1.e-7, {}, failureHashBound);
    const auto s      = occ::down_cast<Geom_BSplineSurface>(
      BRep_Tool::Surface(TopoDS::Face(get(session(), result.resultId))));
    ASSERT_FALSE(s.IsNull());
    EXPECT_EQ(s->UDegree(), source->UDegree());
    EXPECT_EQ(s->VDegree(), source->VDegree() + seed);
    EXPECT_EQ(s->NbUKnots(), source->NbUKnots());
    EXPECT_EQ(s->NbVKnots(), source->NbVKnots());
    checkRational(seed, *s);
  }
}

TEST(BRepSurfaceExt, RefinementRefusesUnrepresentableDegreesAndIncompatibleSupports)
{
  const auto source = rationalPatch(1);
  source->IncreaseDegree(13, 3);
  const auto id = store(session(), BRepBuilderAPI_MakeFace(source, 1.e-7).Face());
  EXPECT_THROW(subdivideSurface(session(), id, SurfaceSubdivision::Double, 1.e-7), Failure);
  EXPECT_THROW(raiseSurfaceDegree(session(), id, 15, 0, 1.e-7, {}, failureHashBound), Failure);
  const auto cylinder = store(session(), BRepPrimAPI_MakeCylinder(2., 4.).Shape());
  EXPECT_THROW(raiseSurfaceDegree(session(), cylinder, 1, 1, 1.e-7, {}, failureHashBound), Failure);
  EXPECT_THROW(raiseFaceDegrees(session(), cylinder, {}, 1, 1, 1.e-7, {}, failureHashBound),
               Failure);
  EXPECT_EQ(source->UDegree(), 13);
}
} // namespace
