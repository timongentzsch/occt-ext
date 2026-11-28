// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Operations.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRep_Tool.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_Plane.hxx>
#include <gtest/gtest.h>

using namespace BRepExtTest;

namespace
{
struct Faces
{
  int count = 0, planes = 0;
};

Faces facesOf(const TopoDS_Shape& shape)
{
  Faces found;
  for (TopExp_Explorer it(shape, TopAbs_FACE); it.More(); it.Next(), ++found.count)
    if (BRep_Tool::Surface(TopoDS::Face(it.Current()))->IsKind(STANDARD_TYPE(Geom_Plane)))
      ++found.planes;
  return found;
}

const TopoDS_Shape& loft(const std::vector<BRepExt::LoftRange>& sections,
                         bool                                   simplify,
                         bool                                   solid = false)
{
  BRepExt::LoftOptions options;
  options.simplify = simplify;
  options.solid    = solid;
  return BRepExt::get(session(),
                      BRepExt::skinSections(session(), sections, options, 1e-6).resultId);
}
} // namespace

TEST(BRepSkinExt, SimplifiedLoftsTurnFlatFacesIntoTrimmedPlanes)
{
  for (const double size : {1., 7.})
  {
    // A plane neither along nor square to an axis.
    const gp_Ax3 frame(gp_Pnt(size, -2 * size, 3 * size), gp_Dir(1, 2, 2), gp_Dir(2, 1, -2));
    const auto   at = [&](double x, double y, double z = 0) {
      return gp_Pnt(frame.Location().XYZ()
                    + size
                        * (x * frame.XDirection().XYZ() + y * frame.YDirection().XYZ()
                           + z * frame.Direction().XYZ()));
    };

    // Three arcs of parabolas over the same ten units: the outer two bound an area of 100.
    const auto curved = [&](double lift) {
      std::vector<BRepExt::LoftRange> sections;
      for (int i = 0; i < 3; ++i)
      {
        NCollection_Array1<gp_Pnt> poles(1, 3);
        poles(1) = at(0, 6 * i);
        poles(2) = at(5, 6 * i + 4 - 3 * i, i == 1 ? lift : 0);
        poles(3) = at(10, 6 * i);
        sections.push_back(
          {BRepExt::store(session(), BRepBuilderAPI_MakeEdge(new Geom_BezierCurve(poles)).Edge())});
      }
      return sections;
    };
    const auto& spline = loft(curved(0), false);
    const auto& plane  = loft(curved(0), true);
    EXPECT_EQ(facesOf(spline).planes, 0);
    EXPECT_EQ(facesOf(plane).count, 1);
    EXPECT_EQ(facesOf(plane).planes, 1);
    EXPECT_TRUE(BRepCheck_Analyzer(plane).IsValid());
    EXPECT_NEAR(area(spline), 100 * size * size, 1e-6 * size * size);
    EXPECT_NEAR(area(plane), 100 * size * size, 1e-6 * size * size);
    // The plane faces the way the spline surface did.
    const auto normal = [](const TopoDS_Shape& shape) {
      const auto          face = TopoDS::Face(TopExp_Explorer(shape, TopAbs_FACE).Current());
      BRepAdaptor_Surface surface(face);
      BRepLProp_SLProps   props(surface,
                                (surface.FirstUParameter() + surface.LastUParameter()) / 2,
                                (surface.FirstVParameter() + surface.LastVParameter()) / 2,
                                1,
                                1e-9);
      return face.Orientation() == TopAbs_REVERSED ? props.Normal().Reversed() : props.Normal();
    };
    EXPECT_GT(normal(plane).Dot(normal(spline)), 1 - 1e-9);

    // A section lifted out of the plane leaves a curved face, which stays as built.
    const auto& bent = loft(curved(2), true);
    EXPECT_EQ(facesOf(bent).count, 1);
    EXPECT_EQ(facesOf(bent).planes, 0);
    EXPECT_NEAR(area(bent), area(loft(curved(2), false)), 1e-9 * size * size);

    // Two polylines in one plane: three flat quadrilaterals merge into one face.
    const auto polyline = [&](double y, double bend) {
      return BRepExt::LoftRange{BRepExt::store(
        session(),
        BRepBuilderAPI_MakePolygon(at(0, y), at(3, y + bend), at(7, y + bend), at(10, y)).Wire())};
    };
    const std::vector<BRepExt::LoftRange> flat{polyline(0, 2), polyline(8, 1)};
    const auto&                           merged = loft(flat, true);
    EXPECT_EQ(facesOf(loft(flat, false)).count, 3);
    EXPECT_EQ(facesOf(merged).count, 1);
    EXPECT_EQ(facesOf(merged).planes, 1);
    EXPECT_TRUE(BRepCheck_Analyzer(merged).IsValid());
    // 10 x 8, less the lower trapezium of height 2, plus the upper one of height 1.
    EXPECT_NEAR(area(merged), (80 - 14 + 7) * size * size, 1e-7 * size * size);

    // A frustum between two rectangles keeps its six faces, all planes, and its volume.
    const auto rectangle = [&](double scale, double z) {
      return BRepExt::LoftRange{
        BRepExt::store(session(),
                       BRepBuilderAPI_MakePolygon(at(0, 0, z),
                                                  at(4 * scale, 0, z),
                                                  at(4 * scale, 3 * scale, z),
                                                  at(0, 3 * scale, z),
                                                  true)
                         .Wire())};
    };
    const auto& frustum = loft({rectangle(1, 0), rectangle(.5, 6)}, true, true);
    EXPECT_EQ(frustum.ShapeType(), TopAbs_SOLID);
    EXPECT_EQ(facesOf(frustum).count, 6);
    EXPECT_EQ(facesOf(frustum).planes, 6);
    EXPECT_NEAR(volume(frustum),
                12 * 6 * (1 + .5 + .25) / 3 * size * size * size,
                1e-6 * size * size * size);
  }
}
