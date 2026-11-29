// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepExtTest_Support.hxx"
#include <BRepSurfaceExt_DeformUvn.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRep_Tool.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <gtest/gtest.h>

namespace
{
using namespace BRepExt;
using namespace BRepExtTest;

TEST(BRepSurfaceExt_ReviewFixes, DeformUsesTrimmedSplineTarget)
{
  NCollection_Array2<gp_Pnt> poles(1, 2, 1, 2);
  poles(1, 1) = gp_Pnt(0, 0, 1);
  poles(1, 2) = gp_Pnt(0, 4, -1);
  poles(2, 1) = gp_Pnt(6, 0, -1);
  poles(2, 2) = gp_Pnt(6, 4, 1);
  NCollection_Array1<double> knots(1, 2);
  knots(1) = 0;
  knots(2) = 1;
  NCollection_Array1<int> mults(1, 2);
  mults.Init(2);
  Handle(Geom_BSplineSurface) basis = new Geom_BSplineSurface(poles, knots, knots, mults, mults, 1, 1);
  Handle(Geom_RectangularTrimmedSurface) trim =
    new Geom_RectangularTrimmedSurface(basis, .1, .7, .2, .9);
  const auto target = BRepBuilderAPI_MakeFace(trim, 1e-7).Face();
  ASSERT_TRUE(BRep_Tool::Surface(target)->IsKind(STANDARD_TYPE(Geom_RectangularTrimmedSurface)));
  const auto flat = store(session(), BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()), 0, 1, 0, 1).Face());
  const auto result = deformBodyWithSupports(session(), flat, flat, store(session(), target),
                                              {}, 1e-5, {}, failureHashBound);
  const BRepAdaptor_Surface out(TopoDS::Face(get(session(), result.evolution.resultId)));
  for (double u : {0., .37, 1.})
    for (double v : {0., .63, 1.})
      EXPECT_LT(out.Value(u, v).Distance(basis->Value(.1 + .6 * u, .2 + .7 * v)), 1e-5);
}
} // namespace
