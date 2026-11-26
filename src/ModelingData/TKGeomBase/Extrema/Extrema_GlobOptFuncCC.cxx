// Created on: 2014-01-20
// Created by: Alexaner Malyshev
// Copyright (c) 2014-2014 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.
//
// Alternatively, this file may be used under the terms of Open CASCADE
// commercial license or contractual agreement

#include <Extrema_GlobOptFuncCC.hxx>

#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>
#include <math_Vector.hxx>

namespace
{
template <class Curve>
bool inRange(const Curve& a, const Curve& b, const math_Vector& x)
{
  return x(1) >= a.FirstParameter() && x(1) <= a.LastParameter() && x(2) >= b.FirstParameter()
         && x(2) <= b.LastParameter();
}

template <class Curve>
bool value(const Curve& a, const Curve& b, const math_Vector& x, double& f)
{
  if (!inRange(a, b, x))
    return false;
  f = b.Value(x(2)).Distance(a.Value(x(1)));
  return true;
}

//! Each gradient component is the signed projection of its curve tangent onto the
//! separation direction. At a zero-distance minimum choose the zero subgradient.
template <class Jet>
auto gradient(const Jet& a, const Jet& b, double& f, math_Vector& g)
{
  using Vector = decltype(a.D1);
  Vector n(b.Point, a.Point);
  f = n.Magnitude();
  if (f > gp::Resolution())
    n.Divide(f);
  else
    n = Vector();
  g(1) = n.Dot(a.D1);
  g(2) = -n.Dot(b.D1);
  return n;
}

template <class Curve>
bool firstDerivatives(const Curve&       a,
                      const Curve&       b,
                      const math_Vector& x,
                      double&            f,
                      math_Vector&       g)
{
  if (!inRange(a, b, x))
    return false;
  gradient(a.EvalD1(x(1)), b.EvalD1(x(2)), f, g);
  return true;
}

template <class Curve>
bool secondDerivatives(const Curve&       a,
                       const Curve&       b,
                       const math_Vector& x,
                       double&            f,
                       math_Vector&       g,
                       math_Matrix&       h)
{
  if (!inRange(a, b, x))
    return false;
  const auto p = a.EvalD2(x(1)), q = b.EvalD2(x(2));
  const auto n = gradient(p, q, f, g);
  // At coincidence the Euclidean norm has no Hessian.
  if (f <= gp::Resolution())
    return false;
  // Tangents transverse to the separation give the derivative of its direction.
  const auto u = p.D1 - n * g(1), v = q.D1 + n * g(2);
  h(1, 1) = u.SquareMagnitude() / f + n.Dot(p.D2);
  h(1, 2) = h(2, 1) = -u.Dot(v) / f;
  h(2, 2)           = v.SquareMagnitude() / f - n.Dot(q.D2);
  return true;
}
} // namespace

// C0

//=================================================================================================

Extrema_GlobOptFuncCCC0::Extrema_GlobOptFuncCCC0(const Adaptor3d_Curve& C1,
                                                 const Adaptor3d_Curve& C2)
    : myC1_3d(&C1),
      myC2_3d(&C2),
      myC1_2d(nullptr),
      myC2_2d(nullptr)
{
  myType = 1;
}

//=================================================================================================

Extrema_GlobOptFuncCCC0::Extrema_GlobOptFuncCCC0(const Adaptor2d_Curve2d& C1,
                                                 const Adaptor2d_Curve2d& C2)
    : myC1_3d(nullptr),
      myC2_3d(nullptr),
      myC1_2d(&C1),
      myC2_2d(&C2)
{
  myType = 2;
}

//=================================================================================================

int Extrema_GlobOptFuncCCC0::NbVariables() const
{
  return 2;
}

//=================================================================================================

bool Extrema_GlobOptFuncCCC0::Value(const math_Vector& X, double& F)
{
  if (myType == 1)
  {
    return value(*myC1_3d, *myC2_3d, X, F);
  }
  else
  {
    return value(*myC1_2d, *myC2_2d, X, F);
  }
}

// C1

//=================================================================================================

Extrema_GlobOptFuncCCC1::Extrema_GlobOptFuncCCC1(const Adaptor3d_Curve& C1,
                                                 const Adaptor3d_Curve& C2)
    : myC1_3d(&C1),
      myC2_3d(&C2),
      myC1_2d(nullptr),
      myC2_2d(nullptr)
{
  myType = 1;
}

//=================================================================================================

Extrema_GlobOptFuncCCC1::Extrema_GlobOptFuncCCC1(const Adaptor2d_Curve2d& C1,
                                                 const Adaptor2d_Curve2d& C2)
    : myC1_3d(nullptr),
      myC2_3d(nullptr),
      myC1_2d(&C1),
      myC2_2d(&C2)
{
  myType = 2;
}

//=================================================================================================

int Extrema_GlobOptFuncCCC1::NbVariables() const
{
  return 2;
}

//=================================================================================================

bool Extrema_GlobOptFuncCCC1::Value(const math_Vector& X, double& F)
{
  if (myType == 1)
  {
    return value(*myC1_3d, *myC2_3d, X, F);
  }
  else
  {
    return value(*myC1_2d, *myC2_2d, X, F);
  }
}

//=================================================================================================

bool Extrema_GlobOptFuncCCC1::Gradient(const math_Vector& X, math_Vector& G)
{
  double f;
  return Values(X, f, G);
}

bool Extrema_GlobOptFuncCCC1::Values(const math_Vector& X, double& F, math_Vector& G)
{
  return myType == 1 ? firstDerivatives(*myC1_3d, *myC2_3d, X, F, G)
                     : firstDerivatives(*myC1_2d, *myC2_2d, X, F, G);
}

// C2

//=================================================================================================

Extrema_GlobOptFuncCCC2::Extrema_GlobOptFuncCCC2(const Adaptor3d_Curve& C1,
                                                 const Adaptor3d_Curve& C2)
    : myC1_3d(&C1),
      myC2_3d(&C2),
      myC1_2d(nullptr),
      myC2_2d(nullptr)
{
  myType = 1;
}

//=================================================================================================

Extrema_GlobOptFuncCCC2::Extrema_GlobOptFuncCCC2(const Adaptor2d_Curve2d& C1,
                                                 const Adaptor2d_Curve2d& C2)
    : myC1_3d(nullptr),
      myC2_3d(nullptr),
      myC1_2d(&C1),
      myC2_2d(&C2)
{
  myType = 2;
}

//=================================================================================================

int Extrema_GlobOptFuncCCC2::NbVariables() const
{
  return 2;
}

//=================================================================================================

bool Extrema_GlobOptFuncCCC2::Value(const math_Vector& X, double& F)
{
  if (myType == 1)
  {
    return value(*myC1_3d, *myC2_3d, X, F);
  }
  else
  {
    return value(*myC1_2d, *myC2_2d, X, F);
  }
}

//=================================================================================================

bool Extrema_GlobOptFuncCCC2::Gradient(const math_Vector& X, math_Vector& G)
{
  double f;
  return Values(X, f, G);
}

bool Extrema_GlobOptFuncCCC2::Values(const math_Vector& X, double& F, math_Vector& G)
{
  return myType == 1 ? firstDerivatives(*myC1_3d, *myC2_3d, X, F, G)
                     : firstDerivatives(*myC1_2d, *myC2_2d, X, F, G);
}

bool Extrema_GlobOptFuncCCC2::Values(const math_Vector& X,
                                     double&            F,
                                     math_Vector&       G,
                                     math_Matrix&       H)
{
  return myType == 1 ? secondDerivatives(*myC1_3d, *myC2_3d, X, F, G, H)
                     : secondDerivatives(*myC1_2d, *myC2_2d, X, F, G, H);
}
