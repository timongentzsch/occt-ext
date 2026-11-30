// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepBlendExt_Attach.hxx>
#include <GeomAlgoExt_Bernstein.hxx>
#include <GeomAlgoExt_TranslationSurface.hxx>

namespace BRepExt::blending::detail
{
namespace
{
using Surface      = occ::handle<Geom_BSplineSurface>;
using Coefficients = std::vector<double>;

struct Trace
{
  occ::handle<Geom_BSplineCurve> curve;
  occ::handle<Geom2d_Curve>      onSheet;
};

struct Strip
{
  occ::handle<Geom_SurfaceOfLinearExtrusion> sheet;
  occ::handle<Geom_BSplineCurve>             profile;
  double from, to; // across the profile, from the preceding crossing to the following one
};

// The end of an extruded polynomial section cut by a plane. Its translation
// along the generator is affine in the section's poles. Greville abscissae
// represent its original parameter exactly on the same spline basis.
std::optional<Trace> cutTrace(const Strip&  strip,
                              const gp_Pnt& origin,
                              const gp_Vec& normal,
                              double        from,
                              double        to)
{
  const gp_Vec direction(strip.sheet->Direction());
  const double divisor = direction.Dot(normal);
  if (std::abs(divisor) <= Precision::Angular() * normal.Magnitude())
    return {};
  auto curve = occ::down_cast<Geom_BSplineCurve>(strip.profile->Copy());
  curve->Segment(std::min(from, to), std::max(from, to));
  const int                    degree = curve->Degree();
  const auto                   flat   = curve->KnotSequence();
  NCollection_Array1<gp_Pnt2d> uv(1, curve->NbPoles());
  for (int j = 1; j <= curve->NbPoles(); ++j)
  {
    const auto   p     = curve->Pole(j);
    const double shift = gp_Vec(p, origin).Dot(normal) / divisor;
    curve->SetPole(j, p.Translated(direction * shift));
    double parameter = 0;
    for (int k = 1; k <= degree; ++k)
      parameter += flat(j + k);
    uv(j) = gp_Pnt2d(parameter / degree, shift);
  }
  auto knots = curve->Knots();
  BSplCLib::Reparametrize(0., 1., knots);
  curve->SetKnots(knots);
  occ::handle<Geom2d_BSplineCurve> onSheet =
    new Geom2d_BSplineCurve(uv, knots, curve->Multiplicities(), degree);
  if (from > to)
  {
    curve->Reverse();
    onSheet->Reverse();
  }
  return Trace{curve, onSheet};
}

bool translated(const Geom_BSplineCurve& a, const Geom_BSplineCurve& b, double tolerance)
{
  if (a.Degree() != b.Degree() || a.NbPoles() != b.NbPoles() || a.NbKnots() != b.NbKnots())
    return false;
  for (int i = 1; i <= a.NbKnots(); ++i)
    if (a.Knot(i) != b.Knot(i) || a.Multiplicity(i) != b.Multiplicity(i))
      return false;
  const gp_Vec shift(a.Pole(1), b.Pole(1));
  for (int i = 1; i <= a.NbPoles(); ++i)
    if (a.Pole(i).Translated(shift).Distance(b.Pole(i)) > tolerance)
      return false;
  return true;
}

struct Profile
{
  Coefficients position, height;
};

Profile chartProfile(const Trace& half, const gp_Ax3& frame, const gp_XY& start, const gp_XY& span)
{
  Profile profile;
  for (int j = 1; j <= half.curve->NbPoles(); ++j)
  {
    const gp_Vec p(frame.Location(), half.curve->Pole(j));
    const gp_XY  xy(p.Dot(frame.XDirection()), p.Dot(frame.YDirection()));
    profile.position.push_back((xy - start).Dot(span) / span.SquareModulus());
    profile.height.push_back(p.Dot(frame.Direction()));
  }
  return profile;
}

// Tensor Hermite interpolation on a sector of a rotationally symmetric corner.
// Its two outer sides lie on the extrusions. On either radial seam reflection
// requires F_u = cos(angle) F_v. This gives matching tangent planes and both
// second fundamental forms. At the centre the resulting Hessian is isotropic.
struct SectionData
{
  Coefficients position, height, value, derivative, radialHeight, radialSlope;
};

SectionData hermiteData(const Profile& profile, double slope, double cosine)
{
  const auto& x = profile.position;
  const auto& h = profile.height;
  const int   m = static_cast<int>(x.size()) - 1, degree = 4 * m;
  const auto  twice  = GeomAlgoExt::product(x, m, 0, x, m, 0);
  const auto  fourth = GeomAlgoExt::product(twice, 2 * m, 0, twice, 2 * m, 0);
  const auto  third =
    GeomAlgoExt::elevate(GeomAlgoExt::product(twice, 2 * m, 0, x, m, 0), 3 * m, 0, degree, 0);
  SectionData data{GeomAlgoExt::elevate(x, m, 0, degree, 0),
                   GeomAlgoExt::elevate(h, m, 0, degree, 0),
                   {},
                   {},
                   {},
                   {}};
  for (int i = 0; i <= degree; ++i)
  {
    // These endpoint cardinal functions vanish through order two at the outer rim.
    data.value.push_back(4 * third[i] - 3 * fourth[i]);
    data.derivative.push_back(fourth[i] - third[i]);
    // A quartic radial profile starts with the generator's slope, stays
    // straight through third order at the rim, and ends horizontally.
    data.radialHeight.push_back(slope * (data.position[i] - .25 * fourth[i]) - data.height[i]);
    data.radialSlope.push_back(-cosine * slope * third[i]);
  }
  return data;
}

Surface sector(const gp_Ax3&      frame,
               const gp_XY&       corner,
               const gp_XY&       du,
               const gp_XY&       dv,
               const SectionData& data,
               double             slope,
               double             height,
               double             cosine)
{
  const int                  degree = static_cast<int>(data.position.size()) - 1;
  NCollection_Array2<gp_Pnt> poles(1, degree + 1, 1, degree + 1);
  for (int i = 0; i <= degree; ++i)
    for (int j = 0; j <= degree; ++j)
    {
      const auto xy = corner + du * data.position[i] + dv * data.position[j];
      // Sum the two radial Hermite corrections and subtract their common
      // corner value, first derivatives and mixed derivative once.
      const double z =
        data.height[i] + data.height[j] + data.value[i] * data.radialHeight[j]
        + data.derivative[i] * data.radialSlope[j] + data.radialHeight[i] * data.value[j]
        + data.radialSlope[i] * data.derivative[j]
        - data.value[i] * data.value[j] * (.75 * slope - height)
        + (data.value[i] * data.derivative[j] + data.derivative[i] * data.value[j]) * cosine * slope
        + data.derivative[i] * data.derivative[j] * 3 * cosine * slope;
      poles(i + 1, j + 1) = frame.Location().Translated(gp_Vec(frame.XDirection()) * xy.X()
                                                        + gp_Vec(frame.YDirection()) * xy.Y()
                                                        + gp_Vec(frame.Direction()) * z);
    }
  NCollection_Array1<double> knots(1, 2);
  knots(1) = 0;
  knots(2) = 1;
  NCollection_Array1<int> mult(1, 2);
  mult.Init(degree + 1);
  return new Geom_BSplineSurface(poles, knots, knots, mult, mult, degree, degree);
}
} // namespace

void Attach::curvatureCorner(const Corner& at, size_t c)
{
  const int    count  = static_cast<int>(at.ends.size());
  const auto&  rail   = pieces[at.ends[0].first].rail;
  const double within = rail.resolved(limit::together);
  const auto   refuse = [&](const char* reason) {
    fail(op, unsupported_geometry, reason, {rail.edge});
  };
  std::vector<TopoDS_Vertex> crossings;
  std::vector<gp_Pnt>        points;
  gp_XYZ                     centroid(0, 0, 0);
  for (int i = 0; i < count; ++i)
  {
    crossings.push_back(contactsCross(at, i, (i + 1) % count).first);
    points.push_back(BRep_Tool::Pnt(crossings.back()));
    centroid += points.back().XYZ() / count;
  }
  const gp_Pnt center(centroid);
  const gp_Vec normal = gp_Vec(points[0], points[1]).Crossed(gp_Vec(points[0], points.back()));
  if (normal.Magnitude() <= within * within || center.Distance(points[0]) <= within)
    refuse("the contact crossings do not enclose a corner");
  const gp_Ax3        frame(center, normal, gp_Vec(center, points[0]));
  const gp_Vec        axis(frame.Direction());
  std::vector<Strip>  strips;
  std::vector<gp_Vec> outward;
  for (int i = 0; i < count; ++i)
  {
    const auto [k, end] = at.ends[i];
    const auto& p       = pieces[k];
    const auto  sheet   = occ::down_cast<Geom_SurfaceOfLinearExtrusion>(p.sheet.surface);
    if (!sheet || !p.sheet.swapped
        || BRepAdaptor_Surface(p.rail.s[0].face).GetType() != GeomAbs_Plane
        || BRepAdaptor_Surface(p.rail.s[1].face).GetType() != GeomAbs_Plane)
      refuse("the multi-sided G2 corner requires extruded sections between planar supports");
    const auto profile = occ::down_cast<Geom_BSplineCurve>(sheet->BasisCurve());
    if (!profile || profile->IsRational() || profile->IsPeriodic())
      refuse("the multi-sided G2 corner requires polynomial sections");
    const int prev = (i + count - 1) % count;
    const int side = contactEnd(k, 0, end).vertex.IsSame(crossings[prev]) ? 0 : 1;
    if (!contactEnd(k, side, end).vertex.IsSame(crossings[prev])
        || !contactEnd(k, 1 - side, end).vertex.IsSame(crossings[i])
        || std::abs(gp_Vec(center, points[i]).Dot(axis)) > within)
      refuse("the G2 contact crossings do not form a planar ring");
    const auto foot = p.fitted.contact[1 - side]->Value(contactEnd(k, 1 - side, end).parameter);
    Jet        jet;
    if (!jetAt(p.rail.s[1 - side], foot.X(), foot.Y(), jet))
      refuse("a G2 corner contact has no support normal");
    outward.push_back(jet.n);
    strips.push_back({sheet, profile, p.sheet.across[side], p.sheet.across[1 - side]});
  }
  if (count == 4)
  {
    // Build one common tensor surface when both pairs of opposite full
    // sections translate. The common-basis pole test bounds the whole trace.
    const int            start[] = {0, 0, 1, 3}, stop[] = {3, 1, 2, 2};
    std::array<Trace, 4> traces;
    for (int i = 0; i < 4; ++i)
    {
      const auto& s       = strips[i];
      const bool  forward = start[i] == (i + 3) % 4;
      const auto  section = cutTrace(s,
                                    points[start[i]],
                                    gp_Vec(points[start[i]], points[stop[i]]).Crossed(axis),
                                    forward ? s.from : s.to,
                                    forward ? s.to : s.from);
      if (!section || section->curve->StartPoint().Distance(points[start[i]]) > within
          || section->curve->EndPoint().Distance(points[stop[i]]) > within)
        refuse("a four-sided G2 section misses its contact crossings");
      traces[i] = *section;
    }
    if (!translated(*traces[0].curve, *traces[2].curve, within)
        || !translated(*traces[1].curve, *traces[3].curve, within))
      refuse("opposite G2 corner sections do not translate");
    const occ::handle<Geom_Surface> cap =
      GeomAlgoExt::translationSurface(*traces[0].curve, *traces[1].curve, points[0]);
    const gp_Pnt2d a[] = {{0, 0}, {0, 0}, {0, 1}, {1, 0}}, b[] = {{1, 0}, {0, 1}, {1, 1}, {1, 1}};
    std::array<TopoDS_Edge, 4> edges;
    for (int i = 0; i < 4; ++i)
    {
      const auto [k, end] = at.ends[i];
      edges[i] = section[k][end] = edgeBetween(traces[i].curve,
                                               crossings[start[i]],
                                               0,
                                               crossings[stop[i]],
                                               1,
                                               {OnSurface{traces[i].onSheet, strips[i].sheet, {}},
                                                OnSurface{segment2d(a[i], b[i]), cap, {}}},
                                               tolerance);
    }
    BRepBuilderAPI_MakeWire wire;
    wire.Add(edges[0]);
    wire.Add(edges[3]);
    wire.Add(TopoDS::Edge(edges[2].Reversed()));
    wire.Add(TopoDS::Edge(edges[1].Reversed()));
    if (!wire.IsDone())
      refuse("the four G2 sections do not close");
    BRepBuilderAPI_MakeFace face(cap, wire.Wire(), true);
    if (!face.IsDone())
      refuse("the four G2 sections do not bound a face");
    patches[c] = face.Face();
    gp_Pnt p;
    gp_Vec du, dv;
    cap->D1(0, 0, p, du, dv);
    if (du.Crossed(dv).Dot(outward[0]) < 0)
      patches[c].Reverse();
    return;
  }

  // The higher-valence construction uses the reflection symmetry of a regular
  // fan. Its projected sectors are parallelograms formed by neighbouring rails.
  const auto project = [&](const gp_Pnt& p) {
    const gp_Vec v(center, p);
    return gp_XY(v.Dot(frame.XDirection()), v.Dot(frame.YDirection()));
  };
  const double       radius = center.Distance(points[0]), cosine = std::cos(2 * M_PI / count);
  std::vector<gp_XY> corner, radial(count), mid(count);
  for (const auto& point : points)
    corner.push_back(project(point));
  for (int i = 0; i < count; ++i)
  {
    const int prev = (i + count - 1) % count;
    if (std::abs(corner[i].Modulus() - radius) > within
        || std::abs(corner[i].Dot(corner[prev]) - radius * radius * cosine) > within * radius)
      refuse("the higher-valence G2 corner requires a regular fan");
    radial[i] = (corner[i] + corner[prev]).Normalized();
  }
  for (int i = 0; i < count; ++i)
  {
    const int next = (i + 1) % count;
    mid[i] = radial[i] * (corner[i].Crossed(radial[next]) / radial[i].Crossed(radial[next]));
  }
  std::vector<std::array<Trace, 2>> halves(count);
  std::vector<TopoDS_Vertex>        midpoints(count);
  Profile                           common;
  double                            slope = 0, height = 0;
  const int                         degree = strips[0].profile->Degree();
  for (int i = 0; i < count; ++i)
  {
    const auto&  s = strips[i];
    const gp_Vec generator(s.sheet->Direction());
    const gp_XY  projected(generator.Dot(frame.XDirection()), generator.Dot(frame.YDirection()));
    if (projected.Modulus() <= Precision::Angular()
        || std::abs(projected.Normalized().Crossed(radial[i])) * radius > within)
      refuse("the G2 sheet generators do not follow the radial seams");
    for (int h = 0; h < 2; ++h)
    {
      const int  j    = (i + count - 1 + h) % count;
      const auto span = mid[i] - corner[j];
      const auto chord =
        gp_Vec(frame.XDirection()) * span.X() + gp_Vec(frame.YDirection()) * span.Y();
      const auto trace =
        cutTrace(s, points[j], chord.Crossed(axis), h == 0 ? s.from : s.to, (s.from + s.to) * .5);
      if (!trace || trace->curve->Degree() != degree || trace->curve->NbPoles() != degree + 1
          || 4 * degree > Geom_BSplineSurface::MaxDegree()
          || trace->curve->StartPoint().Distance(points[j]) > within
          || (project(trace->curve->EndPoint()) - mid[i]).Modulus() > within)
        refuse("the G2 section is not a pair of symmetric polynomial arcs");
      // Bernstein differences bound the entire two projected graphs. A strictly
      // increasing abscissa also certifies that the sector never folds in its chart.
      const auto profile = chartProfile(*trace, frame, corner[j], span);
      if (common.position.empty())
        common = profile;
      for (int k = 0; k <= degree; ++k)
        if ((k && profile.position[k] <= profile.position[k - 1])
            || std::abs(profile.position[k] - common.position[k]) * span.Modulus() > within
            || std::abs(profile.height[k] - common.height[k]) > within)
          refuse("the G2 corner sections do not share a regular reflected profile");
      halves[i][h] = *trace;
      const auto m = trace->curve->EndPoint();
      if (h == 0)
        midpoints[i] = footAt(m, rail.scale);
      else if (m.Distance(BRep_Tool::Pnt(midpoints[i])) > within)
        refuse("the G2 section halves miss their common point");
      const gp_Vec tangent(trace->curve->Pole(1), trace->curve->Pole(2));
      const double speed = tangent.Dot(chord) / chord.SquareMagnitude();
      if (speed <= Precision::PConfusion())
        refuse("a G2 section turns back at its contact");
      const double rise = tangent.Dot(axis) / speed, endHeight = gp_Vec(center, m).Dot(axis);
      if (i == 0 && h == 0)
      {
        slope  = rise;
        height = endHeight;
      }
      else if (std::abs(rise - slope) > within || std::abs(endHeight - height) > within)
        refuse("the G2 section halves have different heights or slopes");
    }
  }
  const auto           top  = footAt(center.Translated(axis * (height + .75 * slope)), rail.scale);
  const auto           data = hermiteData(common, slope, cosine);
  std::vector<Surface> surfaces(count);
  for (int i = 0; i < count; ++i)
  {
    const int next = (i + 1) % count;
    surfaces[i]    = sector(frame,
                         corner[i],
                         mid[next] - corner[i],
                         mid[i] - corner[i],
                         data,
                         slope,
                         height,
                         cosine);
  }
  std::vector<std::array<TopoDS_Edge, 2>> ends(count);
  std::vector<TopoDS_Edge>                inner(count);
  for (int i = 0; i < count; ++i)
  {
    const int prev = (i + count - 1) % count;
    for (int h = 0; h < 2; ++h)
    {
      const auto& trace = halves[i][h];
      const auto  param = segment2d(gp_Pnt2d(0, 0), h == 0 ? gp_Pnt2d(1, 0) : gp_Pnt2d(0, 1));
      ends[i][h]        = edgeBetween(trace.curve,
                               h == 0 ? crossings[prev] : crossings[i],
                               0,
                               midpoints[i],
                               1,
                                      {OnSurface{param, surfaces[h == 0 ? prev : i], {}},
                                       OnSurface{trace.onSheet, strips[i].sheet, {}}},
                               tolerance);
    }
    inner[i] = edgeBetween(surfaces[prev]->UIso(1),
                           midpoints[i],
                           0,
                           top,
                           1,
                           {OnSurface{segment2d({1, 0}, {1, 1}), surfaces[prev], {}},
                            OnSurface{segment2d({0, 1}, {1, 1}), surfaces[i], {}}},
                           tolerance);
  }
  finishCornerParts(at, c, crossings, surfaces, ends, inner, outward);
}
} // namespace BRepExt::blending::detail
