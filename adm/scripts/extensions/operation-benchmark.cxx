// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

// Whole-operation comparison of TKAlgoExt against the closest stock OCCT facility, on inputs
// with analytic references or geometric checks. CPU time is std::clock() (process CPU), one warm-up and ten
// measured runs per row. Build and run with adm/scripts/extensions/operation-benchmark.sh.
//
// Rows (each stock call is made with the same input as the extension call):
//   fillet  a plate with one through hole, the hole's top edge rounded: BRepFilletAPI_MakeFillet
//           against filletRange. Quality: the volume removed has the closed form
//           given by Pappus's theorem, see removedByHoleFillet.
//   patch   four cubic Bezier sides of one analytic surface: BRepFill_Filling (G0 on the sides)
//           against patch. Quality: the largest distance of the result from the analytic surface
//           and from the sides, sampled on 33 x 33 and 129 points.
//   hollow  a box with one rounded edge, hollowed to a wall t: BRepOffsetAPI_MakeThickSolid
//           against hollow. Quality: validity (BRepCheck_Analyzer) and the closed-form volume.
//   ball    for the rounds and junctions that have no closed form: how far a result is from the
//           exact rolling-ball blend, see ballDefect.
//   offset  a rectangle's outline moved outwards by d with arcs at the corners:
//           BRepOffsetAPI_MakeOffset against offsetCurve. Quality: the length P + 2 pi d.
//   skin    a solid through sections: BRepOffsetAPI_ThruSections against skinThrough. Quality:
//           validity, the closed-form volume of ruled stacks of frusta, the half-width of the
//           result (a smooth skin may overshoot the sections but not by a factor) and how far the
//           sections lie from the result.
//   construction   v0.2.0 solid operations, checked against sections and analytic volumes.

#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepAlgoExt_Properties.hxx>
#include <BRepBlendExt_Request.hxx>
#include <BRepBndLib.hxx>
#include <Bnd_Box.hxx>
#include <BRepPatchExt_Side.hxx>
#include <GeomAlgoExt_Failure.hxx>

#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFill_Filling.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <BRepLib.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepOffsetAPI_DraftAngle.hxx>
#include <BRepOffsetAPI_MakePipe.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Elips.hxx>
#include <gp_Pln.hxx>
#include <BRepOffsetAPI_MakeOffset.hxx>
#include <BRepOffsetAPI_MakeThickSolid.hxx>
#include <BRepOffsetAPI_ThruSections.hxx>
#include <Geom_Circle.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>
#include <Geom_BezierCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <GeomConvert.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepLProp_SLProps.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <TopoDS_Compound.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <gp_Pnt2d.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <NCollection_List.hxx>
#include <GeomLib.hxx>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <deque>
#include <functional>
#include <limits>
#include <string>
#include <typeinfo>
#include <vector>

// Appending a result must preserve the references held by the operation.
namespace
{
std::deque<TopoDS_Shape> shapes;
alignas(8) char token[8];

OcctKernel& session()
{
  return *reinterpret_cast<OcctKernel*>(token);
}
} // namespace

namespace BRepExt
{
uint32_t store(OcctKernel&, const TopoDS_Shape& shape)
{
  shapes.push_back(shape);
  return static_cast<uint32_t>(shapes.size());
}

const TopoDS_Shape& get(const OcctKernel&, uint32_t id)
{
  if (id == 0 || id > shapes.size())
    fail("shape", invalid_input, "Invalid shape reference");
  return shapes[id - 1];
}

void release(OcctKernel&, uint32_t) {}

double booleanNow()
{
  return 1000. * std::clock() / CLOCKS_PER_SEC;
}

bool booleanTimingEnabled()
{
  return false;
}

void booleanPhase(const char*, double) {}

} // namespace BRepExt

namespace
{

// Checking a result (validity, volume, length) is not part of the operation: those functions stop
// the clock for as long as they run.
std::clock_t pausedTicks = 0;

struct Pause
{
  std::clock_t begin = std::clock();

  ~Pause() { pausedTicks += std::clock() - begin; }
};

struct Stats
{
  double      median = 0, low = 0, high = 0;
  int         ok = 0, runs = 0;
  std::string refusal; // the last refusal's text, for a row with no success
};

// Run `work` once to warm up and ten times for the statistics; `work` returns false on a refusal.
Stats measure(const std::function<bool()>& work, const std::function<void()>& prepare = {})
{
  Stats               s;
  std::vector<double> times;
  for (int i = 0; i < 11; ++i)
  {
    if (prepare)
      prepare();
    const std::clock_t begin = std::clock();
    pausedTicks              = 0;
    bool ok                  = false;
    try
    {
      ok = work();
    }
    catch (const Standard_Failure& e)
    {
      ok        = false;
      s.refusal = std::string(typeid(e).name()) + ": " + e.what();
    }
    catch (const std::exception& e)
    {
      ok        = false;
      s.refusal = std::string("std::exception: ") + e.what();
    }
    catch (...)
    {
      ok        = false;
      s.refusal = "an exception of unknown type";
    }
    const double ms = 1000. * (std::clock() - begin - pausedTicks) / CLOCKS_PER_SEC;
    if (i == 0)
      continue;
    ++s.runs;
    if (ok)
    {
      ++s.ok;
      times.push_back(ms);
    }
  }
  if (!times.empty())
  {
    std::sort(times.begin(), times.end());
    s.low    = times.front();
    s.high   = times.back();
    s.median = 0.5 * (times[(times.size() - 1) / 2] + times[times.size() / 2]);
  }
  return s;
}

// How far the blend faces of `result` are from the exact rolling-ball blend of radius r on `input`,
// measured without either implementation's help. A face of the ideal blend is touched by a ball of
// radius r that lies on one side of it and touches the input; so for a point P of the blend with
// unit normal N the centre C = P -/+ rN is at distance exactly r from the input, whatever the
// construction. The defect is dist(C, input) - r: zero for the exact blend, positive where the
// surface lies inside the ideal one (more material removed), negative where it lies outside. Faces
// lying on the input are not blends and are skipped; each blend face takes the side of the normal
// that gives it the smaller mean square. `rolls` is false where the ball cannot roll: a centre
// inside a face the blend runs out onto would cut it. 24 x 24 interior samples per face. Distances
// are taken to the faces of the input: a solid would be a volume to BRepExtrema_DistShapeShape and
// every centre inside it at 0.
struct Defect
{
  double worst = 0, rms = 0;
  int    samples = 0;
};

Defect ballDefect(
  const TopoDS_Shape&                       result,
  const TopoDS_Shape&                       input,
  double                                    r,
  const std::function<bool(const gp_Pnt&)>& rolls = [](const gp_Pnt&) { return true; })
{
  Pause           pause;
  Defect          out;
  double          sum = 0;
  constexpr int   N   = 24;
  TopoDS_Compound skin;
  BRep_Builder    builder;
  builder.MakeCompound(skin);
  for (TopExp_Explorer f(input, TopAbs_FACE); f.More(); f.Next())
    builder.Add(skin, f.Current());
  for (TopExp_Explorer f(result, TopAbs_FACE); f.More(); f.Next())
  {
    const TopoDS_Face face = TopoDS::Face(f.Current());
    double            u0, u1, v0, v1;
    BRepTools::UVBounds(face, u0, u1, v0, v1);
    const BRepAdaptor_Surface              surface(face);
    std::vector<std::pair<gp_Pnt, gp_Dir>> samples;
    for (int i = 1; i < N; ++i)
      for (int j = 1; j < N; ++j)
      {
        const double u = u0 + (u1 - u0) * i / N, v = v0 + (v1 - v0) * j / N;
        if (BRepClass_FaceClassifier(face, gp_Pnt2d(u, v), 1e-7).State() != TopAbs_IN)
          continue;
        BRepLProp_SLProps props(surface, u, v, 1, 1e-9);
        if (!props.IsNormalDefined())
          continue;
        gp_Dir normal = props.Normal();
        if (face.Orientation() == TopAbs_REVERSED)
          normal.Reverse();
        samples.emplace_back(surface.Value(u, v), normal);
      }
    bool onInput = true;
    for (size_t k = 0; k < samples.size() && onInput; k += 7)
    {
      const BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(samples[k].first).Vertex(),
                                         skin);
      onInput = d.IsDone() && d.Value() <= 1e-6;
    }
    if (samples.empty() || onInput)
      continue;
    double bestSum = 0, bestWorst = 0;
    int    bestCount = 0;
    for (const double side : {-1., 1.})
    {
      double faceSum = 0, faceWorst = 0;
      int    count = 0;
      for (const auto& [point, normal] : samples)
      {
        const gp_Pnt centre = point.Translated(gp_Vec(normal) * (side * r));
        if (!rolls(centre))
          continue;
        const BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(centre).Vertex(), skin);
        if (!d.IsDone())
          continue;
        const double defect = d.Value() - r;
        faceSum += defect * defect;
        ++count;
        if (std::abs(defect) > std::abs(faceWorst))
          faceWorst = defect;
      }
      if (count && (bestCount == 0 || faceSum / count < bestSum / bestCount))
      {
        bestSum   = faceSum;
        bestWorst = faceWorst;
        bestCount = count;
      }
    }
    sum += bestSum;
    out.samples += bestCount;
    if (std::abs(bestWorst) > std::abs(out.worst))
      out.worst = bestWorst;
  }
  if (out.samples)
    out.rms = std::sqrt(sum / out.samples);
  return out;
}

// The volume by adaptive Gauss-Kronrod integration to a relative accuracy of 1e-8. The default
// BRepGProp::VolumeProperties uses a fixed rule, which is off by about 1e-5 of the volume on spline
// blend faces and would be mistaken for a difference between two implementations.
double volume(const TopoDS_Shape& shape)
{
  Pause        pause;
  GProp_GProps props;
  BRepGProp::VolumePropertiesGK(shape, props, 1e-8, false, true);
  return props.Mass();
}

double length(const TopoDS_Shape& shape)
{
  Pause        pause;
  GProp_GProps props;
  BRepGProp::LinearProperties(shape, props);
  return props.Mass();
}

bool valid(const TopoDS_Shape& shape)
{
  Pause pause;
  return !shape.IsNull() && BRepCheck_Analyzer(shape).IsValid();
}

// The check that every call of the extension makes on its own result, left on the clock: a call
// that must return only valid bodies pays for it. It looks only at what the operation made (the
// faces that `earlier`, the input, does not hold, then each solid and shell whole); stock gets the
// same.
bool validTimed(const TopoDS_Shape& shape, const TopoDS_Shape& earlier)
{
  return !shape.IsNull() && BRepExt::invalidity(shape, earlier).empty();
}

void row(const char*  operation,
         const char*  input,
         const char*  who,
         const Stats& s,
         const char*  quality)
{
  const std::string refused = "REFUSED: " + s.refusal;
  if (s.ok == 0)
    quality = refused.c_str();
  std::printf("%-8s | %-34s | %-9s | %2d/%2d | %9.4f [%9.4f, %9.4f] | %s\n",
              operation,
              input,
              who,
              s.ok,
              s.runs,
              s.median,
              s.low,
              s.high,
              quality);
}

// ---- fillet ---------------------------------------------------------------------------------
// A plate 100 x 80 x 2 with a through hole of radius 1 about its centre; the hole's top edge is
// rounded by r. In the half-plane (rho, z) about the hole axis the rounding removes the square
// [1, 1 + r] x [2 - r, 2] minus the quarter disc of radius r centred at (1 + r, 2 - r). Its area
// is r^2 (1 - pi/4); the square has centroid rho = 1 + r/2 and the quarter disc rho = 1 + r -
// 4 r / (3 pi). Pappus (volume = 2 pi * centroid radius * area) gives the volume removed.
double removedByHoleFillet(double r)
{
  const double square = r * r, disc = M_PI * r * r / 4;
  const double squareRho = 1 + r / 2, discRho = 1 + r - 4 * r / (3 * M_PI);
  return 2 * M_PI * (squareRho * square - discRho * disc);
}

void fillet(double r)
{
  const double plate = 100 * 80 * 2 - M_PI * 1 * 1 * 2;
  TopoDS_Shape box   = BRepPrimAPI_MakeBox(gp_Pnt(-50, -40, 0), 100, 80, 2).Shape();
  TopoDS_Shape hole =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -1), gp_Dir(0, 0, 1)), 1, 4).Shape();
  const TopoDS_Shape body = BRepAlgoAPI_Cut(box, hole).Shape();
  TopoDS_Edge        top;
  for (TopExp_Explorer it(body, TopAbs_EDGE); it.More(); it.Next())
  {
    const TopoDS_Edge edge = TopoDS::Edge(it.Current());
    BRepAdaptor_Curve curve(edge);
    if (curve.GetType() == GeomAbs_Circle && std::abs(curve.Circle().Location().Z() - 2) < 1e-9)
      top = edge;
  }
  const double expected = plate - removedByHoleFillet(r);
  char         input[64];
  std::snprintf(input, sizeof input, "plate, hole r=1, round r=%.2f", r);
  double         errorStock = -1, errorExt = -1, volumeStock = 0, volumeExt = 0;
  const Stats    stock   = measure([&] {
    BRepFilletAPI_MakeFillet maker(body);
    maker.Add(r, top);
    maker.Build();
    if (!maker.IsDone() || !valid(maker.Shape()))
      return false;
    volumeStock = volume(maker.Shape());
    errorStock  = std::abs(volumeStock - expected);
    return true;
  });
  const Stats    checked = measure([&] {
    BRepFilletAPI_MakeFillet maker(body);
    maker.Add(r, top);
    maker.Build();
    return maker.IsDone() && validTimed(maker.Shape(), body);
  });
  const uint32_t bodyId = BRepExt::store(session(), body), edgeId = BRepExt::store(session(), top);
  const Stats    ext = measure([&] {
    const auto result =
      BRepExt::filletRange(session(), bodyId, edgeId, r, 0, 1, true, {}, BRepExt::failureHashBound);
    const TopoDS_Shape& made = BRepExt::get(session(), result.resultId);
    if (!valid(made))
      return false;
    volumeExt = volume(made);
    errorExt  = std::abs(volumeExt - expected);
    return true;
  });
  char           q[160];
  std::snprintf(q,
                sizeof q,
                "V %.12f (expected %.12f), |dV| %.3e",
                volumeStock,
                expected,
                errorStock);
  row("fillet", input, "stock", stock, q);
  row("fillet", input, "stock+check", checked, q);
  std::snprintf(q, sizeof q, "V %.12f (expected %.12f), |dV| %.3e", volumeExt, expected, errorExt);
  row("fillet", input, "extension", ext, q);
}

// ---- patch ----------------------------------------------------------------------------------
// The surface S(u,v) = (u, v, a (u^3 - 3 u v^2)) on [0,1]^2 (a harmonic cubic) with its four
// sides as cubic Bezier edges; the cubic is exactly its own Bezier curve on each side.
gp_Pnt surfacePoint(double u, double v, double a)
{
  return gp_Pnt(u, v, a * (u * u * u - 3 * u * v * v));
}

Handle(Geom_BezierCurve) side(double a, bool alongU, double fixed)
{
  // Exact cubic Bezier through the monomial data of the side: sample 4 Bernstein coefficients by
  // interpolating at t = 0, 1/3, 2/3, 1 (a cubic is reproduced exactly).
  const auto point = [&](double t) {
    return alongU ? surfacePoint(t, fixed, a) : surfacePoint(fixed, t, a);
  };
  const gp_Pnt p0 = point(0), p1 = point(1. / 3), p2 = point(2. / 3), p3 = point(1);
  // Solve for the Bezier poles B1, B2 from the interpolation conditions at 1/3 and 2/3.
  const gp_XYZ               b1 = (-5 * p0.XYZ() + 18 * p1.XYZ() - 9 * p2.XYZ() + 2 * p3.XYZ()) / 6;
  const gp_XYZ               b2 = (2 * p0.XYZ() - 9 * p1.XYZ() + 18 * p2.XYZ() - 5 * p3.XYZ()) / 6;
  NCollection_Array1<gp_Pnt> poles(1, 4);
  poles(1) = p0;
  poles(2) = gp_Pnt(b1);
  poles(3) = gp_Pnt(b2);
  poles(4) = p3;
  return new Geom_BezierCurve(poles);
}

void patch(double a)
{
  const TopoDS_Edge        e0 = BRepBuilderAPI_MakeEdge(side(a, true, 0)).Edge();
  const TopoDS_Edge        e1 = BRepBuilderAPI_MakeEdge(side(a, false, 1)).Edge();
  Handle(Geom_BezierCurve) c2 = side(a, true, 1);
  c2->Reverse();
  const TopoDS_Edge        e2 = BRepBuilderAPI_MakeEdge(c2).Edge();
  Handle(Geom_BezierCurve) c3 = side(a, false, 0);
  c3->Reverse();
  const TopoDS_Edge e3 = BRepBuilderAPI_MakeEdge(c3).Edge();
  char              input[64];
  std::snprintf(input, sizeof input, "cubic quad, a=%.2f", a);

  const auto quality = [&](const TopoDS_Shape& made, double& interior, double& boundary) {
    interior = boundary = 0;
    TopoDS_Face face;
    for (TopExp_Explorer it(made, TopAbs_FACE); it.More(); it.Next())
      face = TopoDS::Face(it.Current());
    if (face.IsNull())
    {
      interior = boundary = -1;
      return;
    }
    BRepAdaptor_Surface surface(face);
    for (int i = 0; i <= 32; ++i)
      for (int j = 0; j <= 32; ++j)
      {
        const gp_Pnt               expected = surfacePoint(i / 32., j / 32., a);
        GeomAPI_ProjectPointOnSurf project(expected, BRep_Tool::Surface(face));
        interior = std::max(interior, project.NbPoints() ? project.LowerDistance() : 1.0);
      }
    for (const TopoDS_Edge& edge : {e0, e1, e2, e3})
    {
      BRepAdaptor_Curve curve(edge);
      for (int k = 0; k <= 128; ++k)
      {
        const gp_Pnt               p = curve.Value(curve.FirstParameter()
                                     + (curve.LastParameter() - curve.FirstParameter()) * k / 128.);
        GeomAPI_ProjectPointOnSurf project(p, BRep_Tool::Surface(face));
        boundary = std::max(boundary, project.NbPoints() ? project.LowerDistance() : 1.0);
      }
    }
  };
  TopoDS_Shape                stockResult;
  const Stats                 stock = measure([&] {
    BRepFill_Filling filling(3, 15, 2, false, 1e-5, 1e-4, 1e-2, 0.1, 8, 9);
    for (const TopoDS_Edge& edge : {e0, e1, e2, e3})
      filling.Add(edge, GeomAbs_C0);
    filling.Build();
    if (!filling.IsDone())
      return false;
    stockResult = filling.Face();
    return true;
  });
  TopoDS_Shape                extResult;
  const std::vector<uint32_t> edges{BRepExt::store(session(), e0),
                                    BRepExt::store(session(), e1),
                                    BRepExt::store(session(), e2),
                                    BRepExt::store(session(), e3)};
  const Stats                 ext = measure([&] {
    const auto result = BRepExt::patch(session(),
                                       edges,
                                       std::vector<uint32_t>(4, 0),
                                       std::vector<int>(4, 0),
                                       {},
                                       {},
                                       1e-6,
                                       1,
                                       0.1,
                                       BRepExt::PatchMethod::Auto);
    extResult         = BRepExt::get(session(), result.evolution.resultId);
    return !extResult.IsNull();
  });
  double                      interior, boundary;
  char                        q[128];
  quality(stockResult, interior, boundary);
  std::snprintf(q, sizeof q, "off surface: interior %.3e, sides %.3e", interior, boundary);
  row("patch", input, "stock", stock, q);
  quality(extResult, interior, boundary);
  std::snprintf(q, sizeof q, "off surface: interior %.3e, sides %.3e", interior, boundary);
  row("patch", input, "extension", ext, q);
}

// ---- hollow ---------------------------------------------------------------------------------
// A box a x b x c with one edge rounded by r, hollowed to a wall t with the outer skin kept.
// The cavity is the inward offset by t: the box (a - 2t)(b - 2t)(c - 2t), its rounded edge having
// radius r - t where t < r (volume less (1 - pi/4)(r - t)^2 (c - 2t)) and being sharp for t >= r.
// The wall holds V_outer - V_cavity with V_outer = abc - (1 - pi/4) r^2 c.
void hollow(double r, double t)
{
  const double a = 60, b = 40, c = 30;
  TopoDS_Shape box = BRepPrimAPI_MakeBox(a, b, c).Shape();
  TopoDS_Edge  edge;
  for (TopExp_Explorer it(box, TopAbs_EDGE); it.More(); it.Next())
  {
    const TopoDS_Edge e = TopoDS::Edge(it.Current());
    BRepAdaptor_Curve curve(e);
    const gp_Pnt p0 = curve.Value(curve.FirstParameter()), p1 = curve.Value(curve.LastParameter());
    if (std::abs(p0.X() - a) < 1e-9 && std::abs(p1.X() - a) < 1e-9 && std::abs(p0.Y() - b) < 1e-9
        && std::abs(p1.Y() - b) < 1e-9)
      edge = e;
  }
  BRepFilletAPI_MakeFillet maker(box);
  maker.Add(r, edge);
  maker.Build();
  TopoDS_Shape body = maker.Shape();
  for (TopExp_Explorer it(maker.Shape(), TopAbs_SOLID); it.More(); it.Next())
    body = it.Current();
  const double outer  = a * b * c - (1 - M_PI / 4) * r * r * c;
  const double cavity = (a - 2 * t) * (b - 2 * t) * (c - 2 * t)
                        - (t < r ? (1 - M_PI / 4) * (r - t) * (r - t) * (c - 2 * t) : 0);
  const double expected = outer - cavity;
  char         input[64];
  std::snprintf(input, sizeof input, "box, round r=%.1f, wall t=%.1f", r, t);
  double         errorStock = -1, errorExt = -1;
  bool           validStock = false, validExt = false;
  const Stats    stock  = measure([&] {
    BRepOffsetAPI_MakeThickSolid thick;
    thick.MakeThickSolidByJoin(body, NCollection_List<TopoDS_Shape>(), -t, 1e-4);
    if (!thick.IsDone())
      return false;
    validStock = valid(thick.Shape());
    errorStock = std::abs(volume(thick.Shape()) - expected);
    return true;
  });
  const uint32_t bodyId = BRepExt::store(session(), body);
  const Stats    ext    = measure([&] {
    const auto result = BRepExt::hollow(session(), bodyId, t, 1e-4, {}, BRepExt::failureHashBound);
    const TopoDS_Shape& made = BRepExt::get(session(), result.resultId);
    validExt                 = valid(made);
    errorExt                 = std::abs(volume(made) - expected);
    return true;
  });
  char           q[96];
  std::snprintf(q, sizeof q, "%s, |dV| %.3e", validStock ? "valid" : "INVALID", errorStock);
  row("hollow", input, "stock", stock, q);
  std::snprintf(q, sizeof q, "%s, |dV| %.3e", validExt ? "valid" : "INVALID", errorExt);
  row("hollow", input, "extension", ext, q);
}

// ---- offset ---------------------------------------------------------------------------------
void offset(double d)
{
  const double a = 60, b = 40;
  const gp_Pnt p[4] = {gp_Pnt(0, 0, 0), gp_Pnt(a, 0, 0), gp_Pnt(a, b, 0), gp_Pnt(0, b, 0)};
  BRepBuilderAPI_MakeWire maker;
  for (int i = 0; i < 4; ++i)
    maker.Add(BRepBuilderAPI_MakeEdge(p[i], p[(i + 1) % 4]).Edge());
  const TopoDS_Wire wire     = maker.Wire();
  const double      expected = 2 * (a + b) + 2 * M_PI * d;
  char              input[64];
  std::snprintf(input, sizeof input, "rectangle, outward d=%.1f", d);
  double         errorStock = -1, errorExt = -1;
  const Stats    stock = measure([&] {
    BRepOffsetAPI_MakeOffset offset(wire, GeomAbs_Arc);
    offset.Perform(d);
    if (!offset.IsDone())
      return false;
    errorStock = std::abs(length(offset.Shape()) - expected);
    return true;
  });
  const uint32_t id    = BRepExt::store(session(), wire);
  const Stats    ext   = measure([&] {
    const auto result = BRepExt::offsetCurve(session(), id, d, BRepExt::OffsetGap::Round);
    errorExt          = std::abs(length(BRepExt::get(session(), result.resultId)) - expected);
    return true;
  });
  char           q[96];
  std::snprintf(q, sizeof q, "|dL| %.3e", errorStock);
  row("offset", input, "stock", stock, q);
  std::snprintf(q, sizeof q, "|dL| %.3e", errorExt);
  row("offset", input, "extension", ext, q);
}

// ---- rounds beyond the easy case ------------------------------------------------------------
// Several edges at once, rounds that run into earlier rounds, and corners where blends meet. A body
// is a box a x b x c (40 x 30 x 20). `all` has the closed form of Steiner's formula for a box
// rounded by r everywhere: with x = a - 2r etc., V = xyz + 2r(xy + yz + zx) + pi r^2 (x + y + z) +
// (4/3) pi r^3 (the Minkowski sum of the inner box and a ball). The other rows have no closed form
// and report validity and volume only.
std::vector<TopoDS_Edge> edgesWhere(const TopoDS_Shape&                                 shape,
                                    const std::function<bool(const Bnd_Box&, double*)>& pick)
{
  std::vector<TopoDS_Edge> out;
  for (TopExp_Explorer it(shape, TopAbs_EDGE); it.More(); it.Next())
  {
    Bnd_Box box;
    BRepBndLib::Add(it.Current(), box);
    double b[6];
    box.Get(b[0], b[1], b[2], b[3], b[4], b[5]);
    if (pick(box, b))
      out.push_back(TopoDS::Edge(it.Current()));
  }
  return out;
}

bool near(double a, double b)
{
  return std::abs(a - b) < 1e-6;
}

using Pick           = std::function<bool(const Bnd_Box&, double*)>;
const Pick everyEdge = [](const Bnd_Box&, double*) { return true; };
const Pick topEdges  = [](const Bnd_Box&, double* b) { return near(b[2], 20) && near(b[5], 20); };
const Pick uprights  = [](const Bnd_Box&, double* b) {
  return near(b[0], b[3]) && near(b[1], b[4]) && b[5] - b[2] > 5;
};
const Pick cornerEdges = [](const Bnd_Box&, double* b) {
  const bool atX = near(b[0], 0) && near(b[3], 0), atY = near(b[1], 0) && near(b[4], 0);
  return b[0] <= 1e-6 && b[1] <= 1e-6 && b[5] >= 20 - 1e-6
         && (atX || atY || (near(b[0], b[3]) && near(b[1], b[4])));
};

// With a second argument, only inputs whose label contains it are run.
std::string inputFilter;

struct Step
{
  Pick   pick;
  double radius;
};

// With `ballOracle`, the last step's blend faces are also compared with the exact rolling-ball
// blend (ballDefect); that step's ball does not roll where it would reach the bottom face z = 0.
void rounds(const char*              name,
            const std::vector<Step>& steps,
            double                   expected,
            bool                     ballOracle = false)
{
  if (std::string(name).find(inputFilter) == std::string::npos)
    return;
  const TopoDS_Shape box         = BRepPrimAPI_MakeBox(40, 30, 20).Shape();
  double             volumeStock = 0, volumeExt = 0;
  bool               validStock = false, validExt = false;
  TopoDS_Shape       lastInputStock, lastInputExt, resultStock, resultExt;
  const Stats        stock   = measure([&] {
    TopoDS_Shape body = box;
    for (const Step& step : steps)
    {
      lastInputStock = body;
      BRepFilletAPI_MakeFillet maker(body);
      for (const TopoDS_Edge& edge : edgesWhere(body, step.pick))
        maker.Add(step.radius, edge);
      maker.Build();
      if (!maker.IsDone())
        return false;
      body = maker.Shape();
    }
    resultStock = body;
    validStock  = valid(body);
    volumeStock = volume(body);
    return validStock;
  });
  const Stats        checked = measure([&] {
    TopoDS_Shape body = box;
    for (const Step& step : steps)
    {
      BRepFilletAPI_MakeFillet maker(body);
      for (const TopoDS_Edge& edge : edgesWhere(body, step.pick))
        maker.Add(step.radius, edge);
      maker.Build();
      if (!maker.IsDone() || !validTimed(maker.Shape(), body))
        return false;
      body = maker.Shape();
    }
    return true;
  });
  const Stats        ext     = measure([&] {
    TopoDS_Shape body = box;
    for (const Step& step : steps)
    {
      lastInputExt = body;
      BRepExt::blending::Request request;
      request.operation = "round";
      request.body      = body;
      for (const TopoDS_Edge& edge : edgesWhere(body, step.pick))
        request.edges.push_back(edge);
      request.first = step.radius;
      request.law   = BRepExt::blending::Law::Conic;
      request.rho   = 0.5;
      body          = BRepExt::blending::blend(request).shape;
    }
    resultExt = body;
    validExt  = valid(body);
    volumeExt = volume(body);
    return validExt;
  });
  char               q[240];
  const auto text = [&](bool ok, double v, const TopoDS_Shape& result, const TopoDS_Shape& input) {
    if (expected > 0)
      std::snprintf(q,
                    sizeof q,
                    "%s, V %.6f, |dV| %.3e",
                    ok ? "valid" : "INVALID",
                    v,
                    std::abs(v - expected));
    else
      std::snprintf(q, sizeof q, "%s, V %.6f", ok ? "valid" : "INVALID", v);
    if (ballOracle && ok)
    {
      const double r = steps.back().radius;
      const Defect d =
        ballDefect(result, input, r, [r](const gp_Pnt& centre) { return centre.Z() >= r; });
      std::snprintf(q + std::strlen(q),
                    sizeof q - std::strlen(q),
                    ", ball defect max %+.2e rms %.2e",
                    d.worst,
                    d.rms);
    }
  };
  text(validStock, volumeStock, resultStock, lastInputStock);
  row("round", name, "stock", stock, q);
  row("round", name, "stock+check", checked, q);
  text(validExt, volumeExt, resultExt, lastInputExt);
  row("round", name, "extension", ext, q);
}

// Rounds along curved junctions: two crossing cylinders and a sphere standing on a box. The edges
// are space curves where two curved surfaces meet, the case where a blend must follow a
// surface-surface intersection and change its contact curves as it goes. No closed form: validity
// and volume only, and the volumes of the two implementations are compared.
void junction(const char* name, const TopoDS_Shape& body, const Pick& pick, double radius)
{
  if (std::string(name).find(inputFilter) == std::string::npos)
    return;
  double       volumeStock = 0, volumeExt = 0;
  bool         validStock = false, validExt = false;
  TopoDS_Shape resultStock, resultExt;
  const Stats  stock   = measure([&] {
    BRepFilletAPI_MakeFillet maker(body);
    for (const TopoDS_Edge& edge : edgesWhere(body, pick))
      maker.Add(radius, edge);
    maker.Build();
    if (!maker.IsDone())
      return false;
    resultStock = maker.Shape();
    validStock  = valid(maker.Shape());
    volumeStock = volume(maker.Shape());
    return validStock;
  });
  const Stats  checked = measure([&] {
    BRepFilletAPI_MakeFillet maker(body);
    for (const TopoDS_Edge& edge : edgesWhere(body, pick))
      maker.Add(radius, edge);
    maker.Build();
    return maker.IsDone() && validTimed(maker.Shape(), body);
  });
  const Stats  ext     = measure([&] {
    BRepExt::blending::Request request;
    request.operation = "round";
    request.body      = body;
    for (const TopoDS_Edge& edge : edgesWhere(body, pick))
      request.edges.push_back(edge);
    request.first           = radius;
    request.law             = BRepExt::blending::Law::Conic;
    request.rho             = 0.5;
    const TopoDS_Shape made = BRepExt::blending::blend(request).shape;
    resultExt               = made;
    validExt                = valid(made);
    volumeExt               = volume(made);
    return validExt;
  });
  char         q[240];
  const auto   text = [&](bool ok, double v, const TopoDS_Shape& result) {
    std::snprintf(q, sizeof q, "%s, V %.6f", ok ? "valid" : "INVALID", v);
    if (!ok)
      return;
    const Defect d = ballDefect(result, body, radius);
    std::snprintf(q + std::strlen(q),
                  sizeof q - std::strlen(q),
                  ", ball defect max %+.2e rms %.2e",
                  d.worst,
                  d.rms);
  };
  text(validStock, volumeStock, resultStock);
  row("junction", name, "stock", stock, q);
  row("junction", name, "stock+check", checked, q);
  text(validExt, volumeExt, resultExt);
  row("junction", name, "extension", ext, q);
}

// ---- skin -----------------------------------------------------------------------------------
// A solid through sections: BRepOffsetAPI_ThruSections against skinThrough, ruled and smooth, with
// the end sections capped. Ruled skins through coaxial circles are stacks of frusta, V = sum of
// pi h (r0^2 + r0 r1 + r1^2) / 3; the smooth ones and the one from a square to a circle have no
// closed form. Quality: validity, the volume (its difference from the closed form where there is
// one) and how far the sections lie from the result, which a skin through them must not leave.
TopoDS_Wire circleWire(double z, double radius)
{
  return BRepBuilderAPI_MakeWire(
           BRepBuilderAPI_MakeEdge(
             new Geom_Circle(gp_Ax2(gp_Pnt(0, 0, z), gp_Dir(0, 0, 1)), radius))
             .Edge())
    .Wire();
}

TopoDS_Wire squareWire(double z, double half)
{
  const gp_Pnt            p[4] = {gp_Pnt(-half, -half, z),
                                  gp_Pnt(half, -half, z),
                                  gp_Pnt(half, half, z),
                                  gp_Pnt(-half, half, z)};
  BRepBuilderAPI_MakeWire maker;
  for (int i = 0; i < 4; ++i)
    maker.Add(BRepBuilderAPI_MakeEdge(p[i], p[(i + 1) % 4]).Edge());
  return maker.Wire();
}

double frustumVolume(double h, double r0, double r1)
{
  return M_PI * h / 3 * (r0 * r0 + r0 * r1 + r1 * r1);
}

double sectionGap(const TopoDS_Shape& result, const std::vector<TopoDS_Wire>& sections)
{
  Pause           pause;
  TopoDS_Compound skin;
  BRep_Builder    builder;
  builder.MakeCompound(skin);
  for (TopExp_Explorer f(result, TopAbs_FACE); f.More(); f.Next())
    builder.Add(skin, f.Current());
  double worst = 0;
  for (const TopoDS_Wire& wire : sections)
    for (TopExp_Explorer e(wire, TopAbs_EDGE); e.More(); e.Next())
    {
      BRepAdaptor_Curve curve(TopoDS::Edge(e.Current()));
      for (int k = 0; k <= 16; ++k)
      {
        const gp_Pnt                     p = curve.Value(curve.FirstParameter()
                                     + (curve.LastParameter() - curve.FirstParameter()) * k / 16.);
        const BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(p).Vertex(), skin);
        if (!d.IsDone())
          return std::numeric_limits<double>::infinity();
        worst = std::max(worst, d.Value());
      }
    }
  return worst;
}

void skin(const char* name, const std::vector<TopoDS_Wire>& sections, bool ruled, double expected)
{
  if (std::string(name).find(inputFilter) == std::string::npos)
    return;
  TopoDS_Shape             resultStock, resultExt;
  std::vector<TopoDS_Wire> wires;
  std::vector<uint32_t>    ids;
  // ThruSections can append p-curves to the section edges on every build.
  const auto prepare = [&] {
    wires.clear();
    ids.clear();
    for (const auto& section : sections)
    {
      wires.push_back(TopoDS::Wire(BRepBuilderAPI_Copy(section, false, false).Shape()));
      ids.push_back(BRepExt::store(session(), wires.back()));
    }
  };
  const auto build = [&] {
    BRepOffsetAPI_ThruSections gen(true, ruled, 1e-6);
    for (const TopoDS_Wire& wire : wires)
      gen.AddWire(wire);
    gen.Build();
    return gen.IsDone() ? gen.Shape() : TopoDS_Shape();
  };
  const Stats stock = measure(
    [&] {
      resultStock = build();
      return !resultStock.IsNull() && valid(resultStock);
    },
    prepare);
  const Stats checked = measure(
    [&] {
      const TopoDS_Shape made = build();
      return !made.IsNull() && validTimed(made, TopoDS_Shape());
    },
    prepare);
  const Stats ext = measure(
    [&] {
      resultExt =
        BRepExt::get(session(), BRepExt::skinThrough(session(), ids, 0, 0, true, ruled).resultId);
      return valid(resultExt);
    },
    prepare);
  char       q[200];
  const auto text = [&](const TopoDS_Shape& result) {
    if (result.IsNull())
    {
      std::snprintf(q, sizeof q, "INVALID");
      return;
    }
    const double v = volume(result);
    if (expected > 0)
      std::snprintf(q,
                    sizeof q,
                    "%s, V %.6f, |dV| %.3e",
                    valid(result) ? "valid" : "INVALID",
                    v,
                    std::abs(v - expected));
    else
      std::snprintf(q, sizeof q, "%s, V %.6f", valid(result) ? "valid" : "INVALID", v);
    Bnd_Box box;
    BRepBndLib::AddOptimal(result, box, false, false);
    double b[6];
    box.Get(b[0], b[1], b[2], b[3], b[4], b[5]);
    std::snprintf(q + std::strlen(q),
                  sizeof q - std::strlen(q),
                  ", half-width %.3f, sections %.2e off",
                  0.5 * std::max(b[3] - b[0], b[4] - b[1]),
                  sectionGap(result, sections));
  };
  text(resultStock);
  row("skin", name, "stock", stock, q);
  row("skin", name, "stock+check", checked, q);
  text(resultExt);
  row("skin", name, "extension", ext, q);
}

bool comparisonFailed = false;

// Compare the same public operation on each side. The independently specified sections
// belong on the boundary. Volume and section sampling both run after the timed calls.
void compareSolid(const char*                                    operation,
                  const char*                                    input,
                  const std::vector<TopoDS_Wire>&                sections,
                  double                                         expectedVolume,
                  const std::function<TopoDS_Shape()>&           stock,
                  const std::function<BRepExt::EvolutionData()>& extension)
{
  if (std::string(input).find(inputFilter) == std::string::npos)
    return;
  const auto run = [&](const char* who, const std::function<TopoDS_Shape()>& build) {
    TopoDS_Shape made;
    const Stats  times        = measure([&] {
      made = build();
      return !made.IsNull();
    });
    char         quality[180] = {};
    bool         ok           = times.ok == times.runs && valid(made);
    if (!made.IsNull())
    {
      NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> solids;
      TopExp::MapShapes(made, TopAbs_SOLID, solids);
      const double gap = sectionGap(made, sections);
      ok               = ok && solids.Extent() == 1 && gap <= 1.e-7;
      std::snprintf(quality,
                    sizeof quality,
                    "%d solid(s), sections %.3e off",
                    solids.Extent(),
                    gap);
      if (expectedVolume > 0)
      {
        const double error = std::abs(volume(made) - expectedVolume);
        ok                 = ok && error <= 1.e-8 * expectedVolume;
        std::snprintf(quality + std::strlen(quality),
                      sizeof quality - std::strlen(quality),
                      ", expected V %.12g, |dV| %.3e",
                      expectedVolume,
                      error);
      }
      std::strcat(quality, ok ? ", PASS" : ", FAIL");
    }
    row(operation, input, who, times, quality);
    if (!ok && std::strcmp(who, "extension") == 0)
      comparisonFailed = true;
  };
  run("stock", stock);
  run("extension", [&] { return BRepExt::get(session(), extension().resultId); });
}

void constructionBenchmarks()
{
  constexpr double tol = 1.e-6;
  const auto       id  = [](const TopoDS_Shape& shape) { return BRepExt::store(session(), shape); };
  const auto       wire = [](const gp_Ax2& axes, double radius, double angle = 2 * M_PI) {
    return BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(axes, radius), 0., angle).Edge())
      .Wire();
  };
  const double      quarter = M_PI / 2;
  const gp_Ax2      xy(gp::Origin(), gp::DZ());
  const TopoDS_Face profile   = BRepBuilderAPI_MakeFace(squareWire(0, 6));
  const auto        profileId = id(profile);
  compareSolid(
    "extrude",
    "square, draft 1 in 8",
    {squareWire(2, 5.75)},
    4. * (144 + 132 + 121) / 3,
    [&] {
      BRepPrimAPI_MakePrism    prism(profile, gp_Vec(0, 0, 4));
      BRepOffsetAPI_DraftAngle draft(prism.Shape());
      for (TopExp_Explorer f(prism.Shape(), TopAbs_FACE); f.More(); f.Next())
        if (!f.Current().IsSame(prism.FirstShape()) && !f.Current().IsSame(prism.LastShape()))
          draft.Add(TopoDS::Face(f.Current()),
                    gp::DZ(),
                    std::atan(0.125),
                    gp_Pln(gp::Origin(), gp::DZ()));
      draft.Build();
      return draft.Shape();
    },
    [&] {
      BRepExt::ExtrudeControls controls;
      controls.draftAngle = std::atan(0.125);
      return BRepExt::extrudeProfiles(session(), {profileId}, {0, 0, 1}, 4, controls);
    });

  compareSolid(
    "extrude",
    "square, distances -2 and +5",
    {squareWire(-2, 6), squareWire(5, 6)},
    144 * 7,
    [&] {
      gp_Trsf start;
      start.SetTranslation(gp_Vec(0, 0, -2));
      return BRepPrimAPI_MakePrism(profile.Moved(TopLoc_Location(start)), gp_Vec(0, 0, 7)).Shape();
    },
    [&] {
      BRepExt::ExtrudeControls controls;
      controls.secondDistance = -2;
      return BRepExt::extrudeProfiles(session(), {profileId}, {0, 0, 1}, 5, controls);
    });

  const TopoDS_Wire straight =
    BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp::Origin(), gp_Pnt(0, 0, 12)).Edge());
  const auto pathId = id(straight);
  compareSolid(
    "pipe",
    "straight tube, radii 3 and 4",
    {circleWire(6, 3), circleWire(6, 4)},
    M_PI * (16 - 9) * 12,
    [&] {
      BRepBuilderAPI_MakeFace annulus(circleWire(0, 4));
      annulus.Add(TopoDS::Wire(circleWire(0, 3).Reversed()));
      return BRepOffsetAPI_MakePipe(straight, annulus.Face()).Shape();
    },
    [&] {
      BRepExt::PipeOptions options;
      options.diameter  = 6;
      options.thickness = 1;
      return BRepExt::pipe(session(), {pathId}, options, tol);
    });

  BRepPrimAPI_MakeBox box(gp_Pnt(-6, -6, 0), 12, 12, 8);
  const auto          body   = box.Shape();
  const auto          bodyId = id(body), topId = id(box.TopFace());
  compareSolid(
    "hollow",
    "box, closed outward wall",
    {squareWire(4, 6), squareWire(4, 7)},
    14 * 14 * 10 - 12 * 12 * 8,
    [&] {
      BRepOffsetAPI_MakeOffsetShape offset;
      offset.PerformByJoin(body, 1, tol, BRepOffset_Skin, false, false, GeomAbs_Intersection);
      return BRepAlgoAPI_Cut(offset.Shape(), body).Shape();
    },
    [&] {
      return BRepExt::hollowByOffset(session(), bodyId, {}, 1, tol, {}, BRepExt::failureHashBound);
    });
  compareSolid(
    "hollow",
    "box, open inward wall",
    {squareWire(4, 5), squareWire(8, 6)},
    12 * 12 * 8 - 10 * 10 * 7,
    [&] {
      NCollection_List<TopoDS_Shape> openings;
      openings.Append(box.TopFace());
      BRepOffsetAPI_MakeThickSolid thick;
      thick.MakeThickSolidByJoin(body,
                                 openings,
                                 -1,
                                 tol,
                                 BRepOffset_Skin,
                                 false,
                                 false,
                                 GeomAbs_Intersection);
      return thick.Shape();
    },
    [&] {
      return BRepExt::hollowByOffset(session(),
                                     bodyId,
                                     {topId},
                                     -1,
                                     tol,
                                     {},
                                     BRepExt::failureHashBound);
    });

  const std::vector<TopoDS_Wire> rings{
    squareWire(0, 5),
    BRepBuilderAPI_MakeWire(
      BRepBuilderAPI_MakeEdge(gp_Elips(gp_Ax2(gp_Pnt(0, 0, 6), gp::DZ()), 6, 3)).Edge())
      .Wire(),
    circleWire(15, 4)};
  std::vector<BRepExt::LoftRange> ranges;
  for (const auto& ring : rings)
    ranges.push_back({id(ring)});
  compareSolid(
    "loft",
    "square, ellipse, circle",
    rings,
    0.,
    [&] {
      BRepOffsetAPI_ThruSections loft(true, false, tol);
      for (const auto& ring : rings)
        loft.AddWire(ring);
      loft.Build();
      return loft.Shape();
    },
    [&] {
      BRepExt::LoftOptions options;
      options.solid = true;
      return BRepExt::skinSections(session(), ranges, options, tol);
    });

  const TopoDS_Wire arc   = wire(xy, 10, quarter);
  const TopoDS_Wire disk  = wire(gp_Ax2(gp_Pnt(10, 0, 0), gp::DY()), 2);
  const auto        arcId = id(arc), diskId = id(disk);
  const double      mid = 10 / std::sqrt(2.);
  compareSolid(
    "sweep",
    "disk on a quarter circle",
    {wire(gp_Ax2(gp_Pnt(mid, mid, 0), gp_Dir(-1, 1, 0)), 2)},
    M_PI * 4 * 10 * quarter,
    [&] { return BRepOffsetAPI_MakePipe(arc, BRepBuilderAPI_MakeFace(disk)).Shape(); },
    [&] {
      BRepExt::SweepOptions options;
      options.solid = true;
      return BRepExt::sweep(session(), diskId, arcId, options, tol);
    });

  const TopoDS_Face sheet   = BRepBuilderAPI_MakeFace(gp_Cylinder(xy, 8), 0, quarter, 0, 10);
  const auto        sheetId = id(sheet);
  const gp_Ax2      middle(gp_Pnt(0, 0, 5), gp::DZ());
  compareSolid(
    "thicken",
    "quarter cylinder, +1 and -2",
    {wire(middle, 6, quarter), wire(middle, 9, quarter)},
    quarter * (81 - 36) * 10 / 2,
    [&] {
      BRepOffsetAPI_MakeThickSolid front, back;
      front.MakeThickSolidBySimple(sheet, 1);
      back.MakeThickSolidBySimple(sheet, -2);
      auto a = TopoDS::Solid(front.Shape()), b = TopoDS::Solid(back.Shape());
      if (!BRepLib::OrientClosedSolid(a) || !BRepLib::OrientClosedSolid(b))
        return TopoDS_Shape();
      return BRepAlgoAPI_Fuse(a, b).Shape();
    },
    [&] {
      return BRepExt::thickenSides(session(), sheetId, 1, 2, tol, {}, BRepExt::failureHashBound);
    });

  compareSolid(
    "push",
    "box top, outward by 3",
    {squareWire(11, 6)},
    12 * 12 * 11,
    [&] {
      return BRepAlgoAPI_Fuse(body, BRepPrimAPI_MakePrism(box.TopFace(), gp_Vec(0, 0, 3))).Shape();
    },
    [&] {
      return BRepExt::pushFace(session(), bodyId, topId, 3, tol, {}, BRepExt::failureHashBound);
    });
}

double steiner(double r)
{
  const double x = 40 - 2 * r, y = 30 - 2 * r, z = 20 - 2 * r;
  return x * y * z + 2 * r * (x * y + y * z + z * x) + M_PI * r * r * (x + y + z)
         + 4. / 3 * M_PI * r * r * r;
}

// Time the native volume query alone. Keep shape construction and the independent
// closed-form oracle outside the measured interval. The box is the planar control.
void volumeBenchmarks()
{
  const auto run = [&](const char* name, const TopoDS_Shape& shape, double expected) {
    if (std::string(name).find(inputFilter) == std::string::npos)
      return;
    double     value = 0;
    const auto stats = measure([&] {
      bool converged = true;
      value          = BRepExt::measure(shape, false, &converged);
      return converged && std::abs(value - expected) <= 1e-8 * expected;
    });
    char       quality[100];
    std::snprintf(quality, sizeof quality, "V %.12g, error %.3g", value, value - expected);
    row("volume", name, "extension", stats, quality);
  };
  const double r = 7., h = 13., angle = 2.3, distance = 6.4;
  const gp_Ax2 axes(gp_Pnt(17, -3, 9), gp_Dir(2, -1, 4));
  run("box", BRepPrimAPI_MakeBox(5, 4, h), 20 * h);
  run("cylinder sector", BRepPrimAPI_MakeCylinder(axes, r, h, angle), angle * r * r * h / 2);
  run("cone sector", BRepPrimAPI_MakeCone(axes, r, 0, h, angle), angle * r * r * h / 6);
  run("torus sector", BRepPrimAPI_MakeTorus(axes, h, r, angle), angle * h * M_PI * r * r);
  const auto ball = BRepPrimAPI_MakeSphere(axes, r).Shape();
  run("sphere", ball, 4 * M_PI * r * r * r / 3);
  const auto other =
    BRepPrimAPI_MakeSphere(axes.Location().Translated(gp_Vec(distance, 0, 0)), r).Shape();
  run("spherical lens",
      BRepAlgoAPI_Common(ball, other),
      M_PI * (4 * r + distance) * std::pow(2 * r - distance, 2) / 12);
}

//! The mean of the pole heights integrates a polynomial graph over an affine rectangle.
void supportBenchmarks()
{
  const auto run = [](int du, int dv) {
    const std::string name = std::to_string(du) + " by " + std::to_string(dv);
    if (name.find(inputFilter) == std::string::npos)
      return;
    constexpr double    width = 17., depth = 9.;
    BRepPrimAPI_MakeBox box(width, depth, 14.);
    const auto          body = BRepExt::store(session(), box.Shape());
    const auto          face = BRepExt::store(session(), box.TopFace());
    const double        nu = du + 1, nv = dv + 1;
    std::vector<double> net{double(du), double(dv), 2, 2, nu, nv, 0, 1, nu, nu, 0, 1, nv, nv};
    double              sum = 0.;
    for (int i = 0; i <= du; ++i)
      for (int j = 0; j <= dv; ++j)
      {
        const double z = 5. + 1.4 * std::sin(.93 * i) + std::cos(1.32 * j) + .022 * i * j;
        net.insert(net.end(), {width * i / du, depth * j / dv, z, 1.});
        sum += z;
      }
    const double expected = width * depth * sum / (nu * nv);
    double       error    = 0.;
    const auto   times    = measure([&] {
      const auto  r    = BRepExt::replaceFaceSupport(session(),
                                                     body,
                                                     face,
                                                     net,
                                                     1.e-6,
                                                     {},
                                                     BRepExt::failureHashBound);
      const auto& made = BRepExt::get(session(), r.resultId);
      error            = std::abs(volume(made) - expected);
      return valid(made) && error <= 1.e-7 * expected;
    });
    char         quality[96];
    std::snprintf(quality, sizeof quality, "absolute volume error %.3g", error);
    row("replace face", name.c_str(), "extension", times, quality);
  };
  run(4, 6);
  run(11, 8);
  run(15, 15);
}
} // namespace

int main(int argc, char** argv)
{
  // "comparison" runs every stock/extension pair. Volume and support are standalone groups.
  const std::string only = argc > 1 ? argv[1] : "";
  inputFilter            = argc > 2 ? argv[2] : "";
  const auto want = [&](const char* group) {
    return only.empty() || only == "comparison" || only == group;
  };
  std::printf("operation | input | who | ok/runs | CPU median [min, max] ms | quality\n");
  if (only.empty() || only == "volume")
    volumeBenchmarks();
  if (only.empty() || only == "support")
    supportBenchmarks();
  if (want("fillet"))
    for (double r : {0.2, 0.5})
      fillet(r);
  if (want("patch"))
    for (double a : {0.5, 2.0})
      patch(a);
  if (want("rounds"))
  {
    rounds("box, all 12 edges r=6", {{everyEdge, 6}}, steiner(6));
    rounds("box, all 12 edges r=9 (2r near height)", {{everyEdge, 9}}, steiner(9));
    rounds("box, three edges at a corner r=7", {{cornerEdges, 7}}, 0);
    rounds("box, top r=8 then uprights r=3", {{topEdges, 8}, {uprights, 3}}, 0, true);
  }
  if (want("junction"))
  {
    const TopoDS_Shape along =
      BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -20), gp_Dir(0, 0, 1)), 10, 40).Shape();
    const TopoDS_Shape across =
      BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-20, 0, 0), gp_Dir(1, 0, 0)), 6, 40).Shape();
    const TopoDS_Shape crossed = BRepAlgoAPI_Fuse(along, across).Shape();
    const Pick         inside  = [](const Bnd_Box&, double* b) {
      return b[3] - b[0] < 39 && b[5] - b[2] < 39 && b[3] - b[0] > 1;
    };
    for (const double r : {1.0, 2.5})
    {
      char label[64];
      std::snprintf(label, sizeof label, "crossed cylinders R10 and R6, r=%.1f", r);
      junction(label, crossed, inside, r);
    }
    const TopoDS_Shape standing =
      BRepAlgoAPI_Fuse(BRepPrimAPI_MakeBox(gp_Pnt(-25, -25, -10), 50, 50, 10).Shape(),
                       BRepPrimAPI_MakeSphere(gp_Pnt(0, 0, 0), 14).Shape())
        .Shape();
    const Pick ring = [](const Bnd_Box&, double* b) {
      return near(b[2], b[5]) && near(b[2], 0) && b[3] - b[0] < 29 && b[3] - b[0] > 20;
    };
    for (const double r : {2.0, 6.0})
    {
      char label[64];
      std::snprintf(label, sizeof label, "sphere R14 on a box, r=%.1f", r);
      junction(label, standing, ring, r);
    }
  }
  if (want("hollow"))
  {
    hollow(3, 2);
    hollow(3, 4);
  }
  if (want("offset"))
    for (double d : {2.0, 10.0})
      offset(d);
  if (want("skin"))
  {
    skin("2 circles, ruled (frustum)",
         {circleWire(0, 12), circleWire(30, 5)},
         true,
         frustumVolume(30, 12, 5));
    const double             z[6] = {0, 5, 12, 20, 26, 40}, r[6] = {10, 6, 8, 3, 7, 4};
    std::vector<TopoDS_Wire> stack;
    double                   stacked = 0;
    for (int i = 0; i < 6; ++i)
    {
      stack.push_back(circleWire(z[i], r[i]));
      if (i)
        stacked += frustumVolume(z[i] - z[i - 1], r[i - 1], r[i]);
    }
    skin("6 circles, ruled stack", stack, true, stacked);
    skin("6 circles, smooth", stack, false, 0);
    skin("3 circles, smooth", {circleWire(0, 10), circleWire(15, 4), circleWire(30, 9)}, false, 0);
    skin("square to circle, ruled", {squareWire(0, 10), circleWire(25, 7)}, true, 0);
    skin("square, circle, square, smooth",
         {squareWire(0, 10), circleWire(20, 6), squareWire(40, 9)},
         false,
         0);
  }
  if (want("construction"))
    constructionBenchmarks();
  return comparisonFailed ? 1 : 0;
}
