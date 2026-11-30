// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once

// What shells, solid offsets and face moves share: which faces an offset cannot keep, what
// became of each face through several stages, and the measurements a result is held to.

#include <Standard_Macro.hxx>
#include <BRepToolsExt_GeomUtil.hxx>
#include <BRepToolsExt_History.hxx>

#include <BRepTools_History.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopoDS_Face.hxx>

#include <vector>
#include <limits>
#include <cmath>

namespace BRepExt
{

// --- Tolerances of this subject, each with where its value is from -------------------------

//! A face counts as gone at a point where the offset reaches this share of its radius of
//! curvature. OpenCascade's blends on curved supports are approximations to 1e-4 of their
//! radius (ChFi3d's `tolapp3d`), so a wall equal to such a radius has to count as reaching it.
inline constexpr double collapseSlack = 1e-4;

//! How many times the caller's tolerance a wall may be thinner than asked where it is
//! measured. The offset of a spline face is itself fitted to that tolerance, and the distance
//! to the input is found by an iteration that stops at 1e-7.
inline constexpr double clearanceSlack = 100.0;

//! By what share of the wall the tool that opens a shell stands out of the face it opens. It
//! only has to be far above the Boolean's own fuzz (1e-7) and small against the part, so that
//! it reaches nothing that overhangs the opening.
inline constexpr double openingOvershoot = 0.05;

// --- Faces that an offset cannot keep ------------------------------------------------------

//! The faces of a body that an offset by `distance` along the outward normal (negative:
//! inwards) cannot keep: `vanish` where the whole face is bent tighter than the distance on
//! the side it moves to, `partial` where only a part of it is.
struct OffsetFate
{
  std::vector<TopoDS_Shape> vanish, partial;
};

//! The faces of `body` that an offset by `distance` cannot keep (OffsetFate).
Standard_EXPORT OffsetFate classifyForOffset(const TopoDS_Shape& body, double distance);

//! Whether faces of `shape` cross each other, which BRepCheck_Analyzer does not look for.
Standard_EXPORT bool intersectsItself(const TopoDS_Shape& shape);

//! Points inside `face`, away from its boundary: up to `perSide` squared of them.
Standard_EXPORT std::vector<gp_Pnt> pointsInside(const TopoDS_Face& face, int perSide);

//! Coverage and the least measured distance are separate: an empty or unresolved
//! region cannot masquerade as infinite clearance.
struct Clearance
{
  double      minimum = std::numeric_limits<double>::infinity();
  size_t      covered = 0, expected = 0;
  bool        resolved = true;
  std::string issue;

  bool satisfies(double required) const
  {
    return resolved && expected > 0 && covered == expected && std::isfinite(minimum)
           && minimum >= required;
  }
};

//! Whole trimmed-face distances. Near openings, subdivide the trimmed domain
//! until each region is measured clear or proved inside the opening exclusion.
//! A measured violation outside that exclusion can end the check early.
//! A work limit leaves coverage unresolved; it never counts as a measurement.
Standard_EXPORT Clearance clearance(const std::vector<TopoDS_Shape>& faces,
                                    const TopoDS_Shape&              body,
                                    const std::vector<TopoDS_Shape>& opened   = {},
                                    double                           wall     = 0.0,
                                    double                           required = 0.0);

//! Push-pull by how much the far side of a face may lean from the direction it moves in and
//! still count as running along it, as a cosine: 1e-7 is an angle of 1e-7 radians, which
//! over a part of a metre is the 1e-7 that OpenCascade takes two points for one at.
inline constexpr double alongSlack = 1e-7;

//! Whether `a` and `b` are tangent along their common `edge`.
Standard_EXPORT bool tangentAlong(const TopoDS_Edge& edge,
                                  const TopoDS_Face& a,
                                  const TopoDS_Face& b);

// --- Construction lineage -----------------------------------------------------------------

//! Same-dimensional descendants of every input face, edge and vertex through construction stages.
class Lineage
{
public:
  explicit Lineage(const TopoDS_Shape& input);

  //! A stage that reports through Modified and IsDeleted: a Boolean, a defeaturing.
  template <class Stage>
  void through(Stage& stage)
  {
    step([&](const TopoDS_Shape& face, std::vector<TopoDS_Shape>& out) {
      const NCollection_List<TopoDS_Shape>& next = stage.Modified(face);
      if (next.IsEmpty() && !stage.IsDeleted(face))
        out.push_back(face);
      for (const TopoDS_Shape& successor : next)
        if (successor.ShapeType() == face.ShapeType())
          out.push_back(successor);
    });
  }

  //! An offset reports same-dimensional images through Generated rather than Modified.
  template <class Stage>
  void images(Stage& stage)
  {
    step([&](const TopoDS_Shape& face, std::vector<TopoDS_Shape>& out) {
      for (const TopoDS_Shape& successor : stage.Generated(face))
        if (successor.ShapeType() == face.ShapeType())
          out.push_back(successor);
    });
  }

  //! A stage that files some successors under Modified and others under Generated: a draft.
  template <class Stage>
  void throughBoth(Stage& stage)
  {
    step([&](const TopoDS_Shape& face, std::vector<TopoDS_Shape>& out) {
      const size_t before = out.size();
      for (const TopoDS_Shape& successor : stage.Modified(face))
        if (successor.ShapeType() == face.ShapeType())
          out.push_back(successor);
      for (const TopoDS_Shape& successor : stage.Generated(face))
        if (successor.ShapeType() == face.ShapeType())
          out.push_back(successor);
      if (out.size() == before && !stage.IsDeleted(face))
        out.push_back(face);
    });
  }

  void throughHistory(const Handle(BRepTools_History)& history);

  //! Descendants supplied directly by a constructor without a builder history.
  void set(const TopoDS_Shape& face, std::vector<TopoDS_Shape> now);
  //! Compose a later construction: an entity not represented by `next` stays unchanged.
  void then(const Lineage& next);

  //! Keep only descendants belonging to `result`, with their result orientation.
  void within(const TopoDS_Shape& result);

  const std::vector<TopoDS_Shape>& of(const TopoDS_Shape& face) const;
  //! Every face descendant, except those reached only from the listed input faces.
  //! Exclusion is by source identity; a shared descendant of a retained input stays.
  std::vector<TopoDS_Shape> all(const std::vector<TopoDS_Shape>& excluded = {}) const;

  //! Into the history: as what each tracked face was modified to (a face that is itself is
  //! left out, one with nothing left is deleted), or as what it generated.
  void modified(FaceHistory& history) const;
  void generated(FaceHistory& history) const;

  //! Recorded same-dimensional correspondence after within(), as a builder history.
  Handle(BRepTools_History) history() const;

private:
  template <class Next>
  void step(Next&& next)
  {
    for (auto& faces : now_)
    {
      std::vector<TopoDS_Shape> out;
      for (const TopoDS_Shape& face : faces)
        next(face, out);
      faces = std::move(out);
    }
  }

  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> input_;
  std::vector<std::vector<TopoDS_Shape>>                        now_;
};

//! `body` with each face on a surface C0 in its parameters divided along those knots, as
//! OpenCascade's offset refuses such a surface however smooth it is (BRepOffset_C0Geometry). The
//! geometry is the same; `body` itself where it has no such face.
Standard_EXPORT TopoDS_Shape dividedAtC0(const TopoDS_Shape& body, Lineage& faces);

} // namespace BRepExt
