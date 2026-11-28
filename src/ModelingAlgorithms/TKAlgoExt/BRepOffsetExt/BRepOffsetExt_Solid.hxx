// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once

// The offset of a whole body as shells, hollows and solid offsets share it
// (BRepOffsetExt_Solid.cxx).

#include <Standard_Macro.hxx>
#include <BRepBooleanExt_Accept.hxx>
#include <BRepOffsetExt_Parts.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <optional>

namespace BRepExt
{

//! An opposed pair of planar supports meets at the requested inward wall and the
//! remaining supports still intersect there. Opening planes stay in place.
bool planarWallContact(const TopoDS_Shape&              solid,
                       const std::vector<TopoDS_Shape>& openings,
                       double                           thickness);

struct ConeCavity
{
  TopoDS_Shape tool;
  TopoDS_Face  sealedOpening;
};

//! Inward cavity of a complete cone or frustum when its side closes on the axis before
//! an axial opening. A null tool denotes an empty interior. Tracks its trimmed walls and
//! identifies the narrow cap that the cavity provably cannot reach.
std::optional<ConeCavity> clippedConeCavity(const TopoDS_Shape&              solid,
                                            const std::vector<TopoDS_Shape>& openings,
                                            double                           wall,
                                            Lineage&                         walls);

//! `solid` without the faces that an offset by `distance` shrinks to nothing, their neighbours
//! extended over them; `solid` itself when there are none. `faces` is carried through. Fails,
//! naming the faces, where one is too tight in part only or cannot be removed.
Standard_EXPORT TopoDS_Shape withoutVanishing(const char*         op,
                                              const TopoDS_Shape& solid,
                                              double              distance,
                                              Lineage&            faces);

//! `work` offset by `distance` (negative: inwards), with `pushed` moved by `pushedBy` instead.
//! `faces` becomes the images in the result. A null shape where OpenCascade's offset fails or
//! what it returns is not one valid solid that keeps clear of itself.
Standard_EXPORT TopoDS_Shape offsetBody(const TopoDS_Shape&              work,
                                        double                           distance,
                                        double                           tolerance,
                                        OffsetJoin                       join,
                                        const std::vector<TopoDS_Shape>& pushed,
                                        double                           pushedBy,
                                        Lineage&                         faces);

//! Uniform offset with face removal and C0 division. Tracks the original solid's faces.
TopoDS_Shape uniformOffset(const char*         op,
                           const TopoDS_Shape& source,
                           double              distance,
                           double              tolerance,
                           OffsetJoin          join,
                           Lineage&            faces);

} // namespace BRepExt
