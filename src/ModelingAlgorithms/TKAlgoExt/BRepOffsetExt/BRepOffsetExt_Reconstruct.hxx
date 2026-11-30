// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once
#include <Standard_Macro.hxx>
#include <BRepOffsetExt_Parts.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <NCollection_Map.hxx>
#include <string>

class BRepAlgoAPI_Common;

namespace BRepExt
{
using FaceSet = NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>;

//! Intersect the supporting halfspaces after moving the selected planes by a common vector.
//! Both Boolean differences must confirm that the original halfspaces enclosed this body.
TopoDS_Shape planarNeighbours(const TopoDS_Shape& body,
                              const FaceSet&      moved,
                              const gp_Vec&       move,
                              Lineage&            lineage);

//! Boundary cells of a convex halfspace intersection, from its recorded support images.
//! A ridge is the meet of two distinct facets; a corner is the meet of at least
//! three. Coplanar subdivisions that disappear have no such boundary cell.
void supportIntersections(const TopoDS_Shape&              input,
                          const TopoDS_Shape&              result,
                          Lineage&                         supports,
                          const Handle(BRepTools_History)& contacts);

//! Retain the Boolean's support contacts even when a facet shrinks to a ridge
//! or corner. These are interference entities, not proximity matches.
void recordSupportContacts(BRepAlgoAPI_Common&              stage,
                           const std::vector<TopoDS_Shape>& sources,
                           const Lineage&                   facets,
                           const Handle(BRepTools_History)& contacts);

// Bounded topology-changing fallback; no shape is returned unless its support
// geometry satisfies a recognized exact construction. `faces` is set to what each face of
// the solid has become.
Standard_EXPORT TopoDS_Shape reconstructOffset(const TopoDS_Shape&              solid,
                                               const std::vector<TopoDS_Shape>& moved,
                                               double                           distance,
                                               double                           tolerance,
                                               Lineage&                         faces);

//! Push-pull through any change of topology, by a solid of its own for what the moved faces
//! sweep and a Boolean with the body (BRepOffsetExt_Faces.cxx). A null shape, and in `why` the
//! reason, where the swept solid would not have the body's own faces for its sides.
Standard_EXPORT TopoDS_Shape sweepFaces(const TopoDS_Shape&              solid,
                                        const std::vector<TopoDS_Shape>& moved,
                                        double                           distance,
                                        double                           tolerance,
                                        Lineage&                         faces,
                                        std::string&                     why,
                                        std::vector<TopoDS_Shape>&       at);
} // namespace BRepExt
