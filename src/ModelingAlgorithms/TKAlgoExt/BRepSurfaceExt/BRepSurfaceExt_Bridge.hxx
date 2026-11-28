// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once
#include <BRepSurfaceExt_Tools.hxx>

namespace BRepExt
{
namespace surfacing
{
//! The bridge of `bridgeSurface` between two boundaries already resolved, not stored.
TopoDS_Face bridgeFace(const char* op,
                       Boundary    first,
                       Boundary    second,
                       int         firstOrder,
                       int         secondOrder,
                       double      firstTension,
                       double      secondTension,
                       double      tolerance);
} // namespace surfacing

//! Which walls are cut back to the rails of a bridge between them.
enum class BridgeTrim
{
  Both   = 0,
  Short  = 1, //!< the wall that reaches less far from the intersection on its kept side
  Long   = 2, //!< the wall that reaches further
  None   = 3,
  First  = 4,
  Second = 5
};

//! A rectangular planar wall face; `flip` takes the other side of the intersection.
struct BridgeWall
{
  uint32_t face;
  bool     flip = false;
};

struct BridgeWallPair
{
  BridgeWall first, second;
};

struct BridgeWallOptions
{
  double     width;       //!< straight distance between the two rails
  double     tension = 1; //!< as `bridgeSurface` between edges, in (0, 10]
  BridgeTrim trim    = BridgeTrim::Both;
};

//! A bridge of `width` between each pair of rectangular planar walls that span the same stretch
//! of the line their planes meet in: a sheet of bridge and trimmed walls, or a compound with the
//! walls left whole; several pairs give a compound of these. See bridge-walls.md. Fails where a
//! rail leaves its wall, a wall is given twice, or Short and Long cannot tell the walls apart.
Standard_EXPORT EvolutionData bridgeWalls(OcctKernel&                        kernel,
                                          const std::vector<BridgeWallPair>& pairs,
                                          BridgeShape                        shape,
                                          const BridgeWallOptions&           options,
                                          double                             tolerance);
} // namespace BRepExt
