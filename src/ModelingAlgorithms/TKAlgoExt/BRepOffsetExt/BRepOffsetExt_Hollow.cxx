// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>

#include <cmath>

namespace BRepExt
{

EvolutionData hollow(OcctKernel&             kernel,
                     uint32_t                shapeId,
                     double                  thickness,
                     double                  tolerance,
                     const std::vector<int>& inputFaceHashes,
                     int                     hashUpperBound)
{
  const TopoDS_Shape& shape = get(kernel, shapeId);
  if (shape.ShapeType() != TopAbs_SOLID || !std::isfinite(thickness) || thickness <= 0.0
      || !std::isfinite(tolerance) || tolerance <= 0.0)
    fail("hollow",
         invalid_input,
         "hollow requires a solid, positive thickness and positive tolerance");
  return hollowByOffset(kernel,
                        shapeId,
                        {},
                        -thickness,
                        tolerance,
                        inputFaceHashes,
                        hashUpperBound);
}

} // namespace BRepExt
