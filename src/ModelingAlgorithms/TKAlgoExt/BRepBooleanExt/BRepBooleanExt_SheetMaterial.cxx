// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BOPTools_AlgoTools.hxx>

#include <cmath>

namespace BRepExt
{
EvolutionData intersectSheet(OcctKernel&             kernel,
                             uint32_t                solid,
                             uint32_t                sheet,
                             SheetMaterial           material,
                             double                  fuzzy,
                             const std::vector<int>& hashes,
                             int                     bound)
{
  const char* op = "intersectSheet";
  if (BOPTools_AlgoTools::Dimension(get(kernel, solid)) != 3
      || BOPTools_AlgoTools::Dimension(get(kernel, sheet)) != 2)
    fail(op, invalid_input, "expected a solid target and a sheet tool");
  if (!std::isfinite(fuzzy) || fuzzy < 0)
    fail(op, invalid_input, "fuzzy tolerance must be finite and nonnegative");

  Select select;
  switch (material)
  {
    case SheetMaterial::Default:
    case SheetMaterial::Empty:
      select = Select::Intersection;
      break;
    case SheetMaterial::Inside:
      select = Select::Behind;
      break;
    case SheetMaterial::Outside:
      select = Select::Front;
      break;
    default:
      fail(op, invalid_input, "unknown sheet material");
  }
  return booleanCells(kernel, select, {solid}, {sheet}, fuzzy, hashes, bound);
}
} // namespace BRepExt
