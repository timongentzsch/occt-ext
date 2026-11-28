// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include "BRepSurfaceExt_DeformTools.pxx"
#include <BRep_Tool.hxx>
#include <GeomAlgoExt_Failure.hxx>

namespace BRepExt
{
DeformResult deformBodyWithSupports(OcctKernel&               kernel,
                                    uint32_t                  body,
                                    uint32_t                  reference,
                                    uint32_t                  target,
                                    const BodyDeformSettings& settings,
                                    double                    tolerance,
                                    const std::vector<int>&   hashes,
                                    int                       bound)
{
  const auto& from  = get(kernel, reference);
  const auto& to    = get(kernel, target);
  const auto  curve = [](const TopoDS_Shape& s) {
    return s.ShapeType() == TopAbs_EDGE || s.ShapeType() == TopAbs_WIRE;
  };
  const bool curves = curve(from) && curve(to);
  if (!curves && (from.ShapeType() != TopAbs_FACE || to.ShapeType() != TopAbs_FACE))
    fail("deformBodyWithSupports", invalid_input, "supply two faces or two open curves");
  if (curves && (BRep_Tool::IsClosed(from) || BRep_Tool::IsClosed(to)))
    fail("deformBodyWithSupports",
         invalid_input,
         "curve deformation requires open reference and target curves");
  return deformation::apply(kernel,
                            body,
                            reference,
                            target,
                            settings,
                            curves,
                            tolerance,
                            hashes,
                            bound);
}
} // namespace BRepExt
