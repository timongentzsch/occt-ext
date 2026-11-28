// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <BRepToolsExt_Operations.hxx>
#include <GeomAlgoExt_Failure.hxx>
#include <TopExp.hxx>
#include <NCollection_IndexedMap.hxx>

namespace BRepExt
{
EvolutionData raiseSurfaceDegree(OcctKernel&             kernel,
                                 uint32_t                body,
                                 int                     deltaU,
                                 int                     deltaV,
                                 double                  tolerance,
                                 const std::vector<int>& hashes,
                                 int                     bound)
{
  const auto& owner = get(kernel, body);
  if (owner.ShapeType() != TopAbs_FACE && owner.ShapeType() != TopAbs_SHELL
      && owner.ShapeType() != TopAbs_SOLID)
    fail("raiseSurfaceDegree", invalid_input, "select a face, shell or solid");
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> faces;
  TopExp::MapShapes(owner, TopAbs_FACE, faces);
  std::vector<uint32_t> ids;
  ids.reserve(faces.Extent());

  struct References
  {
    OcctKernel&                  kernel;
    const std::vector<uint32_t>& ids;

    ~References()
    {
      for (uint32_t id : ids)
        release(kernel, id);
    }
  } references{kernel, ids};

  for (const auto& face : faces)
    ids.push_back(store(kernel, face));
  return raiseFaceDegrees(kernel, body, ids, deltaU, deltaV, tolerance, hashes, bound);
}
} // namespace BRepExt
