// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#pragma once

#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pln.hxx>

#include <optional>
#include <vector>

namespace BRepExt
{
struct FairnessSide
{
  TopoDS_Edge edge;
  TopoDS_Face support;
  int         order = 0;
};

struct FairnessRequest
{
  std::vector<FairnessSide> sides;
  std::vector<TopoDS_Edge>  guides;
  std::vector<gp_Pnt>       points;
  double                    tolerance = 0.001, g2Share = 0.05, g1Degrees = 0.1;
};

struct FairnessSeam
{
  size_t side;
  double p95, missedLengthShare, missedInCornerShare, cornerLengthShare;
  double easedLengthShare  = 0; //!< Fraction where the eased target misses the true support.
  double missedInEaseShare = 0; //!< Actual missed fraction within that eased stretch.
};

struct FairnessSection
{
  int    changes = 0, forced = 0;
  gp_Pln plane; //!< Model-space section, shared by all its connected branches.
};

struct FillFairness
{
  double size          = 0; //!< Sampled rim diameter.
  int    stripeIslands = 0, ripplePatches = 0;
  double rippleRms = 0; //!< RMS high-pass mean curvature / RMS principal curvature.
  std::vector<FairnessSection> sections;
  //! Along the supported G0 edges of a planar rim, the most that the face leaves outward of the
  //! neighbouring face's tangent plane, in degrees, and the farthest that it lies beyond that
  //! face continued, in model units: the readings the fill itself is accepted on. Empty without
  //! such an edge, and for a rim that is not planar.
  std::optional<double>     outwardDegrees, skinOverhang;
  int                       symmetries    = 0;
  double                    symmetryShare = 0;
  std::vector<FairnessSeam> seams;
  std::optional<double>     finerFitShare;
};

//! Difference in unsigned clearance to the face along two translated section chords,
//! divided by chord length. Sample the stations strictly between the chord ends.
Standard_EXPORT double fillSectionChange(const TopoDS_Face& face,
                                         const gp_Pnt&      first,
                                         const gp_Pnt&      last,
                                         const gp_Vec&      translation,
                                         int                stations = 9);

//! Count islands on a reference using the same lights as the delivered face.
Standard_EXPORT int fillStripeIslands(const TopoDS_Face& reference,
                                      const TopoDS_Face& delivered,
                                      int                grid = 256);

//! Read the trimmed face without changing it. The optional comparison face must be the
//! next fit of the same request. A missing comparison remains unknown. See fill-fairness.md
//! for sampling, normalizations, corner interpretation and limits of the measurements.
Standard_EXPORT FillFairness measureFillFairness(const TopoDS_Face&     face,
                                                 const FairnessRequest& request,
                                                 int                    grid     = 256,
                                                 const TopoDS_Face&     finerFit = {});
} // namespace BRepExt
