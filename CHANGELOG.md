<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Changelog

All notable changes to the extensions on top of OCCT. The base is OCCT 8.0.2 (`83f9abe947`).
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

## [0.2.1](dox/extensions/releases/v0.2.1.md)

- Merge OCCT 8.0.2 and reconcile the existing kernel corrections.
- Fills: guided caps at a pointed tip, curvature releases at incompatible corners reported per
  edge, delivery checks on planar rims and optional fairness readings.
- Hollow keeps a fitted offset stable when the body is moved or rotated. Surface bridges refine
  from 17 to at most 257 stations.

## [0.2.0](dox/extensions/releases/v0.2.0.md)

### Added

- Signed and two-sided wall operations, reference-based push and draft, pipe profiles,
  loft end conditions and trimming, sheet extension and wall bridges.
- Surface control-net edits and parameter-line families, constrained and planar patches,
  sheet-hole filling, fillet selection and removal filters, sheet material, imprinting and cuts.
  [Operation guides](dox/extensions/operations.md)

### Changed

- `shell` and `hollowByOffset` end at the face-history hash bound. Drop the trailing
  `local` argument when updating an older call. New calls use scoped mode enums.
  [C++ migration](dox/extensions/releases/v0.2.0.md#c-migration)
- Guided lofts use arc-length correspondence between guide crossings. Patch preserves joined
  rim runs before closing gaps. Replaced spline supports continue along their boundary
  tangents and retain exact parameter bounds and natural sides.

### Fixed

- Stock OCCT fixes cover spline evaluation and projection, extrema, Gordon crossings,
  offsets, meshing, LU factorization and export of bounded meridians to STEP.
  [Correction records](dox/extensions/corrections.md)

## 0.1.1 development changes (2026-11-09)

### Added

- `BRepBlendExt`: a round whose centre path bends tighter than its radius is trimmed where it crosses itself
  between its contacts.
- A GitHub Actions workflow that builds the extension toolkits and runs their tests on Linux and macOS
  (`.github/workflows/extensions.yml`), with a status badge.
- A Quick start in the README, a changelog, `dox/extensions/limits.md` for the open work, and a README for
  `adm/scripts/extensions`.

### Changed

- Added package guides and an index under `dox/extensions/`.
- Source files of the extension packages carry one header: a copyright line and the SPDX identifier
  `LGPL-2.1-only WITH OCCT-exception-1.0`. The offer of Open CASCADE's commercial licence is dropped from files
  authored here; OCCT's own files keep their notices.
- The upstream all-platform workflow runs by hand only.
- The benchmark sources and shell drivers are formatted and commented.
- The public operations (`BRepToolsExt_Operations.hxx`, `BRepSurfaceExt_Tools.hxx` and their neighbours) now document
  their named arguments. Integer mode codes are scoped enumerations with the same
  values (`OffsetJoin`, `CurveExtension`, `PatchMethod`, `PatchFlow` and others); Booleans take `Select` and blends
  `blending::Law`. Source change for callers; no behaviour change.
- `Rung` is `BooleanAttempt` (`BooleanResult::attempts`), and `BooleanRequest::journal` is `subShapeHistory`.
- `BRepBlendExt`: the attachment is split into one source file per stage with a shared header, the solver into
  its entry and its stages, and its longest functions into named steps. No behaviour change.
- `BRepPatchExt`, `BRepSkinExt`, `BRepSurfaceExt`, `GeomAlgoExt`: the Patch fill is split into one source file per
  stage, and the fill's inline tolerances are named constants. No behaviour
  change.

### Fixed

- The extension toolkits build with GCC 13 (`BRepBlendExt_AttachFolds.cxx`).
- GCC and Clang builds compile with `-ffp-contract=off`, except for WebAssembly: products and sums are not fused
  into FMA on arm64 or on x86-64 with FMA, so the results there are those of baseline x86-64 and WebAssembly.
  Baseline x86-64 objects are unchanged (GCC 13: 2792 of 2792 identical).
- `BRepOffsetExt`: a kept offset's edge tolerance is the largest measured distance between the edge's curves where
  that stays within 1e-6, so valid offsets are no longer rejected as invalid shapes.
- The package README of `TKAlgoExt` no longer lists the removed bridge curves and corner rounding.

## [0.1.0] - 2026-11-09

First release.

- `TKAlgoExt`, nine packages: rolling-ball fillets and chamfers (`BRepBlendExt`, `BRepFilletExt`), boundary-first
  Patch fills (`BRepPatchExt`), curve and surface operations (`BRepCurveExt`, `BRepSurfaceExt`), offsets, shells and
  thickening (`BRepOffsetExt`), Gordon and guided skins, framed sweeps and drafts (`BRepSkinExt`), cell-based Booleans
  (`BRepBooleanExt`), and shared properties and checks (`BRepToolsExt`).
- Numerical utilities in `TKGeomAlgo` (`GeomAlgoExt`) and `TKMesh` (`BRepAlgoExt`): interval enclosures, Bernstein
  products, constrained tensor-spline fitting, certified knot compaction, trim integration, surface jets.
- Corrections to existing OCCT algorithms, one commit each, with the derivation and limits of each
  ([corrections.md](dox/extensions/corrections.md)).
- Benchmarks against stock OCCT ([benchmarks.md](dox/extensions/benchmarks.md)) and 153 tests with closed-form oracles.
