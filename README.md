<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# OCCT extensions

[![Extensions](https://github.com/timongentzsch/occt-ext/actions/workflows/extensions.yml/badge.svg)](https://github.com/timongentzsch/occt-ext/actions/workflows/extensions.yml)

occt-ext adds blends, fills, skins and offsets to Open CASCADE Technology. It also corrects algorithms in
the underlying OCCT toolkits. The modelling tests check quantities such as wall thickness, enclosed volume
and continuity across a join. [Operation reference](dox/extensions/operations.md)

The repository is OCCT with its history, followed by commits that add

* **`TKAlgoExt`**, nine packages: rolling-ball fillets and chamfers, boundary-first Patch fills, Gordon and guided skins, framed sweeps, offsets and shells, surface alignment and squaring, curve and surface deformation, and cell-based Booleans;
* **numerical utilities** in `TKGeomAlgo` and `TKMesh`: interval enclosures, Bernstein products, constrained tensor-spline fitting, certified knot compaction, trim integration, surface jets;
* **corrections** to existing OCCT algorithms, including spline evaluation, closest-point queries, offset history and STEP export.

The base is OCCT 8.0.2 (`V8_0_2`, `83f9abe947`). The [v0.2.1 draft](dox/extensions/releases/v0.2.1.md)
covers the upstream merge. For the C++ migration from v0.1.0, see the
[v0.2.0 release notes](dox/extensions/releases/v0.2.0.md). Earlier changes are in the [changelog](CHANGELOG.md).

## Scope

| Part | Where | What it is |
| --- | --- | --- |
| Corrections | [corrections.md](dox/extensions/corrections.md) | Fixes to existing OCCT algorithms. Upstream comparisons name the revision checked. |
| Numerical utilities | `GeomAlgoExt` in `TKGeomAlgo` | Interval enclosures, Bernstein products, spline collocation, constrained tensor-spline fit, rim fit, certified knot compaction, surface jets |
| Patch chart and properties | `BRepAlgoExt` in `TKMesh` | Boundary-loop chart, trim integration, area and volume, geometry read-back |
| Operations | `TKAlgoExt`, nine packages | Listed below |

The operations of `TKAlgoExt`:

| Package | Operations |
| --- | --- |
| `BRepBlendExt` | Rolling-ball blend solver: ball on two supports, spine marching, section fit, attachment to the body |
| `BRepFilletExt` | Constant, variable, range and station fillets, chamfer, contour and prism support, blend validity checks |
| `BRepPatchExt` | Fill a boundary with G0/G1/G2 to neighbouring faces and interior guides. Auto and Fitted can bridge open runs when requested. |
| `BRepSurfaceExt` | Surface alignment, bridging, constraint jets, deformation, face support and rebuild, face separation proofs |
| `BRepCurveExt` | Planar and 3D curve offset, outline, tangent circles, projection, rebuild, refinement, regions, spiral |
| `BRepOffsetExt` | Solid offset, hollow, shell, thicken, push-pull, face offset with construction history, defeaturing, sewing history |
| `BRepSkinExt` | Gordon and guided skins, unguided lofts with point ends, framed sweeps of wire profiles, draft |
| `BRepBooleanExt` | Cell-based Booleans with a ladder of fallbacks, checked solids, imprints |
| `BRepToolsExt` | Properties, bounding boxes, dimensions, fairness, hidden-line, failure hints, shared checks and history |

The [C++ reference](dox/extensions/cpp-operations.md) lists calls and arguments. The
[operation guides](dox/extensions/operations.md) explain the constructions. The utilities and their error budgets are in
[utilities.md](dox/extensions/utilities.md), the literature in [references.md](dox/extensions/references.md).

## Quick start

Build the toolkits and run the extension tests (Linux or macOS; CMake, Ninja and a C++17 compiler; the tests use
GoogleTest, which CMake fetches if the system has none):

```sh
cmake --preset native -DBUILD_GTEST=ON \
  -DBUILD_MODULE_DataExchange=FALSE -DBUILD_MODULE_ApplicationFramework=FALSE
cmake --build build/native --target OpenCascadeGTest --parallel
"$(find build/native -name OpenCascadeGTest -type f)" --gtest_filter='BRep*Ext*:GeomAlgoExt*'
```

The example chamfers an upright edge of a box by 0.3. The removed prism has cross-sectional area
`d²/2` and height `c`, giving an independent check on the result. It uses the host and measurement
helpers from the native test. [Chamfer regression](src/ModelingAlgorithms/TKAlgoExt/GTests/BRepFilletExt_Test.cxx) · [Test support](src/ModelingAlgorithms/TKAlgoExt/GTests/BRepExtTest_Support.hxx)

```cpp
#include "BRepExtTest_Support.hxx"
#include <BRepToolsExt_Checks.hxx>
#include <BRepToolsExt_Operations.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <cmath>

int main()
{
  using namespace BRepExtTest;
  const double a = 6, b = 4, c = 3, d = 0.3;
  const TopoDS_Shape box = BRepPrimAPI_MakeBox(a, b, c).Shape();
  const auto upright = edgesWhere(box, [&](const double* bounds) {
    return near(bounds[0], a) && near(bounds[3], a) && near(bounds[1], b) && near(bounds[4], b);
  });
  if (upright.size() != 1)
    return 1;
  const auto body = BRepExt::store(session(), box);
  const auto edge = BRepExt::store(session(), upright.front());
  const auto result =
    BRepExt::chamfer(session(), body, {edge}, d, d, 0, {}, BRepExt::failureHashBound, 0, false);
  const auto& made = BRepExt::get(session(), result.resultId);
  const double expected = a * b * c - 0.5 * d * d * c;
  const bool volumeMatches = std::abs(volume(made) - expected) <= 1e-9 * a * b * c;
  return BRepExt::invalidity(made).empty() && volumeMatches ? 0 : 1;
}
```

## Results

On 30 November 2026, the benchmark compared 31 inputs on kernel `3c44fab8d7`, including nine solid constructions introduced in v0.2.0. “Stock” calls the OCCT API in the same static Release build as occt-ext. The references come from analytic geometry, input sections and validity checks. A point on the accuracy chart represents a length in model units. The full table also gives volume errors in cubic model units. [Three recorded runs](adm/scripts/extensions/operation-benchmark-results.txt)

![Measured length deviations for 24 inputs. Orange is stock OCCT, blue is occt-ext. Smaller is closer.](dox/extensions/operation-accuracy.svg)

**Where the results differ.** On the filleted box with a wall of 2, the stock thick-solid call returned a valid shape whose volume missed by 32,880. With a wall of 4 it returned an invalid shape. Both occt-ext walls were valid, with volume errors at most 1.46e−11. On the smooth loft through six circles, both interpolated the sections within 4e−8, yet stock reached a half-width of 19.251 between rings of radius at most 10. The occt-ext half-width was 10.000.

On the two cubic fills, the largest sampled stock gaps from the defining surface were 0.1073 and 0.4499, versus at most 2.31e−12 for occt-ext. On five rounded junction or reblend inputs, stock's largest sampled rolling-ball defects ranged from 4.14e−6 to 7.34e−3. The largest for occt-ext was 2.95e−8.

**Where both agree.** On 18 inputs the two implementations agree on the measured length or volume within relative error 1e−8 and pass the applicable section checks. These are the ten plate, box-round, offset and ruled-loft controls and eight new solids with analytic volumes. On three further smooth lofts both meet the section-gap check of 1e−7, which tests interpolation only. On the new square–ellipse–circle loft, the sampled maximum was 1.38e−8 for stock and 1.58e−8 for occt-ext.

![CPU time for all 31 benchmark inputs, from slowest to fastest relative to stock OCCT. Each bar shows time spent building and checking.](dox/extensions/operation-cost.svg)

A stock call does not validate its result. The 1× line marks its CPU time on the same input. Blue shows occt-ext building the result and yellow shows its explicit checks, including validity, self-interference and clearance. The percentage at the end of each bar is the share of the occt-ext call spent checking.

The drafted square took 0.3895 ms per call, down from 0.6555 ms. The square–ellipse–circle loft took 18.1810 ms, down from 22.5885 ms. The straight two-distance extrusion took 15.38× stock time. Input and result validity accounted for 90% of that call in the profile. Across the 78 timed rows, the median spread of the three final process medians was 2.69% and the largest was 12.71%.

**Reference exports for v0.2.0.** These gaps compare the release geometry with sampled reference exports on separate inputs. [v0.2.0 measurements](dox/extensions/releases/v0.2.0.md#verification)

| v0.2.0 operation | Reference export input | Largest sampled gap (mm) |
| --- | --- | ---: |
| Extrusion | Signed distances, symmetric extrusion, wall | 0 |
| Draft | Drafted extrusion / draft isocline | 0.0000047 / 0.0000034 |
| Pipe | Five straight-path exports, including the wall at radii 5 and 6 mm | ≤ 0.0000063 |
| Signed Hollow / two-sided Thicken | Four box walls / two-sided sheet | 0 |
| Guided loft | Two profiles, 429 reference vertices | 0.0000064 |
| Smooth loft | Three unlike ellipses, 1,048 reference vertices | 0.0370 |
| Subdivide | Three parameter-line subdivisions | 0 |
| Unjoin, imprint, sheet intersection | Unjoin, imprint without completion and three of four material policies | 0 on those trials |
| Bridge walls | Right angle, width 5 mm, Chamfer / Smooth | 0.00000277 / 0.18431 |

<details>
<summary>Full table · 31 inputs</summary>

Times are median CPU milliseconds per call. Errors are stock / occt-ext. Spread is the largest max/min − 1 of the three run medians for any timed implementation on that input. “Stock + check” times the stock call followed by the extension’s validity check where recorded. Each extension operation also retains its own checks.

| Operation and input | Stock ms | Stock + check ms | occt-ext ms | Cost | Spread | Measured result (stock / occt-ext) |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Fillet · plate, hole r=1, round r=0.20 | 0.2435 | 0.3480 | 0.3760 | 1.54× | 4.8% | Volume error 3.64e−12 / 3.64e−12 |
| Fillet · plate, hole r=1, round r=0.50 | 0.2420 | 0.3450 | 0.3660 | 1.51× | 4.9% | Volume error 5.46e−12 / 5.46e−12 |
| Patch · cubic quad, a=0.50 | 2.6100 | — | 2.3780 | 0.91× | 2.4% | Surface gap 0.107 / 6.86e−13 |
| Patch · cubic quad, a=2.00 | 12.9165 | — | 1.9310 | 0.15× | 1.6% | Surface gap 0.45 / 2.3e−12 |
| Round · box, all 12 edges r=6 | 2.5560 | 3.2760 | 1.8695 | 0.73× | 3.3% | Volume error 2.91e−11 / 2.55e−11 |
| Round · box, all 12 edges r=9 (2r near height) | 2.5210 | 3.2590 | 1.8670 | 0.74× | 4.4% | Volume error 3.27e−11 / 3.27e−11 |
| Round · box, three edges at a corner r=7 | 0.8230 | 1.1550 | 0.6175 | 0.75× | 6.9% | Volume 23,111.026 / 23,111.026 |
| Round · box, top r=8 then uprights r=3 | 5.6075 | 7.2240 | 8.4545 | 1.51× | 12.7% | Ball defect 0.00734 / 1.68e−9 · volume 22,140.537 / 22,141.014 |
| Junction · crossed cylinders R10 and R6, r=1.0 | 10.4295 | 12.4240 | 13.3915 | 1.28× | 10.1% | Ball defect 0.000191 / 1.66e−8 · volume 14,917.596 / 14,917.588 |
| Junction · crossed cylinders R10 and R6, r=2.5 | 11.0500 | 13.4750 | 15.8765 | 1.44× | 5.9% | Ball defect 0.00266 / 2.95e−8 · volume 14,829.835 / 14,829.566 |
| Junction · sphere R14 on a box, r=2.0 | 0.9620 | 1.1620 | 0.5340 | 0.56× | 8.2% | Ball defect 4.14e−6 / 6.66e−15 · volume 31,447.225 / 31,447.225 |
| Junction · sphere R14 on a box, r=6.0 | 0.9445 | 1.1765 | 0.5175 | 0.55× | 7.9% | Ball defect 4.7e−6 / 8.88e−15 · volume 31,818.494 / 31,818.494 |
| Hollow · box, round r=3.0, wall t=2.0 | 2.4400 | — | 13.6315 | 5.59× | 2.7% | Volume error 3.29e4 / 7.28e−12 |
| Hollow · box, round r=3.0, wall t=4.0 | 2.3715 | — | 7.7765 | 3.28× | 2.7% | Volume error 3.53e4 / 1.45e−11 · stock invalid |
| Offset · rectangle, outward d=2.0 | 0.1315 | — | 0.1995 | 1.52× | 5.1% | Length error 2.84e−14 / 2.84e−14 |
| Offset · rectangle, outward d=10.0 | 0.1280 | — | 0.1950 | 1.52× | 4.3% | Length error 0 / 0 |
| Skin · 2 circles, ruled (frustum) | 0.1795 | 0.2865 | 0.2975 | 1.66× | 3.1% | Section gap 1.78e−15 / 1.78e−15 · volume error 1.73e−11 / 1.73e−11 |
| Skin · 6 circles, ruled stack | 0.4545 | 0.7005 | 0.7335 | 1.61× | 3.2% | Section gap 3.2e−15 / 3.2e−15 · volume error 1.27e−11 / 1.27e−11 |
| Skin · 6 circles, smooth | 0.8495 | 1.0240 | 1.0310 | 1.21× | 2.4% | Section gap 3.81e−8 / 1.42e−14 · volume 12,958.362 / 5,398.411 · half-width 19.251 / 10.000 |
| Skin · 3 circles, smooth | 0.4800 | 0.6385 | 0.8740 | 1.82× | 3.3% | Section gap 1.49e−8 / 7.16e−15 · volume 3,465.071 / 3,741.578 |
| Skin · square to circle, ruled | 1.0050 | 1.4355 | 1.4325 | 1.43× | 2.2% | Section gap 6.36e−15 / 6.36e−15 · volume 6,716.888 / 6,716.888 |
| Skin · square, circle, square, smooth | 1.3750 | 1.9055 | 7.2870 | 5.30× | 1.4% | Section gap 4.97e−9 / 5.04e−15 · volume 7,502.189 / 7,900.665 |
| Extrude · square, draft 1 in 8 | 0.1440 | — | 0.3895 | 2.70× | 3.4% | Section gap 9.93e−16 / 9.93e−16 · volume error 3.41e−13 / 3.41e−13 |
| Extrude · square, distances -2 and +5 | 0.0200 | — | 0.3075 | 15.38× | 5.3% | Section gap 0 / 0 · volume error 2.27e−13 / 2.27e−13 |
| Pipe · straight tube, radii 3 and 4 | 0.2740 | — | 2.1255 | 7.76× | 2.9% | Section gap 1.6e−15 / 1.6e−15 · volume error 7.96e−13 / 7.96e−13 |
| Hollow · box, closed outward wall | 1.1620 | — | 3.2535 | 2.80× | 4.3% | Section gap 0 / 0 · volume error 4.55e−13 / 4.55e−13 |
| Hollow · box, open inward wall | 1.4935 | — | 3.2160 | 2.15× | 1.2% | Section gap 0 / 0 · volume error 5.68e−14 / 5.68e−14 |
| Loft · square, ellipse, circle | 1.5245 | — | 18.1810 | 11.93× | 1.6% | Section gap 1.38e−8 / 1.58e−8 |
| Sweep · disk on a quarter circle | 0.1600 | — | 0.6210 | 3.88× | 1.6% | Section gap 2.16e−15 / 2.16e−15 · volume error 5.68e−13 / 5.68e−13 |
| Thicken · quarter cylinder, +1 and -2 | 4.0035 | — | 4.3945 | 1.10× | 1.3% | Section gap 9.93e−16 / 9.93e−16 · volume error 5.47e−8 / 5.12e−13 |
| Push · box top, outward by 3 | 0.4855 | — | 1.2155 | 2.50× | 2.3% | Section gap 0 / 0 · volume error 2.27e−13 / 0 |

</details>

For the build flags, input formulas, sampling method and commands to reproduce the charts, see the [benchmark method and reproduction](dox/extensions/benchmarks.md#reproduction). The v0.2.0 native suite recorded 7,787 passes, four skips and zero failures. [Release verification](dox/extensions/releases/v0.2.0.md#verification)

## Capabilities compared with stock OCCT

| Operation | Stock OCCT facility | Extension |
| --- | --- | --- |
| Fillet and chamfer | `BRepFilletAPI_MakeFillet` and `BRepFilletAPI_MakeChamfer` | Rolling-ball contacts on curved supports, range and station limits, and corners where several blends meet. A distance-and-angle chamfer takes a reference face. |
| Patch | `BRepFill_Filling` and `GeomPlate` | Boundary and interior constraints with G0, G1 or G2 support conditions. A rim that folds over its mean plane can use a surface chart. Incompatible corner curvatures limit the attainable continuity. |
| Loft and sweep | `BRepOffsetAPI_ThruSections` and `BRepOffsetAPI_MakePipeShell` | Matched sections and guide crossings, periodic lofts and rotation-minimising sweep frames. Up to three guides can place a wire profile along a smooth open path. |
| Hollow and thicken | `BRepOffsetAPI_MakeThickSolid` | Measured wall clearance, handling of vanishing faces and conical cavities, and a choice of arc or intersection joins on a sheet. |
| Surface and curve edits | Spline, projection and intersection primitives | Bridge and align surface boundaries, rebuild trimmed faces, offset curves and find planar regions. |
| Boolean | General Fuse and CellsBuilder | Verify selected cells, retain subshape history and query what each Boolean attempt returned. |
| Measurement | `BRepGProp` | `BRepExt::measure` splits integration at trim-curve knots. Volume uses polynomial flux on supported extrusions and analytic angular integrals on surfaces of revolution. |

The [operations reference](dox/extensions/operations.md) describes the inputs and construction for each package.
The [limits](dox/extensions/limits.md) list the geometries and checks that remain open.

## Gallery

Results of the operations, rendered from the meshes of example models with three.js.

| | |
| --- | --- |
| ![Box with every edge rounded](dox/extensions/images/fillet-corners.png) | ![Rounded body hollowed to a wall, cut open](dox/extensions/images/hollow-cutaway.png) |
| Twelve edge blends meeting at eight corners (`BRepBlendExt`, `BRepFilletExt`). | The same body hollowed to a wall of 2 and cut in half (`BRepOffsetExt`). |
| ![A five-sided fill between free-form faces](dox/extensions/images/mixed-freeform-5.png) | ![A fill at a corner of unequal, set-back rounds](dox/extensions/images/mixed-setback-unequal-rounds.png) |
| A five-sided fill between free-form faces (`BRepPatchExt`; the neighbouring faces are the grey strips). | A fill at a corner of unequal, set-back rounds; the orange face joins the grey rounds smoothly. |

| | |
| --- | --- |
| ![A small round blended into large rounds](dox/extensions/images/fillet-reblend.png) | ![Three rounds meeting at a box corner](dox/extensions/images/fillet-three-edge-corner.png) |
| Four small rounds on the uprights run into the four large rounds of the top face (rounds blended into existing rounds). | Three rounds of one radius meeting at a single corner. |
| ![A fill at a corner of three unequal rounds](dox/extensions/images/mixed-unequal-rounds.png) | ![A fill between a plane, a cylinder and a sphere](dox/extensions/images/mixed-plane-cylinder-sphere.png) |
| A fill at the corner of three rounds of different radii; the orange face is tangent to all three. | A fill whose boundary lies on a plane, a cylinder and a sphere. |
| ![A three-sided free-form fill](dox/extensions/images/mixed-freeform-3.png) | ![A six-sided free-form fill](dox/extensions/images/mixed-freeform-6.png) |
| A three-sided fill between free-form faces. | A six-sided fill between free-form faces. |
| ![A four-sided fill between spline faces](dox/extensions/images/mixed-bspline-4.png) | ![A fill between a round and a flat face](dox/extensions/images/mixed-fillet-flat.png) |
| A four-sided fill between spline faces. | A fill between a round and a flat face. |

| | |
| --- | --- |
| ![Two crossing cylinders with the intersection rounded](dox/extensions/images/junction-crossed-cylinders.png) | ![A sphere on a box with the junction rounded](dox/extensions/images/junction-sphere-on-box.png) |
| Two crossing cylinders (R10, R6) with their intersection curves rounded by 2.5: the blend follows a space curve where two curved surfaces meet. | A sphere (R14) standing on a box with the circular junction rounded by 6. Stock and this branch agree on the volume to 1e-8 of it. |

| | |
| --- | --- |
| ![A fill between three tube ends at a Y junction](dox/extensions/images/model-y-pipe.png) | ![A fill bounded by the edges of six plates](dox/extensions/images/model-mouse-network.png) |
| A fill between three tube ends at a Y junction, curvature-continuous with the three grey sheets. | A fill bounded by the edges of six plates round a three-way junction. |
| ![An open fill between three strips](dox/extensions/images/model-form-finding.png) | ![A cap between cylindrical surfaces](dox/extensions/images/model-cylinder-cap.png) |
| An open fill between three strips (the boundary is not a closed loop), shaped by guide curves. | A cap between two cylindrical sheets, the whole model turned in space. |
| ![A hull bottom between sheer lines](dox/extensions/images/model-hull-bottom.png) | ![A domed top on its boundary curves](dox/extensions/images/model-mouse-top.png) |
| A hull bottom between sheer lines, turned in space. | A domed top on its boundary curves, turned in space. |
| ![A panel joined to an existing neighbour](dox/extensions/images/model-bumper-panel.png) | |
| A panel built on an existing neighbouring panel. | |

The last block shows parameterised models of larger shapes with several faces around one fill, open boundaries
and guide curves, each tested at two poses against a closed-form or symmetry oracle. The images illustrate what
is supported; the numbers are in the benchmark and the tests.

## Using the operations

The embedding program owns the shape store and supplies three functions. `store` registers a shape
and returns a 32-bit handle, `get` returns a reference that stays valid across later insertions
until `release`, and `release` drops a temporary handle. Both the native tests and the benchmark use a
`std::deque<TopoDS_Shape>`. Failures carry a reason code in `BRepExt::Failure`, which derives from
`std::runtime_error`. [Session interface](src/ModelingAlgorithms/TKAlgoExt/BRepToolsExt/BRepToolsExt_Session.hxx)

Native callers can scope cancellation with `BRepExt::ProgressScope`. The WebAssembly host supplies the
`sessionCancelled()` hook. [Cancellation and progress](dox/extensions/utilities.md#constrained-tensor-spline-fitting-and-certified-compaction)

### Section policy

What follows from the mathematics is in this tree. What an application chooses is not: the blend section law
for curvature continuity, which control vertices an
alignment keeps, the shape of a sheet extension, and the mapping of a curve deformation. For curvature
continuity, `BRepBlendExt_Policy.hxx` has a conic-section default and refuses curvature-continuous requests
until a caller supplies a law through `BREPBLENDEXT_POLICY_HEADER` and `BREPBLENDEXT_POLICY_CLASS`
([Building](#building)).

## Building

The tree is an ordinary OCCT CMake project. `CMakePresets.json` holds two configurations of the modules the
extensions need (no Visualization or Draw, static Release libraries, no FreeType or RapidJSON):

```sh
cmake --preset native && cmake --build --preset native            # build machine
source /path/to/emsdk/emsdk_env.sh                                 # Emscripten 5.0.3
cmake --preset wasm && cmake --build --preset wasm                 # WebAssembly
```

The `wasm` preset sets the toolchain file from `$EMSDK` and compiles with
`-fwasm-exceptions -O3 -msimd128 -DIGNORE_NO_ATOMICS=1 -DOCCT_NO_PLUGINS`. Applications may also
`add_subdirectory()` the tree with the same variables set, and then define the session functions above in
their own objects.

Two options belong to the extension packages (`adm/cmake/occt_extensions.cmake`):

* `BUILD_EXT_KEEP_EXCEPTIONS` (on by default) compiles `TKAlgoExt`, `GeomAlgoExt` and `BRepAlgoExt` with C++
  exceptions and assertions on whatever OCCT's own flags say (`-UNo_Exception -UNDEBUG`), because the operations
  report failures as exceptions and rely on their checks.
* `BREPBLENDEXT_POLICY_HEADER` with `BREPBLENDEXT_POLICY_CLASS` name a header and a class that replace the
  built-in section policy of the blend solver (force-included into the `BRepBlendExt` sources).

## Tests

`-DBUILD_GTEST=ON` adds the target `OpenCascadeGTest`, which runs the tests of every built toolkit, including those of this tree.
The operation tests live in `TKAlgoExt/GTests/` with a shared
session and oracles in `BRepExtTest_Support.*`. Other regressions live in the `GeomAlgoExt` and `BRepAlgoExt` GTests and the test
files of the corrected classes `CSLib_Class2d`, `BRepTopAdaptor_FClass2d`, `BndLib`, `gp_Dir`, `gp_Dir2d` and
`BRepTools`. Patch regressions include rotations, reflections and changes of scale. To run a subset, use

```sh
OpenCascadeGTest --gtest_filter='BRep*Ext*:CSLib_Class2d*:BRepTopAdaptor*:BndLib*'
```

The suite checks Steiner's volume for a rounded box, the rolling-ball condition on a fillet,
the volume of crossed cylinders, and the frustum and Pappus volumes of skins and sweeps. Other
regressions check topology, histories, refusal reasons and measured geometry.
[Coverage limits](dox/extensions/limits.md#tests)

## Repository layout

| Path | Content |
| --- | --- |
| `src/ModelingAlgorithms/TKAlgoExt/` | The nine operation packages and their GTests |
| `src/ModelingAlgorithms/TKGeomAlgo/GeomAlgoExt/` | Numerical utilities |
| `src/ModelingAlgorithms/TKMesh/BRepAlgoExt/` | Charts, trim integration, properties |
| `adm/cmake/occt_extensions.cmake` | Build options of the extension packages |
| `adm/scripts/extensions/` | Benchmarks, their results, the chart script, parity harness ([README](adm/scripts/extensions/README.md)) |
| `dox/extensions/` | Documentation of the additions ([operations](dox/extensions/operations.md), [benchmarks](dox/extensions/benchmarks.md), [corrections](dox/extensions/corrections.md), [limits](dox/extensions/limits.md)) and the images of this file |

## Upstreaming

The proposed review order starts with individual corrections against an identified upstream revision,
then the interval and Bernstein utilities, followed by the spline and rim fits. Among the operations,
the proposed order is `BRepToolsExt` and `BRepCurveExt`, then `BRepOffsetExt`, then the blend and
Patch solvers. The extensions use session handles and throw `BRepExt::Failure`. Porting that interface
to `Standard_Failure` would change which OCCT exception handlers catch a failure.
[Corrections and upstream comparisons](dox/extensions/corrections.md)

## Open work

The limits include unsupported blend corners, incompatible G2 conditions at a Patch corner, guided
lofts to a point, and global collisions in an offset. Each is described with the geometry it affects.
[Limits and open work](dox/extensions/limits.md)

## Licence and contribution

New files carry `Copyright (c) 2026 Timon Gentzsch` and the SPDX identifier `LGPL-2.1-only WITH OCCT-exception-1.0`: the GNU
LGPL version 2.1 with the OCCT exception (`LICENSE_LGPL_21.txt`, `OCCT_LGPL_EXCEPTION.txt`). Existing OCCT files keep their notices.

OCCT's own [contribution workflow](dox/contribution/contribution_workflow/contribution_workflow.md) asks
contributors to sign its Contributor License Agreement before a change is accepted upstream, and to title a
change `<Group> - <Summary>`.

---

# Open CASCADE Technology

Open CASCADE Technology (OCCT) is a software development platform providing services for 3D surface and solid modeling, CAD data exchange, and visualization. Most of OCCT functionality is available in the form of C++ libraries. OCCT is ideal for developing software dealing with 3D modeling (CAD), manufacturing/measuring (CAM), or numerical simulation (CAE).

## License

Open CASCADE Technology is free software; you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License version 2.1 as published by the Free Software Foundation, with a special exception defined in the file `OCCT_LGPL_EXCEPTION.txt`. Consult the file `LICENSE_LGPL_21.txt` included in the OCCT distribution for the complete text of the license.

Alternatively, Open CASCADE Technology may be used under the terms of the Open CASCADE commercial license or a contractual agreement.

**Note:** Open CASCADE Technology is provided on an "AS IS" basis, WITHOUT WARRANTY OF ANY KIND. The entire risk related to any use of the OCCT code and materials is on you. See the license text for a formal disclaimer.

## Packaging

You can receive certified versions of OCCT code in different packages:

- **Snapshot of Git repository:** Contains C++ header and source files of OCCT, documentation sources, build scripts, and CMake project files.
- **Complete source archive:** Contains all sources of OCCT, generated HTML and PDF documentation, and ready-to-use projects for building on all officially supported platforms.
- **Binary package (platform-specific):** In addition to the complete source archive, it includes binaries of OCCT and third-party libraries built on one platform. This package allows using OCCT immediately after installation.

Certified versions of OCCT can be downloaded from:
- [Open CASCADE downloads](https://occt3d.com/open-cascade-technology/)
- [GitHub Releases](https://github.com/Open-Cascade-SAS/OCCT/releases)

You can also find OCCT pre-installed on your system or install it from packages provided by a third party. Note that packaging and functionality of such versions can be different from certified releases. Please consult the documentation accompanying your version for details.

## Documentation

The project publishes the user guides and C++ API reference online. [OCCT documentation](https://occt3d.com/documentation/)

Documentation can be part of the package. To preview documentation as part of the package, open the file `doc/html/index.html` to browse HTML documentation.

If HTML documentation is not available in your package, you can:

- **Generate it from sources:** You need to have Tcl and Doxygen 1.8.4 (or above) installed on your system and accessible in your environment (check the environment variable PATH). Use the batch file `adm/gendoc.bat` on Windows or the Bash script `adm/gendoc` on Linux or OS X to (re)generate documentation.
- **Generate together with sources:** You need to have CMake and Doxygen 1.8.4 (or above) installed on your system. Enable `BUILD_DOC_Overview` CMake parameter and set the path to Doxygen `3RDPARTY_DOXYGEN_EXECUTABLE`. Then build ALL or only `Overview`.
- **Read documentation in source plain text (Markdown) format** found in the subfolder `dox` or [GitHub Wiki](https://github.com/Open-Cascade-SAS/OCCT/wiki).

See [dox/build/build_documentation/building_documentation.md](dox/build/build_documentation/building_documentation.md) or [Building Documentation](https://occt3d.com/dev/doc/overview/html/build_upgrade__building_documentation.html) for details.

## Building

In most cases, you need to rebuild OCCT on your platform (OS, compiler) before using it in your project to ensure binary compatibility.

Consult the file [dox/build/build_occt/building_occt.md](dox/build/build_occt/building_occt.md) or [Building OCCT](https://occt3d.com/dev/doc/overview/html/build_upgrade__building_occt.html) or [Building OCCT Wiki](https://github.com/Open-Cascade-SAS/OCCT/wiki/build_upgrade) for instructions on building OCCT from sources on supported platforms.

## Version

The current version of OCCT can be found in the file [`adm/cmake/version.cmake`](adm/cmake/version.cmake).

## Development

### Bug Tracker
- [GitHub Issues](https://github.com/Open-Cascade-SAS/OCCT/issues)

For information regarding OCCT code development, please consult the official OCCT Collaborative Development Portal:
- [Open CASCADE Technology](https://occt3d.com/open-cascade-technology/)

### Forum and Discussions
- [GitHub Discussions](https://github.com/Open-Cascade-SAS/OCCT/discussions)

