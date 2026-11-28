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

The base is OCCT 8.0.1 at `b8f597c6` (30 July 2026). For changes since v0.1.0 and the C++ caller
migration, see the [v0.2.0 release notes](dox/extensions/releases/v0.2.0.md). Earlier changes are in
the [changelog](CHANGELOG.md).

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
| `BRepOffsetExt` | Solid offset, hollow, shell, thicken, push-pull, face offset that keeps every face, defeaturing, sewing history |
| `BRepSkinExt` | Gordon and guided skins, unguided lofts with point ends, framed sweeps of wire profiles, draft |
| `BRepBooleanExt` | Cell-based Booleans with a ladder of fallbacks, checked solids, imprints |
| `BRepToolsExt` | Properties, bounding boxes, dimensions, fairness, hidden-line, failure hints, shared checks and history |

Each operation is described, with its construction, mathematics, sources, unproven choices and stock
counterpart, in the [operations reference](dox/extensions/operations.md). The utilities and their error budgets are in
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

At `93e84d4ca4` the Linux native Release suite passed 7,539 tests with four skips and zero failures.
The last day of the release cycle covered native correctness. WebAssembly consumers await a run with
the new kernel. [Verification and limits](dox/extensions/releases/v0.2.0.md#verification)

The chart shows the earlier whole-operation measurements recorded on 4 November at `ead85d2deb`.
It compares stock OCCT, stock with a result check, and the extension on named inputs. Hatched bars
mark an invalid or incorrect result. The tables give the inputs, measured errors, hardware and
reproduction commands. [Benchmark results](dox/extensions/benchmarks.md)

![Recorded CPU time per operation on stock and extended OCCT](dox/extensions/operation-benchmark.svg)

| Input from the 4 November run | Stock ms | Stock + check ms | Extension ms |
| --- | ---: | ---: | ---: |
| Round all twelve edges of a box, radius 6 | 2.634 | 3.459 | 1.769 |
| Round the intersection of cylinders R10/R6, radius 1 | 10.059 | 12.232 | 11.589 |
| Smooth loft through a square, circle and square | 1.474 | 2.055 | 8.905 |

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

