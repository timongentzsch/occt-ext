<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Benchmarks and reproduction

## Running the native suite

Run the built GoogleTest executable in four independent shards. The second argument is a
directory outside the build tree for the per-shard working directories and logs. Set
`GTEST_TOTAL_SHARDS` to choose another count. GoogleTest flags after the output directory
apply to every shard.

```sh
adm/scripts/extensions/test-shards.sh build/native/lin64/gcc/bin/OpenCascadeGTest "${TMPDIR:-/tmp}/occt-tests"
```

The four-shard Linux Release run at `93e84d4ca4` recorded 7,539 passes, four skipped stock
exception tests and zero failures. It covered Foundation Classes, Modeling Data and Modeling
Algorithms. The final day was a correctness run. All timing tables below come from earlier
measurements. [Release verification](releases/v0.2.0.md#verification) · [GoogleTest sharding](https://google.github.io/googletest/advanced.html#distributing-test-functions-to-multiple-machines)

## Whole operations against stock OCCT

![CPU time per call: stock OCCT, stock followed by a validity check, and TKAlgoExt](operation-benchmark.svg)

The chart and table use the record committed on 4 November 2026 at `ead85d2deb`. The driver
calls the stock OCCT operations and the extension operations in the same fork build. Rows labelled
“stock + check” include `BRepExt::invalidity(result, input)` in the clock. A blank entry means the
driver recorded no checked-stock time for that operation. Hatched bars mark an invalid or incorrect
result. [Recorded output with minima and maxima](../../adm/scripts/extensions/operation-benchmark-results.txt)

Each time is the median process CPU time of ten calls after warm-up, taking the median of three
runs. These used one thread, GCC 12.2 with `-O3`, static Release libraries and TBB off on an AMD
Ryzen 9 7950X3D. Additional volume and distance measurements run outside the clock. The volume check uses adaptive Gauss–Kronrod
integration at relative tolerance 1e-8. To run the driver on a built tree, use
`adm/scripts/extensions/operation-benchmark.sh NATIVE_BUILD_DIRECTORY`.
[Benchmark driver](../../adm/scripts/extensions/operation-benchmark.sh)

| Operation | Input | Stock ms | Stock + check ms | TKAlgoExt ms | Result |
| --- | --- | ---: | ---: | ---: | --- |
| Round | plate, hole r=1, edge r=0.2 / 0.5 | 0.25 / 0.25 | 0.38 / 0.37 | 0.40 / 0.40 | volume error at most 5.5e-12 (closed form) |
| Round | box, all 12 edges, r=6 / r=9 | 2.6 / 2.8 | 3.5 / 3.6 | 1.8 / 1.8 | volume error at most 3.3e-11 (Steiner) |
| Round | box, three edges at a corner, r=7 | 0.88 | 1.26 | 0.60 | same volume |
| Round | box, top r=8 then uprights r=3 | 5.8 | 7.3 | 8.6 | ball defect: stock 7.34e-3, TKAlgoExt 2e-9 |
| Round | crossed cylinders R10/R6, r=1 / 2.5 | 10.1 / 11.0 | 12.2 / 13.5 | 11.6 / 13.7 | ball defect: stock 2e-4 / 3e-3, TKAlgoExt 2e-8 / 3e-8 |
| Round | sphere R14 on a box, r=2 / 6 | 1.02 / 1.02 | 1.23 / 1.22 | 0.48 / 0.46 | relative volume difference below 3e-9, ball defect below 5e-6 for stock and 1e-14 for TKAlgoExt |
| Fill | four cubic sides, a=0.5 / 2.0 | 2.7 / 13.4 | | 2.0 / 1.9 | stock 0.11 / 0.45 off the defining surface, TKAlgoExt within 2.4e-12 at the samples |
| Hollow | filleted box, wall 2 / 4 | 2.6 / 2.5 | | 6.7 / 8.0 | stock volume wrong by 3.3e4 / invalid; TKAlgoExt volume error at most 1.5e-11 |
| Curve offset | rectangle, d=2 / 10 | 0.14 / 0.14 | | 0.21 / 0.21 | length error at most 2.85e-14 for both |
| Skin | two circles, ruled | 0.23 | 0.43 | 0.40 | frustum volume, both exact to 2e-11 |
| Skin | six circles at unequal heights, ruled | 0.64 | 1.32 | 1.44 | stack of frusta, both exact to 1.3e-11 |
| Skin | six circles, smooth | 1.07 | 1.26 | 0.99 | stock bulges to half-width 19.3 through sections of radius at most 10 (volume 13 000, more than any profile within the sections allows); TKAlgoExt 10.0 |
| Skin | three circles, smooth | 0.55 | 0.71 | 0.79 | both valid; sections lie on the result to 1.5e-8 (stock) and 7.2e-15 (TKAlgoExt) |
| Skin | square to circle, ruled | 1.15 | 1.78 | 1.42 | same volume |
| Skin | square, circle, square, smooth | 1.47 | 2.06 | 8.9 | both valid (TKAlgoExt's was an unconnected solid before [this correction](corrections.md#brepskinext-section-vertices-exact)) |

*Ball defect.* At a point `P` on an exact rolling-ball blend of radius `r`, the ball centre
`P ± rN` lies at distance `r` from the original supports. The driver divides each face parameter
range into 24 intervals and samples their interior grid nodes that fall inside the face. On new
faces it evaluates both normal directions and keeps the side with the smaller mean squared defect.
The reblend trial excludes centres where the ball would reach the box's bottom face. The table
reports the sampled deviation from the required radius. It gives no bound between samples.

### Smooth skin through square, circle, square

For this input the extension took 8.905 ms and stock with a validity check took 2.055 ms. Both
returned a valid solid. The maximum sampled distance from a section to the result was 7.16e-15 for
the extension and 4.97e-9 for stock. In the accompanying callgrind profile, arc-length placement
accounted for 34% of the extension call, sewing for 24% and face construction for 17%. These figures
describe the earlier implementation on this input.

## Native volume queries

`adm/scripts/extensions/operation-benchmark.sh build/native volume` times
`BRepExt::measure` on prebuilt shapes. Each result must converge and agree with a
closed-form volume to a relative tolerance of 1e-8. The table gives median process CPU
milliseconds on one Intel Core i7-8700 logical CPU, GCC 16.2.1, Release, TBB off. Six
pairs of processes alternated execution order. Each process discarded one warm-up
and measured ten calls per shape. The comparison uses the same driver for the two builds.

| Shape | Before angular integration (`e346c8d2ae`) | Exact angular integration (`525f2bce5c`) |
| --- | ---: | ---: |
| Box | 0.137 | 0.133 |
| Cylinder sector | 0.211 | 0.208 |
| Cone sector | 0.218 | 0.193 |
| Torus sector | 0.362 | 0.181 |
| Sphere | 0.155 | 0.129 |
| Intersection of two spheres | 1.824 | 0.715 |

## Native face replacement

`adm/scripts/extensions/operation-benchmark.sh build/native support` replaces the top of a
17 × 9 mm box with a Bézier graph. The graph has affine horizontal coordinates, so its volume
is the area of the rectangle times the mean height of the control net. Each output must pass
`BRepCheck_Analyzer` and agree with this integral to a relative tolerance of 1e-7.
Input construction, validity checking and volume integration are outside the timed interval.

The comparison uses the same driver and static Release libraries on one Intel Core i7-8700
logical CPU. The before build links face replacement from `db08e90649` and the after build
uses `bc17105f45`. Each process warms up once and times ten calls. The process order
alternates between input sizes. The measurements are process CPU milliseconds.

| Control net | Before, valid calls | Before median ms | After, valid calls | After median ms |
| --- | ---: | ---: | ---: | ---: |
| 4 × 6 | 10/10 | 520.043 | 10/10 | 15.777 |
| 11 × 8 | 10/10 | 2951.692 | 10/10 | 33.208 |
| 15 × 15 | 0/10 | — | 10/10 | 126.012 |

The two nets that both builds completed ran 33.0× and 88.9× faster.
The former implementation refused the 15 × 15 input during edge projection. The largest
absolute volume error in the three repaired outputs was 1.3 × 10⁻¹¹ mm³.

As a separate control, a larger surface intersected all four side planes through its interior.
Both implementations returned a valid solid of 753.627000237 mm³ against 753.627 mm³ by integration.

## Corrections: aggregate fixtures

Use Linux, CMake, Ninja, a C++17 compiler and static Release libraries.
`adm/scripts/extensions/compare.sh BASE CANDIDATE OUTPUT_DIRECTORY` creates two
worktrees, builds both and runs the same benchmark source against each. For the tables
below BASE is `b8f597c6` and CANDIDATE is `14f92b09`, the last of the first seventeen
[corrections](corrections.md). To measure one correction alone, create a branch at BASE,
cherry-pick that correction (and its listed dependency) and pass the branch as CANDIDATE.
The WebAssembly exception and null-curve commits are in the aggregate candidate; the
native benchmarks do not exercise those paths.

The benchmark uses `std::clock()` process CPU time, one warm-up and ten measured
runs per case; setup is outside the clock except sphere construction in the mesh
case. Measurements: AMD Ryzen 9 7950X3D, GCC 12.2, `-O3`, TBB off, six CPUs. These are observed medians, not complexity bounds or universal speedups.
The four finite fixtures do not exercise every correction. A build and unchanged
fixture result are not a triggering regression test for an unexercised correction.

Fixtures have independent checks: a 100×80×2 plate with 32 radius-one through holes
has volume `16000−64π` and area `16720+64π`; 20,000 face classification queries
are checked against the disk complement (19,760 inside). Filleting the top hole
edges by radius r=0.2 removes another `32π[2r²+(5/3)r³−(π/2)(1+r)r²]`.
This follows integrating `π[((1+r)−sqrt(r²−t²))²−1]` from t=0 to r
for each of the 32 quarter-circle profiles. The volume check runs outside
the measured interval. Classification checks the aggregate inside count. A radius-ten sphere meshed at
linear deflection 0.01 and angular deflection 0.1 checks mesh vertices against the
sphere. Its 10,176 triangles and filleted volume 15797.13503629154 were identical
between these two builds. These checks do not certify every topological invariant.

| Aggregate CPU median, ms | Stock same base | Corrections | Ratio |
| --- | ---: | ---: | ---: |
| Plate properties | 4.645 | 4.349 | 0.936 |
| Plate classification | 144.9025 | 4.829 | 0.0333 |
| Plate fillet | 11.2375 | 11.1585 | 0.993 |
| Sphere mesh | 34.020 | 26.987 | 0.793 |

Sample minima/maxima and per-correction values are in
[measurements.json](../../adm/scripts/extensions/measurements.json).
Every standalone same-base correction built and completed all four fixtures.
The analytic fillet-volume check runs outside the clock. Noise and regressions in
individual observations remain visible in that file; each entry records the ten-sample
median and extrema, not every timing.

| One correction on stock base, CPU median ms | Properties | Classification | Fillet | Mesh |
| --- | ---: | ---: | ---: | ---: |
| Approx_BSplComputeLine-local-endpoint-parameters | 4.528 | 144.438 | 11.102 | 33.727 |
| BOPAlgo_RemoveFeatures-extend-across-feature | 4.468 | 143.753 | 11.858 | 33.534 |
| BRepAlgo_Loop-sort-vertices | 4.522 | 149.160 | 11.270 | 33.138 |
| BRepCheck_Solid-stop-after-enclosed-region | 4.422 | 141.957 | 11.589 | 33.758 |
| BRepFill_Draft-orientation-last-sample | 4.736 | 143.969 | 11.293 | 32.091 |
| BRepGProp_Gauss-used-errors | 4.368 | 147.476 | 11.118 | 32.648 |
| BRepMesh_Delaun-hilbert-insertion | 4.229 | 140.642 | 11.428 | 26.280 |
| BRepMesh_DelaunayDeflectionControlMeshAlgo-node-normals | 4.488 | 140.654 | 11.019 | 33.898 |
| Geom_OffsetSurfaceUtils-cancellable-progress | 4.447 | 144.507 | 11.335 | 33.918 |
| BRepOffset_MakeOffset-cancellable-tolerances | 4.328 | 146.446 | 10.976 | 33.206 |
| BRepOffset_MakeOffset-input-order | 4.363 | 142.315 | 11.386 | 32.689 |
| BRepTopAdaptor_FClass2d-wire-bounds | 4.533 | 5.003 | 11.198 | 32.855 |
| Extrema_ExtPExtS-spline-across | 4.656 | 145.131 | 11.127 | 32.544 |
| IntTools_BeanFaceIntersector-whole-range | 4.953 | 143.904 | 11.118 | 33.328 |
| IntTools_EdgeFace-line-plane-touch | 4.219 | 146.035 | 11.046 | 32.903 |
| IntTools_FaceFace-plane-across-sweep | 4.532 | 151.938 | 10.979 | 32.733 |
| TopOpeBRepBuild_WireEdgeClassifier-box-apart | 4.662 | 144.457 | 10.789 | 35.466 |

