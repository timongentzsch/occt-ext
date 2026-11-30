<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Benchmarks and reproduction

## Whole operations against stock OCCT

On 30 November 2026, the benchmark compared 31 inputs on kernel `e6a4abb4a9`, including nine solid constructions introduced in v0.2.0. “Stock” calls the OCCT API in the same static Release build as occt-ext. The references come from analytic geometry, input sections and validity checks. A point on the accuracy chart represents a length in model units. The full table also gives volume errors in cubic model units. [Three recorded runs](../../adm/scripts/extensions/operation-benchmark-results.txt)

![Measured length deviations for 24 inputs. Orange is stock OCCT, blue is occt-ext. Smaller is closer.](operation-accuracy.svg)

**Where the results differ.** On the filleted box with a wall of 2, the stock thick-solid call returned a valid shape whose volume missed by 32,880. With a wall of 4 it returned an invalid shape. Both occt-ext walls were valid, with volume errors at most 1.46e−11. On the smooth loft through six circles, both interpolated the sections within 4e−8, yet stock reached a half-width of 19.251 between rings of radius at most 10. The occt-ext half-width was 10.000.

On the two cubic fills, the largest sampled stock gaps from the defining surface were 0.1073 and 0.4499, versus at most 2.31e−12 for occt-ext. On five rounded junction or reblend inputs, stock's largest sampled rolling-ball defects ranged from 4.14e−6 to 7.34e−3. The largest for occt-ext was 2.95e−8.

**Where both agree.** On 18 inputs the two implementations agree on the measured length or volume within relative error 1e−8 and pass the applicable section checks. These are the ten plate, box-round, offset and ruled-loft controls and eight new solids with analytic volumes. On three further smooth lofts both meet the section-gap check of 1e−7, which tests interpolation only. On the new square–ellipse–circle loft, the sampled maximum was 1.38e−8 for stock and 1.58e−8 for occt-ext.

![CPU time ratios for all 31 inputs. Bars left of same are faster than stock and bars right of same are slower.](operation-cost.svg)

The square–ellipse–circle loft used 52% less CPU time than the previous kernel, and the walled pipe used 53% less. They took 14.49× and 7.91× the direct stock calls. The loft still solves arc-length stations for section interpolation. The pipe sweeps both boundaries and subtracts the inner solid. The two-distance extrusion took 16.76× stock time, with input and result validity checks accounting for about 90% of its CPU time in a separate profile. Both revisions used the same driver and a pinned thread on a Ryzen 9 7950X3D. Across the three final runs the median spread was 1.59% and the largest was 17.32%.

**Reference exports for v0.2.0.** These gaps compare the release geometry with sampled reference exports on separate inputs. [v0.2.0 measurements](releases/v0.2.0.md#verification)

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

## Full results

Times are median CPU milliseconds per call. Errors are stock / occt-ext. Spread is the largest max/min − 1 of the three run medians for any timed implementation on that input. “Checked” times the stock call with the extension’s invalidity diagnostic where recorded. Each extension operation also retains its own checks.

| Operation and input | Stock ms | Checked ms | occt-ext ms | Cost | Spread | Measured result (stock / occt-ext) |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Fillet · plate, hole r=1, round r=0.20 | 0.2425 | 0.3585 | 0.3795 | 1.56× | 2.4% | Volume error 3.64e−12 / 3.64e−12 |
| Fillet · plate, hole r=1, round r=0.50 | 0.2395 | 0.3515 | 0.3750 | 1.57× | 2.0% | Volume error 5.46e−12 / 5.46e−12 |
| Patch · cubic quad, a=0.50 | 2.6315 | — | 2.3720 | 0.90× | 17.3% | Surface gap 0.107 / 6.86e−13 |
| Patch · cubic quad, a=2.00 | 13.0635 | — | 1.9320 | 0.15× | 1.9% | Surface gap 0.45 / 2.3e−12 |
| Round · box, all 12 edges r=6 | 2.5125 | 3.2890 | 1.8730 | 0.75× | 1.9% | Volume error 2.91e−11 / 2.55e−11 |
| Round · box, all 12 edges r=9 (2r near height) | 2.5225 | 3.2855 | 1.8790 | 0.74× | 0.8% | Volume error 3.27e−11 / 3.27e−11 |
| Round · box, three edges at a corner r=7 | 0.8265 | 1.1810 | 0.6200 | 0.75× | 1.1% | Volume 23,111.026 / 23,111.026 |
| Round · box, top r=8 then uprights r=3 | 5.6605 | 7.2745 | 8.4000 | 1.48× | 4.3% | Ball defect 0.00734 / 1.68e−9 · volume 22,140.537 / 22,141.014 |
| Junction · crossed cylinders R10 and R6, r=1.0 | 10.0820 | 12.2515 | 13.3840 | 1.33× | 2.1% | Ball defect 0.000191 / 1.66e−8 · volume 14,917.596 / 14,917.588 |
| Junction · crossed cylinders R10 and R6, r=2.5 | 11.0900 | 13.5425 | 15.8835 | 1.43× | 2.7% | Ball defect 0.00266 / 2.95e−8 · volume 14,829.835 / 14,829.566 |
| Junction · sphere R14 on a box, r=2.0 | 0.9710 | 1.1640 | 0.5400 | 0.56× | 2.2% | Ball defect 4.14e−6 / 6.66e−15 · volume 31,447.225 / 31,447.225 |
| Junction · sphere R14 on a box, r=6.0 | 0.9495 | 1.1570 | 0.5250 | 0.55× | 1.1% | Ball defect 4.7e−6 / 8.88e−15 · volume 31,818.494 / 31,818.494 |
| Hollow · box, round r=3.0, wall t=2.0 | 2.4600 | — | 14.0860 | 5.73× | 0.5% | Volume error 3.29e4 / 7.28e−12 |
| Hollow · box, round r=3.0, wall t=4.0 | 2.3585 | — | 8.1860 | 3.47× | 0.5% | Volume error 3.53e4 / 1.45e−11 · stock invalid |
| Offset · rectangle, outward d=2.0 | 0.1320 | — | 0.1985 | 1.50× | 2.0% | Length error 2.84e−14 / 2.84e−14 |
| Offset · rectangle, outward d=10.0 | 0.1300 | — | 0.1965 | 1.51× | 1.0% | Length error 0 / 0 |
| Skin · 2 circles, ruled (frustum) | 0.1780 | 0.2860 | 0.2985 | 1.68× | 1.2% | Section gap 1.78e−15 / 1.78e−15 · volume error 1.73e−11 / 1.73e−11 |
| Skin · 6 circles, ruled stack | 0.4525 | 0.7120 | 0.7390 | 1.63× | 1.8% | Section gap 3.2e−15 / 3.2e−15 · volume error 1.27e−11 / 1.27e−11 |
| Skin · 6 circles, smooth | 0.8465 | 1.0245 | 1.0315 | 1.22× | 0.8% | Section gap 3.81e−8 / 1.42e−14 · volume 12,958.362 / 5,398.411 · half-width 19.251 / 10.000 |
| Skin · 3 circles, smooth | 0.4790 | 0.6395 | 0.8785 | 1.83× | 4.8% | Section gap 1.49e−8 / 7.16e−15 · volume 3,465.071 / 3,741.578 |
| Skin · square to circle, ruled | 1.0205 | 1.4540 | 1.4525 | 1.42× | 5.6% | Section gap 6.36e−15 / 6.36e−15 · volume 6,716.888 / 6,716.888 |
| Skin · square, circle, square, smooth | 1.4005 | 1.9485 | 8.5525 | 6.11× | 3.4% | Section gap 4.97e−9 / 5.04e−15 · volume 7,502.189 / 7,900.665 |
| Extrude · square, draft 1 in 8 | 0.1430 | — | 0.6505 | 4.55× | 9.4% | Section gap 9.93e−16 / 9.93e−16 · volume error 3.41e−13 / 3.41e−13 |
| Extrude · square, distances -2 and +5 | 0.0190 | — | 0.3185 | 16.76× | 10.5% | Section gap 0 / 0 · volume error 2.27e−13 / 2.27e−13 |
| Pipe · straight tube, radii 3 and 4 | 0.2725 | — | 2.1560 | 7.91× | 5.9% | Section gap 1.6e−15 / 1.6e−15 · volume error 7.96e−13 / 7.96e−13 |
| Hollow · box, closed outward wall | 1.1595 | — | 3.4855 | 3.01× | 5.1% | Section gap 0 / 0 · volume error 4.55e−13 / 4.55e−13 |
| Hollow · box, open inward wall | 1.4925 | — | 3.4745 | 2.33× | 4.5% | Section gap 0 / 0 · volume error 5.68e−14 / 5.68e−14 |
| Loft · square, ellipse, circle | 1.5715 | — | 22.7640 | 14.49× | 2.8% | Section gap 1.38e−8 / 1.58e−8 |
| Sweep · disk on a quarter circle | 0.1585 | — | 0.6345 | 4.00× | 1.6% | Section gap 2.16e−15 / 2.16e−15 · volume error 5.68e−13 / 5.68e−13 |
| Thicken · quarter cylinder, +1 and -2 | 4.0905 | — | 4.4410 | 1.09× | 0.5% | Section gap 9.93e−16 / 9.93e−16 · volume error 5.47e−8 / 5.12e−13 |
| Push · box top, outward by 3 | 0.4890 | — | 1.2300 | 2.52× | 0.4% | Section gap 0 / 0 · volume error 2.27e−13 / 0 |

### Where construction time goes

Exclusive thread CPU profiles covered each of these inputs and two more with different profile dimensions, ring spacing or path radii. The percentages below describe the final implementation on those three inputs. The table above uses a separate, uninstrumented driver.

| Operation | Share of profiled CPU time |
| --- | --- |
| Loft through square, ellipse and circle | Solving arc-length stations for section correspondence took 53–56%. Caps and sewing took 21–23%. |
| Smooth square–circle–square | Solving arc-length stations took 33%. Caps and sewing took 32%, and orientation and validity took 23–24%. |
| Circular skins | Ruled skins spent 36–37% checking result validity. On the smooth skins with three or six rings, caps and sewing took 41–49% and orientation and validity took 31–34%. |
| Regular walled pipe | Subtracting the inner swept solid took 51–53%. Boundary and cut checks, including self-interference, took another 24–25%. |
| Extrusion | Input and prism validity took 89% for two distances. With draft, checking the input, initial prism and drafted solid took 72–73%. |
| Quarter-circle sweep | Checking self-interference and face separation took 53%, and checking result validity took 16%. |
| Filleted hollow | Below fillet collapse, minimum distance to the trimmed outer skin took 59–62%. Above collapse, removing vanished fillets took 39–40% and the distance calculation took 19–20%. |

## Reproduction

Use Linux with CMake, Ninja and GCC. The recorded build used Debian 13, GCC 14.2.0 (Debian 14.2.0-19), static Release toolkits, TBB off and precompiled headers. The libraries used `-O3 -ffp-contract=off -fexceptions` with assertions and exceptions enabled (`-UNDEBUG -UNo_Exception`). The driver used `-std=c++17 -O3 -pthread`. The recorded kernel is `e6a4abb4a9` and the driver is `14406df66d`. To reproduce the comparison with the previous kernel, build `38872d1dba` and use the same driver.

```sh
cmake -S . -B build/native -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_LIBRARY_TYPE=Static -DBUILD_MODULE_Visualization=OFF \
  -DBUILD_MODULE_DataExchange=OFF -DBUILD_MODULE_ApplicationFramework=OFF \
  -DBUILD_MODULE_Draw=OFF -DUSE_TBB=OFF -DUSE_TK=OFF -DBUILD_USE_PCH=ON
cmake --build build/native --parallel 12 --target TKAlgoExt TKGeomAlgo TKMesh TKFillet TKOffset TKHLR TKBO
scripts=adm/scripts/extensions
"$scripts/compile-benchmark.sh" build/native "$scripts/operation-benchmark.cxx" build/native/operations
core=13  # Choose an idle logical CPU on the measuring machine.
for run in 1 2 3; do
  uptime >&2
  taskset -c "$core" build/native/operations comparison > "run-$run.txt" || exit 1
done
cat run-1.txt run-2.txt run-3.txt > results.txt
python3 "$scripts/operation-chart.py" results.txt dox/extensions
```

Each process warms up each implementation once and times ten calls with the process CPU clock. The chart divides the median of the three extension medians by the corresponding stock median. Geometry sampling, volume integration and setup are outside the clock. Each of the six skin comparisons starts every call with fresh section topology because the through-sections builder can append p-curves to its input edges. Operation-internal checks are included. CPU 13 and its SMT sibling 29 were idle at preflight. The one-minute load averages at the three starts were 2.03, 2.16, 2.06 on 32 logical CPUs. Across the 78 timed rows, max/min − 1 ranged from 0.21% to 17.32%. The largest spread was for extension on patch · cubic quad, a=0.50 (2.0240–2.3745 ms). Two final rows exceeded 10%. Three fresh runs of the affected groups gave a spread of 0.82% for the small cubic fill and 0.00% for the stock two-distance extrusion. The table and chart use the three full runs.

### What the accuracy checks measure

* **Rounds and offsets.** The plate's rounded hole uses the volume of revolution of its quarter-circle profile. The fully rounded boxes use the Steiner volume. The three-edge corner compares validity and volume between implementations. For the reblend and four junctions, the centre of a rolling ball lies one radius from the supports. The driver samples interior nodes on a 24-interval grid on each new face, chooses the normal direction with the smaller mean squared defect, and excludes reblend centres that would cut the bottom. The rounded rectangle's perimeter is its original perimeter plus 2π times the offset.
* **Fill and loft.** The four fill boundaries come from the cubic graph z = a(x³ − 3xy²). The chart uses the larger of the sampled gaps on a 33 × 33 interior grid (including its boundary) and 129 points per side. For lofts and new solids the driver measures 17 points per edge of each specified section against the result's faces. For the ruled circular stacks the expected volume is the sum of their frustum volumes. Different smooth surfaces can pass through the same sections.
* **Hollow.** The filleted-box wall volume is the rounded outer box less its inset cavity, whose corner becomes sharp for wall thickness at or above the fillet radius. The two legacy rows time the direct stock thick-solid call with no openings. The new closed signed wall uses an explicit stock offset and cut. Its stock time includes both steps.
* **Reading zero.** Exact zero has its own column to the left of the logarithmic axis. Orange sits just above blue so both dots remain visible at equal values. The vertical line marks OCCT's 1e−7 modelling tolerance. A sampled distance describes only the checked locations. Adaptive Gauss–Kronrod integration uses relative tolerance 1e−8 for volumes.

### Independent checks on the nine new inputs

After the ten timed calls, the driver checks the last result for validity, counts one solid and compares its sections with the 1e−7 gap limit. A missed check or incomplete series on occt-ext sets a failing exit status. The eight volume checks allow relative error 1e−8. The unlike-section loft has no prescribed intermediate surface or volume.

| Input | Stock construction | Independent expectation |
| --- | --- | --- |
| Drafted square | Prism followed by draft on its four walls | Side decreases from 12 to 11 over height 4. Volume 4(144 + 132 + 121)/3, with side 11.5 at half-height. |
| Two-distance square | Translate the face and prism it | Side 12, z = −2 to 5. Volume 1,008. |
| Pipe with a wall | Sweep an annular face along the path | Radii 3 and 4 at mid-height. Volume 12π(4² − 3²) = 84π. |
| Closed signed wall | Offset with intersection joins, then cut out the box | Outward by 1 on a 12 × 12 × 8 box. Volume 14² × 10 − 12² × 8 = 808. |
| Open signed wall | Thick solid with the top face removed and intersection joins | Inward by 1 on the same box. Volume 12² × 8 − 10² × 7 = 452. |
| Unlike-section loft | Smooth, solid through sections | The square of side 10, ellipse of semiaxes 6 and 3, and circle of radius 4 at heights 0, 6 and 15 must lie on the boundary. Expected gap 0. |
| Quarter-circle sweep | Sweep a circular face along a circular arc | Radius-2 disk on a radius-10 arc, with a radius-2 section halfway around. Volume = area × arc length = 20π². |
| Two-sided sheet thickening | Thicken a cylindrical sheet on each side, orient both solids and fuse | Quarter annulus, height 10, radii 6 and 9. Volume 10π(9² − 6²)/4 = 112.5π. |
| Face push | Prism the moving top face and fuse with the box | Top at z = 11 with the same square boundary. Volume 12² × 11 = 1,584. |

A single paired run is available through `adm/scripts/extensions/operation-benchmark.sh build/native comparison`. Use the `construction` group for the nine new inputs. [Benchmark source](../../adm/scripts/extensions/operation-benchmark.cxx) · [Chart source](../../adm/scripts/extensions/operation-chart.py)

## Running the native suite

Run the built GoogleTest executable in four independent shards. The second argument is a
directory outside the build tree for the per-shard working directories and logs. Set
`GTEST_TOTAL_SHARDS` to choose another count. GoogleTest flags after the output directory
apply to every shard.

```sh
adm/scripts/extensions/test-shards.sh build/native/lin64/gcc/bin/OpenCascadeGTest "${TMPDIR:-/tmp}/occt-tests"
```

The release records the Linux native suite on the final v0.2.0 modelling code. [Release verification](releases/v0.2.0.md#verification) · [GoogleTest sharding](https://google.github.io/googletest/advanced.html#distributing-test-functions-to-multiple-machines)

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

