<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Benchmarks and reproduction

## Whole operations against stock OCCT

On 30 November 2026, the benchmark compared 31 inputs on kernel `3c44fab8d7`, including nine solid constructions introduced in v0.2.0. “Stock” calls the OCCT API in the same static Release build as occt-ext. The references come from analytic geometry, input sections and validity checks. A point on the accuracy chart represents a length in model units. The full table also gives volume errors in cubic model units. [Three recorded runs](../../adm/scripts/extensions/operation-benchmark-results.txt)

![Measured length deviations for 24 inputs. Orange is stock OCCT, blue is occt-ext. Smaller is closer.](operation-accuracy.svg)

**Where the results differ.** On the filleted box with a wall of 2, the stock thick-solid call returned a valid shape whose volume missed by 32,880. With a wall of 4 it returned an invalid shape. Both occt-ext walls were valid, with volume errors at most 1.46e−11. On the smooth loft through six circles, both interpolated the sections within 4e−8, yet stock reached a half-width of 19.251 between rings of radius at most 10. The occt-ext half-width was 10.000.

On the two cubic fills, the largest sampled stock gaps from the defining surface were 0.1073 and 0.4499, versus at most 2.31e−12 for occt-ext. On five rounded junction or reblend inputs, stock's largest sampled rolling-ball defects ranged from 4.14e−6 to 7.34e−3. The largest for occt-ext was 2.95e−8.

**Where both agree.** On 18 inputs the two implementations agree on the measured length or volume within relative error 1e−8 and pass the applicable section checks. These are the ten plate, box-round, offset and ruled-loft controls and eight new solids with analytic volumes. On three further smooth lofts both meet the section-gap check of 1e−7, which tests interpolation only. On the new square–ellipse–circle loft, the sampled maximum was 1.38e−8 for stock and 1.58e−8 for occt-ext.

![CPU time for all 31 benchmark inputs, from slowest to fastest relative to stock OCCT. Each bar shows time spent building and checking.](operation-cost.svg)

A stock call does not validate its result. The 1× line marks its CPU time on the same input. Blue shows occt-ext building the result and yellow shows its explicit checks, including validity, self-interference and clearance. The percentage at the end of each bar is the share of the occt-ext call spent checking.

The drafted square took 0.3895 ms per call, down from 0.6555 ms. The square–ellipse–circle loft took 18.1810 ms, down from 22.5885 ms. The straight two-distance extrusion took 15.38× stock time. Input and result validity accounted for 90% of that call in the profile. Across the 78 timed rows, the median spread of the three final process medians was 2.69% and the largest was 12.71%.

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

### Where construction time goes

Bar lengths use the median uninstrumented occt-ext time divided by the median stock time. The split uses exclusive thread CPU time inside the public operation, summed across one warm-up and ten measured iterations. A two-step round includes both blend calls. Orientation, sewing, parameter guards and work inside stock builders count towards building. External geometry measurements run outside the profile. Every published input reached an explicit check. An operation with no such stage would measure 0% checks.

The two cubic patches spent 97% of the call checking the fitted face and its boundary. The three single-step box rounds spent 1–2% on checks.

Thirteen inputs were also measured at two other sizes. The table below summarizes those measurements across sizes.

| Operation | Share of the profiled call across the three sizes |
| --- | --- |
| Square–ellipse–circle loft | Arc-length stations 42–44%, caps and sewing 26–28%. |
| Smooth square–circle–square | Arc-length stations 23–24%, caps and sewing 37%. |
| Ruled skins | Result validity 29–36%. |
| Smooth three- and six-ring skins | Caps and sewing 41–49%, result validity 12–15%. |
| Pipe with a wall | Swept-solid difference, excluding its validity check, 53–54%. Input, result and interference checks 27–28%. |
| Extrusion | Checking took 90% for two distances and 58% with draft. |
| Quarter-circle sweep | Self-interference 53%, result validity 16%. |
| Filleted hollow | Whole-wall clearance 60–63% below fillet collapse and 18% above it. |

<details>
<summary>Timings for the 26 size variations</summary>

Dimensions are in model units. Ring sizes are radii and square sizes are side lengths.

| Operation and dimensions | Stock ms | occt-ext ms | Cost | Checks |
| --- | ---: | ---: | ---: | ---: |
| Extrude · side 16, ends −2, +5 | 0.0210 | 0.3275 | 15.60× | 89.5% |
| Extrude · side 20, ends −2, +5 | 0.0210 | 0.3230 | 15.38× | 89.7% |
| Extrude · side 16, draft 1 in 8 | 0.1560 | 0.4155 | 2.66× | 57.5% |
| Extrude · side 20, draft 1 in 8 | 0.1530 | 0.4170 | 2.73× | 57.5% |
| Ruled skin · rings 13, 6, height 33 | 0.1900 | 0.3080 | 1.62× | 36.0% |
| Ruled skin · rings 14, 7, height 36 | 0.1835 | 0.2970 | 1.62× | 36.1% |
| Ruled skin · rings 11, 6, 9, 3, 7, 5 | 0.4750 | 0.7820 | 1.65× | 35.6% |
| Ruled skin · rings 12, 6, 10, 3, 7, 6 | 0.4620 | 0.7490 | 1.62× | 35.4% |
| Ruled skin · square 20, ring 8, z=27 | 1.0705 | 1.5365 | 1.44× | 29.4% |
| Ruled skin · square 20, ring 9, z=29 | 1.0520 | 1.5640 | 1.49× | 29.6% |
| Loft · square 12, ellipse 7×3.3, ring 4.4 | 1.6470 | 23.3145 | 14.16× | 10.3% |
| Loft · square 14, ellipse 8×3.6, ring 4.8 | 1.7480 | 23.3445 | 13.35× | 10.4% |
| Smooth skin · squares 20/18, ring 7, z=23 | 1.4940 | 7.8385 | 5.25× | 14.3% |
| Smooth skin · squares 20/18, ring 8, z=26 | 1.4690 | 7.7720 | 5.29× | 14.4% |
| Smooth skin · rings 11, 6, 9, 3, 7, 5 | 0.9120 | 1.1290 | 1.24× | 12.3% |
| Smooth skin · rings 12, 6, 10, 3, 7, 6 | 0.8920 | 1.0635 | 1.19× | 12.5% |
| Smooth skin · rings 10, 5, 9, mid z=17 | 0.5060 | 0.9245 | 1.83× | 14.6% |
| Smooth skin · rings 10, 6, 9, mid z=19 | 0.5020 | 0.9035 | 1.80× | 14.6% |
| Pipe · radii 4/5, length 17 | 0.2900 | 2.2900 | 7.90× | 28.1% |
| Pipe · radii 5/6, length 22 | 0.2885 | 2.4295 | 8.42× | 27.4% |
| Sweep · disk r=2.5, arc r=13 | 0.1765 | 0.6770 | 3.84× | 69.5% |
| Sweep · disk r=3, arc r=16 | 0.1700 | 0.6565 | 3.86× | 69.4% |
| Hollow · fillet 4, wall 2.3 | 2.6490 | 13.8150 | 5.22× | 74.3% |
| Hollow · fillet 5, wall 2.6 | 2.5905 | 13.4225 | 5.18× | 73.6% |
| Hollow · fillet 4, wall 5.5 | 2.4840 | 8.3080 | 3.34× | 34.9% |
| Hollow · fillet 5, wall 7.0 | 2.4505 | 8.0960 | 3.30× | 34.9% |

</details>

## Reproduction

Use Linux with CMake, Ninja and GCC. The recorded build used Debian 13, GCC 14.2.0 (Debian 14.2.0-19), static Release toolkits, TBB off and precompiled headers. The libraries used `-O3 -ffp-contract=off -fexceptions` with assertions and exceptions enabled (`-UNDEBUG -UNo_Exception`). The driver used `-std=c++17 -O3 -pthread`. The recorded kernel is `3c44fab8d7` and the driver is `14406df66d`. To reproduce the comparison with the previous kernel, build `a077e3457a` and use the same driver.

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
profile=build/profile-src
python3 "$scripts/operation-profile.py" "$profile"
for source in "$profile"/BRep*.cxx; do
  c++ -std=c++17 -O3 -fPIC -ffp-contract=off -Ibuild/native/include/opencascade \
    -include "$scripts/operation-profile.hxx" -c "$source" -o "${source%.cxx}.o" || exit 1
done
"$scripts/compile-benchmark.sh" build/native "$profile/comparison.cxx" build/native/profile \
  -include "$scripts/operation-profile.hxx" "$profile"/*.o
taskset -c "$core" build/native/profile comparison > profile-run.txt 2> stages.txt
cat run-1.txt run-2.txt run-3.txt stages.txt > results.txt
python3 "$scripts/operation-chart.py" results.txt dox/extensions
```

To regenerate the accuracy and cost charts from the recorded timings and stage shares, run the following from the repository root.

```sh
python3 adm/scripts/extensions/operation-chart.py adm/scripts/extensions/operation-benchmark-results.txt dox/extensions
```

Each process warms up each implementation once and times ten calls with the process CPU clock. The chart divides the median of the three extension medians by the corresponding stock median. Geometry sampling, volume integration and setup are outside the clock. Each of the six skin comparisons starts every call with fresh section topology because the through-sections builder can append p-curves to its input edges. Operation-internal checks are included. CPU 13 and its SMT sibling 29 recorded zero busy ticks during each final two-second preflight. The one-minute loads at the three final starts were 2.26, 2.08, 1.64 on 32 logical CPUs. The 78 spreads ranged from 0.16% to 12.71%. The widest was for stock on round · box, top r=8 then uprights r=3 (5.5640–6.2710 ms). 2 rows exceeded 10%. The table uses all three full runs.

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

