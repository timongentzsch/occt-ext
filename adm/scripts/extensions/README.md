<!-- Copyright (c) 2026 Timon Gentzsch. LGPL-2.1-only WITH OCCT-exception-1.0. -->

# Benchmark and verification scripts

The shell drivers compile the benchmark programs against a native Release build.
The whole-operation benchmark reports process CPU time as a median, minimum and maximum. The method and the caveats are in
[benchmarks.md](../../../dox/extensions/benchmarks.md) and [utilities.md](../../../dox/extensions/utilities.md).

## Scripts

| File | What it does |
| --- | --- |
| `operation-benchmark.sh`, `operation-benchmark.cxx` | Whole operations of `TKAlgoExt` against stock OCCT and stock followed by the same validity check, on analytic solids, surfaces and input sections. The `comparison` group records whole-call timings and geometry measurements. One row per operation, input and implementation. |
| `operation-profile.py`, `operation-profile.hxx` | Generate instrumented copies of the driver and operation sources to measure exclusive CPU time for building and for each kind of check. [Build and run](../../../dox/extensions/benchmarks.md#reproduction). |
| `operation-chart.py` | Writes the accuracy chart and the linear cost chart with checking shares. Takes the combined timing and profile record and the output directory (Python 3.9+, standard library). |
| `benchmark.sh`, `benchmark.cxx` | Process CPU time for spline grid evaluation and projection, plate properties, face classification, fillets and meshing. The spline cases use a knot-refined parabolic surface with an analytic reference. Prints one JSON line per case. |
| `compare.sh` | Builds a base and a candidate revision in two git worktrees and runs `benchmark.sh` on each, to measure a correction against the commit before it. |
| `module-benchmark.sh` | Runs `FAMILY-benchmark.cxx` (family `spline-fit`, `patch-chart` or `fit-aux`) against this tree and against a stock build. |
| `spline-fit-benchmark.sh`, `spline-fit-benchmark.cxx` | Constrained tensor-spline fit (`GeomAlgoExt_PatchFit`) against `GeomPlate`, on boundary nets of known surfaces. |
| `patch-chart-benchmark.cxx` | Boundary-first chart of a loop (`BRepAlgoExt_PatchFlow`) against `BRepMesh` with carrier parameters. Run through `module-benchmark.sh patch-chart`. |
| `fit-aux-benchmark.cxx` | Rim fit and certified knot compaction (`GeomAlgoExt_PatchRim`, `GeomAlgoExt_PatchCompact`). Run through `module-benchmark.sh fit-aux`. |
| `utilities.sh`, `utilities.cxx` | Oracle checks of the numerical utilities (Bernstein, interval, Hermite, cubic, surface bounds) against independent polynomials and long-double inclusions. No timing. |
| `compile-benchmark.sh` | Shared build settings for benchmark and utility drivers. |
| `test-shards.sh` | Run a GoogleTest binary in separate working directories, four shards by default. |
| `band-parity.cxx` | Digest of the banded solver's factors and solutions. It must agree between native, WebAssembly SIMD and forced scalar builds. |

The benchmark sources compile against a stock tree too, with `-DOCCT_EXTENSION_STOCK_ONLY`, which leaves out
the calls into this tree.

## Recorded results

| File | Content |
| --- | --- |
| `operation-benchmark-results.txt` | Three complete comparison runs with provenance, call counts, median [min, max] CPU time and accuracy per row. Includes exclusive stage times and shares for all 31 published inputs and 26 size variations. Source of the accuracy and cost charts and the full results table. |
| `measurements.json` | Output of `benchmark.sh` and the per-correction runs of the corrected algorithms: CPU time per case and the result value that must agree with stock. |
| `spline-fit-measurements.json` | Spline fit against `GeomPlate`: CPU time, maximum grid error and maximum boundary error per case, scale and method. |
| `patch-chart-measurements.json` | Boundary-first chart: CPU time, triangle count, maximum cosine difference, edge-length error and curvature error per case. |
| `fit-aux-measurements.json` | Rim fit and knot compaction: CPU time and the error measures of each case, with the base commit and clock. |
